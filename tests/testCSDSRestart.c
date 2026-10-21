/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2026 Darwin Roduit (darwin.roduit@alumni.epfl.ch)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/

/* Config parameters. */
#include <config.h>

#if defined(HAVE_POSIX_FALLOCATE) && defined(WITH_CSDS)

/* Some standard headers. */
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

/* Local headers. */
#include "swift.h"

#define RESTART_FILE "testCSDSRestart.rst"
#define BASENAME "testCSDSRestart"
#define STDERR_FILE "testCSDSRestart.err"

/* Too large for the stack. */
static struct swift_params params;
static struct engine e;
static struct cosmology cosmo;

/* Log all the fields of a gas and a DM particle (calls every conversion). */
static void log_particles(struct csds_writer *log) {
  struct part p;
  struct xpart xp;
  struct gpart gp;
  bzero(&p, sizeof(struct part));
  bzero(&xp, sizeof(struct xpart));
  bzero(&gp, sizeof(struct gpart));
  p.x[0] = 1.0;
  gp.x[0] = 2.0;
  gp.type = swift_type_dark_matter;

  csds_log_part(log, &p, &xp, &e, /* log_all */ 1, csds_flag_none,
                /* flag_data */ 0);
  csds_log_gpart(log, &gp, &e, /* log_all */ 1, csds_flag_none,
                 /* flag_data */ 0);
}

/* Check that the restored fields are the ones of this process. */
static void check_fields(const struct csds_writer *log) {
  struct csds_writer fresh;
  csds_init_masks(&fresh, &e);

  if (log->total_number_fields != fresh.total_number_fields)
    error("Wrong number of fields: %i instead of %i.", log->total_number_fields,
          fresh.total_number_fields);

  for (int i = 0; i < fresh.total_number_fields; i++) {
    const struct csds_field *a = &log->list_fields[i];
    const struct csds_field *b = &fresh.list_fields[i];
    if (strcmp(a->name, b->name) != 0 || a->mask != b->mask ||
        a->type != b->type || a->offset != b->offset || a->size != b->size ||
        a->use_xpart != b->use_xpart)
      error("Field %i (%s) differs from a fresh initialization.", i, b->name);
    if (a->conversion_hydro != b->conversion_hydro ||
        a->conversion_grav != b->conversion_grav ||
        a->conversion_stars != b->conversion_stars)
      error("Field %i (%s) has a conversion function of another process.", i,
            b->name);
  }

  for (int i = 0; i < swift_type_count; i++) {
    if (log->number_fields[i] != fresh.number_fields[i])
      error("Wrong number of fields for particle type %i.", i);
    const ptrdiff_t a = log->field_pointers[i] == NULL
                            ? -1
                            : log->field_pointers[i] - log->list_fields;
    const ptrdiff_t b = fresh.field_pointers[i] == NULL
                            ? -1
                            : fresh.field_pointers[i] - fresh.list_fields;
    if (a != b) error("Wrong field pointer for particle type %i.", i);
  }

  free(fresh.list_fields);
}

/* Run this test in a new process, with stderr in STDERR_FILE.
 * Return 1 if the process exits with 0. */
static int run_child(const char *self, const char *arg1, const char *arg2) {
  const pid_t pid = fork();
  if (pid < 0) error("fork failed.");
  if (pid == 0) {
    const int fd = open(STDERR_FILE, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0 || dup2(fd, STDERR_FILENO) < 0) _exit(127);
    execl(self, self, arg1, arg2, (char *)NULL);
    _exit(127);
  }
  int status;
  if (waitpid(pid, &status, 0) != pid) error("waitpid failed.");
  return WIFEXITED(status) && WEXITSTATUS(status) == 0;
}

static int stderr_contains(const char *text) {
  FILE *f = fopen(STDERR_FILE, "r");
  if (f == NULL) return 0;
  char line[1024];
  int found = 0;
  while (fgets(line, sizeof(line), f))
    if (strstr(line, text) != NULL) found = 1;
  fclose(f);
  return found;
}

static void clean(void) {
  char filename[256];
  sprintf(filename, "%s_%04i.dump", BASENAME, engine_rank);
  remove(filename);
  remove(RESTART_FILE);
}

int main(int argc, char *argv[]) {

  /* The parent runs the two cases, each in two processes. */
  if (argc == 1) {
    clean();
    if (!run_child(argv[0], "first", NULL)) {
      system("cat " STDERR_FILE);
      error("The restart with the same build failed.");
    }

    clean();
    if (run_child(argv[0], "first", "corrupt"))
      error("A restart file with other CSDS fields was accepted.");
    if (!stderr_contains("other CSDS fields")) {
      system("cat " STDERR_FILE);
      error("The restart failed without the expected message.");
    }
    clean();
    remove(STDERR_FILE);

    message("Restored CSDS fields are valid and a mismatch is detected.");
    return 0;
  }

  e.policy = engine_policy_hydro | engine_policy_self_gravity;
  e.nodeID = 0;
  e.verbose = 0;
  e.cosmology = &cosmo;
  cosmo.a_factor_hydro_accel = 1.;
  cosmo.a_factor_grav_accel = 1.;

  parser_init("", &params);
  parser_set_param(&params, "CSDS:delta_step:10");
  parser_set_param(&params, "CSDS:basename:" BASENAME);
  parser_set_param(&params, "CSDS:initial_buffer_size:0.001");

  struct csds_writer log;

  if (strcmp(argv[1], "first") == 0) {
    /* First run: write some records and dump the restart file. */
    csds_init(&log, &e, &params);
    log_particles(&log);

    /* A restart file written by a build with one more field. */
    struct csds_writer dumped = log;
    if (argc > 2) dumped.total_number_fields++;

    FILE *stream = fopen(RESTART_FILE, "w");
    if (stream == NULL) error("Failed to open %s.", RESTART_FILE);
    csds_struct_dump(&dumped, stream);
    fclose(stream);
    csds_free(&log);

    /* Restart in a new process, as SWIFT does. */
    execl(argv[0], argv[0], "restart", (char *)NULL);
    error("Failed to execute %s.", argv[0]);
  }

  /* Restarted run. */
  FILE *stream = fopen(RESTART_FILE, "r");
  if (stream == NULL) error("Failed to open %s.", RESTART_FILE);
  csds_struct_restore(&log, stream, &e);
  fclose(stream);

  check_fields(&log);

  const size_t end_before = log.logfile.file_offset + log.logfile.count;
  log_particles(&log);
  if (log.logfile.file_offset + log.logfile.count <= end_before)
    error("Nothing was written after the restart.");

  csds_free(&log);
  clean();
  return 0;
}

#else

int main(int argc, char *argv[]) { return 0; }

#endif /* HAVE_POSIX_FALLOCATE && WITH_CSDS */
