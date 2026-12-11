#!/bin/bash

# Shared GEAR example scripts (tables, plotting)
scripts_location="../../../../GEAR_ICs_and_SCRIPTS"

# make run.sh fail if a subcommand fails. pipefail matters here specifically:
# swift's own exit code is piped into `tee output.log`, and without it a
# crashed/errored swift run still lets the pipeline "succeed" (tee's own
# exit code), silently producing a run_name output directory that looks
# complete but only contains a startup-error log.
set -eo pipefail

n_threads=${n_threads:=8}  #Number of threads to use
gas_density=${gas_density:=3e2} #Gas density in atom/cm^3
gas_particle_mass=${gas_mass:=3} #Mass of the gas particles (Msun)
star_mass=${star_mass:=29.7} #Star mass (Msun)
star_type=${star_type:="single_star"}
level=${level:=5} #Resolution level: N = (2**level)**3 gas particles
time_end=${time_end:=5.1135e-4} #TimeIntegration:time_end override (internal units, 0.5 Myr)
dt_max=${dt_max:=2e-6} #TimeIntegration:dt_max override (internal units)
delta_time=${delta_time:=2.55675e-5} #Snapshots:delta_time override (internal units)
run_name=${run_name:=""}

# Remove the ICs
if [ -e ICs_radiation_pressure.hdf5 ]
then
    rm ICs_radiation_pressure.hdf5
fi

glass_n=$((2**level))
glass_file="glassCube_${glass_n}.hdf5"
if [ ! -e "$glass_file" ]
then
    echo "Fetching initial glass file (${glass_file})..."
    ./getGlass.sh $glass_n
fi

"$scripts_location"/getRadiationTable.sh radiation_fits_popII.hdf5 || exit 1

# Stop here on a table the radiation reader cannot use, rather than
# aborting at start-up once the initial conditions are built. --require-1d:
# radiation_pressure_shell_expansion_check.py imports
# radiation_table_reader.py, which only understands a mass-only ('M')
# table.
"$scripts_location"/checkRadiationTable.sh radiation_fits_popII.hdf5 --require-1d || exit 1

echo "Generating initial conditions to run the example..."
ic_output=$(python3 makeIC.py --level $level --rho $gas_density \
	--mass $gas_particle_mass --star_mass $star_mass \
	--star_type $star_type \
    -o ICs_radiation_pressure.hdf5)
echo "$ic_output"

# The star's own SPH smoothing length grows as radiation pressure empties
# the region around it; left unbounded (SPH:h_max defaults to FLT_MAX), it
# can grow past dmin_top/(kernel_gamma*space_stretch), where dmin_top =
# boxsize/3 (this example's fixed Scheduler:max_top_level_cells) and
# space_stretch = 1.10 (src/space.h), and stop the run. Recomputed from the
# run's own box size since it scales with gas_density/level.
boxsize_kpc=$(echo "$ic_output" | grep "Boxsize" | awk -F': ' '{print $2}' | awk '{print $1}')
h_max=$(python3 -c "print(0.99 * ${boxsize_kpc} / 3 / (1.936492 * 1.10))")

# Create output directory
DIR=snap
if [ -d "$DIR" ];
then
    echo "$DIR directory exists. Its content will be removed."
    rm -r $DIR
else
    echo "$DIR directory does not exists. It will be created."
    mkdir $DIR
fi

printf "Running simulation..."

# --external-gravity with no Potential: block gives zero gravitational
# force. No --cooling: this example isolates radiation pressure.
../../../../../swift --hydro --stars --external-gravity --feedback \
		   --sync --limiter --verbose=0 --threads=$n_threads \
		   -P TimeIntegration:time_end:$time_end \
		   -P TimeIntegration:dt_max:$dt_max \
		   -P Snapshots:delta_time:$delta_time \
		   -P SPH:h_max:$h_max \
		   params.yml 2>&1 | tee output.log

# Compare the gas radial momentum against the momentum-driven shell of
# Krumholz & Matzner (2009). A failed check still lets the outputs be moved.
check_status=0
python3 radiation_pressure_shell_expansion_check.py || check_status=$?

if [ -z "$run_name" ]; then
    echo "run_name is empty."
else
    if [ -d "$run_name" ]; then
	echo "$run_name directory exists. Nothing will be moved."
    else
	echo "$run_name directory does not exists. It will be created."
	mkdir -p $run_name
	mv snap $run_name
	mv output.log $run_name
	mv timesteps.txt $run_name
	mv statistics.txt $run_name
	mv unused_parameters.yml $run_name
	mv used_parameters.yml $run_name
    fi
fi

exit $check_status
