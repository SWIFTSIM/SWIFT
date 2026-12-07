#!/bin/bash
# Check that a SWIFT built with the official Grackle (--with-cooling=grackle_2
# or grackle_3 and the ISRF compiled in) stops at start-up when
# GrackleCooling:H2_self_shielding or GeajayCooling:h2_self_shielding asks for
# the transported H2 column, and starts with the Jeans length although the file also has
# a GeajayCooling section with a plain length.
#
# Usage: check_official_grackle_refusal.sh <swift> <ICs.hdf5> <cloudy.h5> <yields.hdf5> <workdir>
# Exit status: 0 if each transported-column run exits non-zero with its refusal
# text and the Jeans run prints neither and gets past start-up, 1 otherwise,
# 2 for bad arguments.

set -u
usage="Usage: $0 <swift> <ICs.hdf5> <cloudy.h5> <yields.hdf5> <workdir>
  swift: a SWIFT built with official Grackle (grackle_2 or grackle_3) and the ISRF
  ICs.hdf5: ICs_homogeneous_box.hdf5 of examples/SinkParticles/HomogeneousBox
  cloudy.h5, yields.hdf5: the Cloudy table and the radiation table (PopII_parsec_spectral.hdf5)
  workdir: an empty scratch directory"
if [ $# -ne 5 ]; then
  echo "$usage" >&2; exit 2
fi
for f in "$1" "$2" "$3" "$4"; do
  if [ ! -f "$f" ]; then echo "File not found: $f" >&2; echo "$usage" >&2; exit 2; fi
done
swift=$(realpath "$1"); ics=$(realpath "$2"); cloudy=$(realpath "$3")
yields=$(realpath "$4"); work=$5
here=$(dirname "$(realpath "$0")")
params="$here/../../../../SinkParticles/HomogeneousBox/params.yml"
column=transported_column_background_Jeans
refusal="got '$column'. The transported H2 column needs the geajay cooling"
geajay_refusal="GeajayCooling:h2_self_shielding is '$column', but this build has no geajay cooling"
mkdir -p "$work"
cp -f "$ics" "$work/ICs_homogeneous_box.hdf5"
cp -f "$cloudy" "$yields" "$work/"

# run_leg <directory> <GrackleCooling value> <GeajayCooling value>
run_leg() {
  local d="$work/$1"
  mkdir -p "$d"
  cp -f "$ics" "$work/ICs_homogeneous_box.hdf5" "$d/" 2>/dev/null
  cp -f "$cloudy" "$yields" "$d/"
  sed -e "s#CloudyData_UVB=HM2012_high_density.h5#$(basename "$cloudy")#" \
      -e "s#^\( *with_interstellar_radiation_field:\) 0#\1 1#" \
      -e "s#^\( *H2_self_shielding:\) none#\1 $2#" \
      -e "s#^\( *h2_self_shielding:\) Jeans#\1 $3#" \
      -e "s#^\( *ISRF_propagation:\) 0#\1 1#" \
      "$params" > "$d/params.yml"
  (cd "$d" && env -u LD_LIBRARY_PATH timeout 120 "$swift" --hydro --stars \
     --self-gravity --feedback --cooling --sync --limiter --threads=2 -n 1 \
     params.yml > output.log 2>&1)
  echo $? > "$d/rc"
}

run_leg grackle_column $column Jeans
run_leg geajay_column Jeans $column
run_leg Jeans Jeans Jeans

status=0
# check_refused <directory> <refusal text>
check_refused() {
  local rc n
  rc=$(cat "$work/$1/rc"); n=$(grep -cF "$2" "$work/$1/output.log")
  echo "$1: exit $rc, refusal text lines $n"
  if [ "$rc" -eq 0 ] || [ "$n" -eq 0 ]; then status=1; fi
}
check_refused grackle_column "$refusal"
check_refused geajay_column "$geajay_refusal"

log="$work/Jeans/output.log"
n=$(grep -cF -e "$refusal" -e "$geajay_refusal" "$log")
done_lines=$(grep -c "main: done" "$log")
echo "Jeans: exit $(cat "$work/Jeans/rc"), refusal text lines $n, reached main: done $done_lines"
if [ "$n" -ne 0 ] || [ "$done_lines" -eq 0 ]; then status=1; fi

if [ $status -eq 0 ]; then echo "PASS"; else echo "FAIL"; fi
exit $status
