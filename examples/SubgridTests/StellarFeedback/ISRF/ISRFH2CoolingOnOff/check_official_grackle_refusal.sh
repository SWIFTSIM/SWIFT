#!/bin/bash
# Check that a SWIFT built with the official Grackle (--with-cooling=grackle_2
# or grackle_3 and the ISRF compiled in) stops at start-up when
# GrackleCooling:H2_self_shielding asks for line absorption, and starts with
# the Jeans length.
#
# Usage: check_official_grackle_refusal.sh <swift> <ICs.hdf5> <cloudy.h5> <yields.hdf5> <workdir>
# Exit status: 0 if the line-absorption run exits non-zero with the refusal
# text and the Jeans run does not print it and gets past start-up, 1
# otherwise, 2 for bad arguments.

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
refusal="got 'line_absorption_background_Jeans'. H2 line absorption needs the geajay cooling"
mkdir -p "$work"
cp -f "$ics" "$work/ICs_homogeneous_box.hdf5"
cp -f "$cloudy" "$yields" "$work/"

run_leg() {
  local d="$work/$1"
  mkdir -p "$d"
  cp -f "$ics" "$work/ICs_homogeneous_box.hdf5" "$d/" 2>/dev/null
  cp -f "$cloudy" "$yields" "$d/"
  sed -e "s#CloudyData_UVB=HM2012_high_density.h5#$(basename "$cloudy")#" \
      -e "s#^\( *with_interstellar_radiation_field:\) 0#\1 1#" \
      -e "s#^\( *H2_self_shielding:\) none#\1 $1#" \
      -e "s#^\( *ISRF_propagation:\) 0#\1 1#" \
      "$params" > "$d/params.yml"
  (cd "$d" && env -u LD_LIBRARY_PATH timeout 120 "$swift" --hydro --stars \
     --self-gravity --feedback --cooling --sync --limiter --threads=2 -n 1 \
     params.yml > output.log 2>&1)
  echo $? > "$d/rc"
}

lines=line_absorption_background_Jeans
run_leg $lines
run_leg Jeans
rc1=$(cat "$work/$lines/rc"); rc0=$(cat "$work/Jeans/rc")
n1=$(grep -c "$refusal" "$work/$lines/output.log")
n0=$(grep -c "$refusal" "$work/Jeans/output.log")
echo "$lines: exit $rc1, refusal text lines $n1"
echo "Jeans: exit $rc0, refusal text lines $n0, reached main: done $(grep -c "main: done" "$work/Jeans/output.log")"
if [ "$rc1" -ne 0 ] && [ "$n1" -ge 1 ] && [ "$n0" -eq 0 ] && grep -q "main: done" "$work/Jeans/output.log"; then
  echo "PASS"; exit 0
fi
echo "FAIL"; exit 1
