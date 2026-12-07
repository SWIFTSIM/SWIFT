#!/bin/bash

# Shared GEAR example scripts (tables, plotting)
scripts_location="../../../../GEAR_ICs_and_SCRIPTS"

# swift's exit status is piped into tee: without pipefail a refused or crashed run looks complete.
set -eo pipefail

leg=${leg:="main"}   # main: the cooling reads the own transmission times the kernel mean of the light; own: the particle's own light
input=${input:=""}   # main leg only: kernel_mean, own_transmission, log_mean_transmission or kernel_radius replace the default own_transmission
n_threads=${n_threads:=8}   # Number of threads
level=${level:=5}   # (2**level)**3 gas particles per glass cube, two cubes stacked in z
gas_density=${gas_density:=1316}   # Gas density in atom/cm^3 (n_H = 1000 cm^-3)
gas_mass=${gas_mass:=0.03825}   # Gas particle mass in Msun: 0.03825 at level 5 gives a 3.38 pc box side
star_mass=${star_mass:=4.9}   # Star mass in Msun
run_name=${run_name:=${input:-$leg}}
n_steps=${n_steps:=""}   # Stop after this many steps, a start-up check; the front check then does not run
ic_file=ICs_isrf_h2_sheet.hdf5
params=params.yml

case "$leg" in
    main) field_arg="" ;;
    own) field_arg="-P GEARFeedback:ISRF_cooling_field:own_field" ;;
    *) echo "Unknown leg '$leg'." ; exit 2 ;;
esac
input_args=""
case "$input" in
    "") ;;
    kernel_mean|own_transmission|log_mean_transmission) input_args="-P GEARFeedback:ISRF_cooling_field:$input" ;;
    kernel_radius)   # no transported column: the library shields with n_H2 times the kernel radius
        input_args="-P GeajayCooling:h2_self_shielding:kernel_radius" ;;
    *) echo "Unknown input '$input'." ; exit 2 ;;
esac
[ -n "$input" ] && [ "$leg" != main ] && { echo "input needs leg=main"; exit 2; }

glass_file="glassCube_$((2**level)).hdf5"
if [ ! -e "$glass_file" ]; then
    echo "Fetching the glass file ($glass_file)..."
    "$scripts_location"/getGlass.sh $((2**level))
fi
if [ ! -e CloudyData_UVB=HM2012.h5 ]; then
    "$scripts_location"/getGrackleCoolingTable.sh
fi
"$scripts_location"/getRadiationTable.sh PopII_parsec_spectral.hdf5 || exit 1
"$scripts_location"/checkRadiationTable.sh PopII_parsec_spectral.hdf5 --with-isrf || exit 1

rm -f "$ic_file"
python3 makeIC.py --level $level --rho $gas_density --mass $gas_mass --star_mass $star_mass -o "$ic_file"

rm -rf snap
mkdir snap
swift_exe=${swift_exe:=../../../../../swift}

set +e
$swift_exe --hydro --stars --external-gravity --feedback --cooling \
    --sync --limiter --verbose=0 --threads=$n_threads \
    $field_arg $input_args ${n_steps:+-n $((n_steps - 1))} \
    $params 2>&1 | tee output.log
swift_status=${PIPESTATUS[0]}
set -e
[ $swift_status -eq 0 ] || { echo "swift stopped with status $swift_status"; exit $swift_status; }

mkdir -p "$run_name"
cp used_parameters.yml output.log timesteps.txt fixture.json "$run_name"/
rm -rf "$run_name"/snap
mv snap "$run_name"/

[ -n "$n_steps" ] && exit 0

# The reference computes the dust temperature with the routine of the library that swift loads.
geajay_lib=$(ldd "$swift_exe" | awk '/libgeajay/ {print $3}')
[ -n "$geajay_lib" ] || { echo "$swift_exe does not link libgeajay: build it with --with-cooling=geajay_<N>"; exit 2; }
python3 check_sheet_front.py --run "$run_name" --geajay-lib "$geajay_lib" --json "$run_name"/front.json
