#!/bin/bash

# Shared GEAR example scripts (tables, initial conditions)
scripts_location="../../../../GEAR_ICs_and_SCRIPTS"

set -eo pipefail

n_threads=${n_threads:=8}   # Number of threads
h2_shielding=${h2_shielding:=transported_column_background_Jeans}   # Jeans: local Jeans length column, for comparison
swift_exe=../../../../../swift
ic_file=ICs_isrf_h2_transition_radius.hdf5

glass_file="glassCube_32.hdf5"
if [ ! -e "$glass_file" ]; then
    echo "Fetching the glass file ($glass_file)..."
    "$scripts_location"/getGlass.sh 32
fi
if [ ! -e CloudyData_UVB=HM2012.h5 ]; then
    "$scripts_location"/getGrackleCoolingTable.sh
fi
"$scripts_location"/getRadiationTable.sh PopII_parsec_spectral.hdf5
"$scripts_location"/checkRadiationTable.sh PopII_parsec_spectral.hdf5 --with-isrf

# 32^3 gas particles of 0.03825 Msun at n_H = 1000 cm^-3: a 3.38 pc box
python3 "$scripts_location"/makeH2StarLitIC.py --level 5 --rho 1316.0 --mass 0.03825 \
    --h2_ratio 1e-6 --fixture "" -o "$ic_file"

rm -rf snap
mkdir snap

$swift_exe --hydro --stars --external-gravity --feedback --cooling --sync --limiter --verbose=0 \
    --threads=$n_threads -P GeajayCooling:h2_self_shielding:$h2_shielding params.yml 2>&1 | tee output.log

geajay_lib=$(ldd $swift_exe | awk '/libgeajay/ {print $3}')
python3 checkH2TransitionRadius.py . --geajay-lib "$geajay_lib"
