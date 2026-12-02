#!/bin/bash

# Shared GEAR example scripts (tables, ICs, check)
scripts_location="../../../../GEAR_ICs_and_SCRIPTS"

# swift's exit status is piped into tee: without pipefail a failed run looks complete.
set -eo pipefail

n_threads=${n_threads:=8}   # Number of threads
densities=${densities:="1e4 1e5 1e6"}   # Hydrogen densities in atom/cm^3, one box each
level=5   # N = (2**level)**3 = 32768 gas particles

glass_file="glassCube_$((2**level)).hdf5"
if [ ! -e "$glass_file" ]; then
    echo "Fetching the glass file ($glass_file)..."
    "$scripts_location"/getGlass.sh $((2**level)) || exit 3
fi
python3 "$scripts_location"/checkH2FrontBox.py glass "$glass_file" || exit 3
if [ ! -e CloudyData_UVB=HM2012.h5 ]; then
    "$scripts_location"/getGrackleCoolingTable.sh || exit 3
fi
"$scripts_location"/getRadiationTable.sh PopII_parsec_spectral.hdf5 || exit 3
"$scripts_location"/checkRadiationTable.sh PopII_parsec_spectral.hdf5 --with-isrf || exit 3

swift_exe=../../../../../../swift
worst_status=0

for density in $densities; do
    box=nH$density
    read -r n_hydrogen gas_mass < <(python3 "$scripts_location"/checkH2FrontBox.py gas "$density")
    rm -rf "$box"
    mkdir -p "$box/snap"
    python3 "$scripts_location"/makeH2StarLitIC.py --level $level \
        --n_hydrogen "$n_hydrogen" --mass "$gas_mass" -o "$box/IC_$box.hdf5" --fixture ""
    cp params.yml CloudyData_UVB=HM2012.h5 PopII_parsec_spectral.hdf5 "$box"/
    # The check refuses a run whose used_parameters.yml lacks the overrides listed here.
    overrides=()
    while read -r override; do overrides+=(-P "$override"); done < <(python3 "$scripts_location"/checkH2FrontBox.py overrides dense "$density")
    (cd "$box" && $swift_exe --hydro --stars --external-gravity --feedback --cooling \
        --sync --limiter --verbose=0 --threads=$n_threads "${overrides[@]}" params.yml 2>&1 | tee output.log) \
        || { echo "swift stopped on box $box"; exit 3; }

    status=0
    python3 "$scripts_location"/checkH2FrontBox.py dense "$box" ref_$box.json || status=$?
    [ "$status" -gt "$worst_status" ] && worst_status=$status
done

exit $worst_status
