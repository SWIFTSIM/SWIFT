#!/bin/bash

# Shared GEAR example scripts (tables, ICs, check)
scripts_location="../../../../GEAR_ICs_and_SCRIPTS"

# swift's exit status is piped into tee: without pipefail a failed run looks complete.
set -eo pipefail

n_threads=${n_threads:=8}   # Number of threads
legs="shift_0 shift_0p5 shift_0p25 shift_0p75"   # gas shifted by 0, 0.5, 0.25, 0.75 glass cells
level=5   # N = (2**level)**3 = 32768 gas particles
gas_density=100   # Hydrogen density in atom/cm^3
gas_mass=95   # Gas particle mass in Msun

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

for leg in $legs; do
    shift=${leg#shift_}
    shift=${shift//p/.}
    ic_file=IC_coarse_$leg.hdf5
    rm -rf "$leg"
    mkdir -p "$leg/snap"
    python3 "$scripts_location"/makeH2StarLitIC.py --level $level \
        --n_hydrogen $gas_density --mass $gas_mass --shift "$shift" -o "$leg/$ic_file" --fixture ""
    cp params.yml CloudyData_UVB=HM2012.h5 PopII_parsec_spectral.hdf5 "$leg"/
    # The check refuses a run whose used_parameters.yml lacks the overrides listed here.
    overrides=()
    while read -r override; do overrides+=(-P "$override"); done < <(python3 "$scripts_location"/checkH2FrontBox.py overrides coarse "$leg")
    (cd "$leg" && $swift_exe --hydro --stars --external-gravity --feedback --cooling \
        --sync --limiter --verbose=0 --threads=$n_threads "${overrides[@]}" params.yml 2>&1 | tee output.log) \
        || { echo "swift stopped on leg $leg"; exit 3; }
done

python3 "$scripts_location"/checkH2FrontBox.py coarse . ref_coarse.json
