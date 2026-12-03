#!/bin/bash

set -eo pipefail

THREADS=${THREADS:-8}
SWIFT=${SWIFT:-../../../../swift}
OPTIONS="--cosmology --self-gravity --power --threads=$THREADS"

# Fetch the initial conditions if they are not present.
if [ ! -e small_cosmo_volume.hdf5 ]
then
    echo "Fetching initial conditions for the small cosmological volume example..."
    ./getIC.sh
fi

# Rescale the particle masses to the decaying dark matter cosmology
if [ ! -e small_cosmo_volume_dcdm.hdf5 ]
then
    python3 rescale_ic_masses.py small_cosmo_volume.hdf5 decaying_dm.yml small_cosmo_volume_dcdm.hdf5
fi

# 1. Full run
mkdir -p run && cd run
$SWIFT $OPTIONS ../decaying_dm.yml \
    -P InitialConditions:file_name:../small_cosmo_volume_dcdm.hdf5 2>&1 | tee output.log
cd ..

# 2. Reference LCDM run with the same present-day matter density
mkdir -p lcdm && cd lcdm
$SWIFT $OPTIONS ../decaying_dm.yml \
    -P InitialConditions:file_name:../small_cosmo_volume.hdf5 \
    -P Cosmology:Omega_cdm:0.2305 -P Cosmology:Omega_dcdmdr_0:0. 2>&1 | tee output.log
cd ..

# Checks of the particle masses and plot of the power spectra
python3 check_masses.py decaying_dm.yml small_cosmo_volume_dcdm.hdf5 run
python3 plot_power.py run lcdm
