#!/bin/bash

set -eo pipefail

# Generate the potential and the initial conditions if they are not present.
if [ ! -e mw_lmc_potential.ini ] || [ ! -e test_particle.hdf5 ]
then
    echo "Building the time-dependent MW+LMC potential and the tracer particle IC..."
    python3 build_mw_lmc_potential.py
fi

../../../swift --external-gravity --threads=1 params.yml 2>&1 | tee output.log

python3 ./plotorbit.py
