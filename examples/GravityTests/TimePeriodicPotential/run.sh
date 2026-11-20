#!/bin/bash

if [ ! -e cube.hdf5 ]
then
    echo "Generating initial conditions..."
    python3 makeIC.py
fi

# create output directory
if [ ! -e snap ]
then
  mkdir snap
fi

../../../swift --external-gravity --threads=8 params.yml 2>&1 | tee output.log

echo "Plotting results..."
python3 plot_result.py snap/*.hdf5
