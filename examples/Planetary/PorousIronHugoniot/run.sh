#!/bin/bash

set -eo pipefail

run() {
    case=$1
    v_imp=$2
    t_end=$(python3 makeIC.py $case $v_imp)
    ../../../swift --hydro --threads=8 hugoniot.yml \
        -P InitialConditions:file_name:./${case}_${v_imp}.hdf5 \
        -P Snapshots:basename:${case}_${v_imp} \
        -P TimeIntegration:time_end:$t_end \
        -P Snapshots:delta_time:$(python3 -c "print($t_end / 10)") \
        -P EoS:Til_custom_0_mat_params_file:./Til_iron_mat_params_${case}.yml \
        2>&1 | tee output_${case}_${v_imp}.log
}

for v_imp in 500 1000 1500 2500 3500 7000 11000; do
    run fig1 $v_imp
    run fig1_original $v_imp
done
for v_imp in 300 600 1000 2000 4000; do
    run table4 $v_imp
done
for v_imp in 50 100 200 400; do
    run table2 $v_imp
done

python3 plotHugoniot.py
python3 plotHugoniot.py fig1 2500
