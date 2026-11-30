#!/bin/bash

# Shared GEAR example scripts (tables, plotting)
scripts_location="../../../../GEAR_ICs_and_SCRIPTS"

# make run.sh fail if a subcommand fails. pipefail matters here specifically:
# swift's own exit code is piped into `tee output.log`, and without it a
# crashed/errored swift run still lets the pipeline "succeed" (tee's own
# exit code), silently producing a run_name output directory that looks
# complete but only contains a startup-error log.
set -eo pipefail

config=${config:="thin"}  #thin or thick

# thin and thick differ only in the initial H2 abundance, which sets the
# column Grackle's local self-shielding estimate sees.
# The snapshot spacing is one gas step: time_end / 2^8 for dt_max 1.6e-10.
# Set delta_time to the new step if you change time_end, dt_max or level.
star_mass_default=29.7
time_end_default=2.6e-8
delta_time_default=1.015625e-10
initial_metallicity_default=0
extra_swift_args_default=""
case "$config" in
    thin)
	nH2_ratio_default=5e-10
	;;
    thick)
	nH2_ratio_default=3.1e-5
	extra_swift_args_default="-n 199"
	;;
    *)
	echo "Unknown config '$config'. Use thin or thick."
	exit 1
	;;
esac

n_threads=${n_threads:=8}  #Number of threads to use
gas_density=${gas_density:=1e3} #Gas density in atom/cm^3
gas_particle_mass=${gas_mass:=0.1} #Mass of the gas particles (Msun)
star_mass=${star_mass:=$star_mass_default} #Star mass (Msun)
star_type=${star_type:="single_star"}
level=${level:=5} #Resolution level: N = (2**level)**3 gas particles
nH2_ratio=${nH2_ratio:=$nH2_ratio_default} #GrackleCooling:initial_nH2I_to_nH_ratio override
h2_self_shielding=${h2_self_shielding:=3} #GrackleCooling:H2_self_shielding override (0=off, 2=kernel support radius, 3=local Jeans length)
h2_self_shielding_path=${h2_self_shielding_path:="kernel_radius"} #GrackleCooling:H2_self_shielding_path override, mode 2 only (kernel_radius or kernel_diameter)
time_end=${time_end:=$time_end_default} #TimeIntegration:time_end override (internal units)
dt_max=${dt_max:=1.6e-10} #TimeIntegration:dt_max override (internal units)
delta_time=${delta_time:=$delta_time_default} #Snapshots:delta_time override (internal units)
max_star_dt_myr=${max_star_dt_myr:=1e-7} #Stars:max_timestep_young_Myr override
min_star_dt_myr=${min_star_dt_myr:=1e-9} #Stars:min_star_timestep_Myr override
initial_metallicity=${initial_metallicity:=$initial_metallicity_default} #GEARChemistry:initial_metallicity override (Z/Zsun)
run_name=${run_name:=""}
library=${library:="grackle"} #Cooling library of the build: grackle (grackle_2 or grackle_3) or geajay (geajay_3)
extra_swift_args=${extra_swift_args-$extra_swift_args_default} #Extra swift arguments (default: -n 199 for thick, a run of 200 steps)

# Remove the ICs
if [ -e ICs_isrf_h2_photodissociation.hdf5 ]
then
    rm ICs_isrf_h2_photodissociation.hdf5
fi

glass_n=$((2**level))
glass_file="glassCube_${glass_n}.hdf5"
if [ ! -e "$glass_file" ]
then
    echo "Fetching initial glass file (${glass_file})..."
    "$scripts_location"/getGlass.sh $glass_n
fi

# Get the Grackle cooling table
if [ ! -e CloudyData_UVB=HM2012.h5 ]
then
    echo "Fetching the Cloudy tables required by Grackle..."
    "$scripts_location"/getGrackleCoolingTable.sh
fi

"$scripts_location"/getRadiationTable.sh PopII_parsec_spectral.hdf5 || exit 1

# Stop here on a table the radiation reader cannot use, rather than
# aborting at start-up once the initial conditions are built.
"$scripts_location"/checkRadiationTable.sh PopII_parsec_spectral.hdf5 --with-isrf || exit 1

echo "Generating initial conditions to run the example..."
ic_output=$(python3 makeIC.py --level $level --rho $gas_density \
	--mass $gas_particle_mass --star_mass $star_mass \
	--star_type $star_type \
    -o ICs_isrf_h2_photodissociation.hdf5)
echo "$ic_output"

# Create output directory
DIR=snap
if [ -d "$DIR" ];
then
    echo "$DIR directory exists. Its content will be removed."
    rm -r $DIR
else
    echo "$DIR directory does not exists. It will be created."
    mkdir $DIR
fi

printf "Running the %s configuration...\n" "$config"

if [ "$library" = "geajay" ]; then
    # geajay shields with the Jeans length of params_geajay.yml: it has no mode 0 or 2
    [ "$h2_self_shielding" = 3 ] || { echo "library=geajay needs h2_self_shielding=3."; exit 1; }
    params_file=params_geajay.yml
    cooling_args="-P GeajayCooling:initial_h2i_to_h_ratio:$nH2_ratio"
else
    params_file=params.yml
    cooling_args="-P GrackleCooling:initial_nH2I_to_nH_ratio:$nH2_ratio -P GrackleCooling:H2_self_shielding:$h2_self_shielding -P GrackleCooling:H2_self_shielding_path:$h2_self_shielding_path"
fi

../../../../../swift --hydro --stars --external-gravity --feedback --cooling \
		   --sync --limiter --verbose=0 --threads=$n_threads \
		   -P TimeIntegration:time_end:$time_end \
		   -P TimeIntegration:dt_max:$dt_max \
		   -P Snapshots:delta_time:$delta_time \
		   -P Statistics:delta_time:$delta_time \
		   -P GEARChemistry:initial_metallicity:$initial_metallicity \
		   $cooling_args \
		   -P Stars:max_timestep_young_Myr:$max_star_dt_myr \
		   -P Stars:min_star_timestep_Myr:$min_star_dt_myr \
		   $extra_swift_args $params_file 2>&1 | tee output.log

if [ -z "$run_name" ]; then
    echo "run_name is empty."
else
    if [ -d "$run_name" ]; then
	echo "$run_name directory exists. Nothing will be moved."
    else
	echo "$run_name directory does not exists. It will be created."
	mkdir -p $run_name
	mv snap $run_name
	mv output.log $run_name
	mv timesteps.txt $run_name
	mv statistics.txt $run_name
	mv unused_parameters.yml $run_name
	mv used_parameters.yml $run_name
    fi
fi
