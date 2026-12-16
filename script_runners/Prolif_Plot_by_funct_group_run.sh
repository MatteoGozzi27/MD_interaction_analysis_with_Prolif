#!/bin/bash

# UV_env:
# source ~/.venv/uv/prolif/bin/activate

# Variable specific for each system
system_name="PI3P_New"
data_dir="../test_data/${system_name}" # folder containing the run folders
int_perc_cutoff=10
ns_per_frame=0.1 # time between two trj frames, used for the x axis

# One entry per ligand. The name has to be present in the .pkl file names: "LIG" is used for both LIG-A and LIG-C
funct_groups='{
    "LIG": {"P_1": [32, 33, 34, 35, 38], "OH_2": [29, 85], "P_3": [28, 39, 40, 41, 42], "OH_4": [27, 84], "OH_5": [37, 87], "OH_6": [36, 86], "Ac_1": [8, 30, 31], "Ac_2": [3, 14, 26]},
    "ATP": {"Adenine": [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18], "OH_2": [21, 22], "OH_3": [25, 26], "P_alpha": [30, 31, 32, 33], "P_beta": [34, 35, 36, 37], "P_gamma": [38, 39, 40, 41, 42]}
}'

# Detects the replicas: all the folders named run1, run2, ... in data_dir
runs=()
for run_dir in "${data_dir}"/run[0-9]*/; do
        [ -d "${run_dir}" ] && runs+=("$(basename "${run_dir}")")
done
n_runs=${#runs[@]}
if [ ${n_runs} -eq 0 ]; then
        echo "Error: no run folders found in ${data_dir}"
        exit 1
fi

# The plotting of each replica uses a single core: the replicas are run in parallel, at most one for each available core
n_cores=20
echo "Found ${n_runs} replicas (${runs[*]}): running up to ${n_cores} of them in parallel"


# This for cycle does not need to be modified
for run in "${runs[@]}"; do
    # If all the cores are in use, waits for one replica to finish
    [ $(jobs -rp | wc -l) -ge ${n_cores} ] && wait -n
    {
    uv run python ../scripts/Prolif_Plotter_by_funct_group_2.0.py \
            --sim_name "${system_name}_${run}" \
            --funct_groups "${funct_groups}" \
            --int_perc_cutoff ${int_perc_cutoff} \
            --ns_per_frame ${ns_per_frame} \
            --data_dir "${data_dir}/${run}/" \
            --output_dir "../test-results/${system_name}/${run}/" &&
    echo "Finished ${system_name} ${run}"
    } &
done
wait
echo "All runs completed."
