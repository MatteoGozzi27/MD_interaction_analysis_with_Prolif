#!/bin/bash

# UV_env:
# source ~/.venv/uv/prolif/bin/activate

# Variable specific for each system
system_name="PI3P_New"
int_perc_cutoff=10
ns_per_frame=0.1 # time between two trj frames, used for the x axis

# One entry per ligand. The name has to be present in the .pkl file names: "LIG" is used for both LIG-A and LIG-C
funct_groups='{
    "LIG": {"P_1": [32, 33, 34, 35, 38], "OH_2": [29, 85], "P_3": [28, 39, 40, 41, 42], "OH_4": [27, 84], "OH_5": [37, 87], "OH_6": [36, 86], "Ac_1": [8, 30, 31], "Ac_2": [3, 14, 26]},
    "ATP": {"Adenine": [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18], "OH_2": [21, 22], "OH_3": [25, 26], "P_alpha": [30, 31, 32, 33], "P_beta": [34, 35, 36, 37], "P_gamma": [38, 39, 40, 41, 42]}
}'


# This for cycle does not need to be modified
for run in run1 run2 run3; do
    uv run python ../scripts/Prolif_Plotter_by_funct_group_2.0.py \
            --sim_name "${system_name}_${run}" \
            --funct_groups "${funct_groups}" \
            --int_perc_cutoff ${int_perc_cutoff} \
            --ns_per_frame ${ns_per_frame} \
            --data_dir "../test_data/${system_name}/${run}/" \
            --output_dir "../test-results/${system_name}/${run}/"
done
