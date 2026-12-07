#!/bin/bash

# UV_env on pz-koch12:
# source ~/UV_venvs/prolif/bin/activate

# Variable specific for each system
system_name="PI5P"
LIG_name="LIG-A"
funct_groups_LIG='{"P_1": [33, 34, 35, 36, 41], "OH_2": [30, 43], "OH_3":[29, 86], "OH_4":[28, 85], "P_5": [27, 38, 39, 40, 42], "OH_6":[37, 87], "Ac_1":[8, 31, 32], "Ac_2":[3, 14, 26]}'



# This for cylce does not need to be modified
for run in run1 run2 run3; do
        uv run python ../scripts/Prolif_Plotter_by_funct_group.py \
                --sim_name "${system_name}_${run}" \
                --LIG_name "${LIG_name}" \
                --funct_groups_LIG "${funct_groups_LIG}" \
                --data_dir "/home/m/mgozzi/storage/Clc7/dynamics/260201_${system_name}/${run}/20260331_ProLIF_Interaction_Analysis/" \
                --output_dir "../results/${system_name}/${run}/" \                
done

