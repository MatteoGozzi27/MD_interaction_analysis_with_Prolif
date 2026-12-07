#!/bin/bash

# UV_env on pz-koch12:
# source ~/UV_venvs/prolif/bin/activate

# Variable specific for each system
funct_groups_PIP='{"P_1": [33, 34, 35, 36, 41], "OH_2": [30, 43], "OH_3":[29, 86], "OH_4":[28, 85], "P_5": [27, 38, 39, 40, 42], "OH_6":[37, 87], "Ac_1":[8, 31, 32], "Ac_2":[3, 14, 26]}'
funct_groups_ATP='{"Adenine": [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18], "OH_2": [21, 22], "OH_3":[25, 26], "P_alpha":[30, 31, 32, 33], "P_beta": [34, 35, 36, 37], "P_gamma":[38, 39, 40, 41, 42]}'
system_name="PI5P"


# This for cylce does not need to be modified
for run in run1 run2 run3; do
    if [ $run == "run1" ]; then
        uv run python ../scripts/20260512_Clc7_Prolif_Plotter_by_funct_group.py \
                --funct_groups_PIP "$funct_groups_PIP" \
                --funct_groups_ATP "$funct_groups_ATP" \
                --data "/home/m/mgozzi/storage/Clc7/dynamics/260201_${system_name}/${run}/20260331_ProLIF_Interaction_Analysis/" \
                --output "../results/${system_name}/${run}/" \
                --sim_name "${system_name}_${run}"
    else
        uv run python ../scripts/20260512_Clc7_Prolif_Plotter_by_funct_group.py \
            --funct_groups_PIP "$funct_groups_PIP" \
            --funct_groups_ATP "$funct_groups_ATP" \
            --data "/home/m/mgozzi/storage/Clc7/dynamics/260201_${system_name}/${run}/20260401_ProLIF_Interaction_Analysis/" \
            --output "../results/${system_name}/${run}/" \
            --sim_name "${system_name}_${run}"
    fi
done

