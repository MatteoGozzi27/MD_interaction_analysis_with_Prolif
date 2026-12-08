#!/bin/bash

# UV_env on pz-koch12:
# source ~/UV_venvs/prolif/bin/activate

# Variable specific for each system
system_name="8OY1_Apo"
SEL="resid 200-219 and protein"
SEL_name="switch-region-II"
int_radius=6
int_perc_cutoff=20
plot=yes


# This for cylce does not need to be modified
for run in run1 run2 run3; do
        # Switch II
        uv run python ../scripts/Interaction_Analysis_2.0.py \
                --sim_name "${system_name}_${run}" \
                --SELs "${SEL}" \
                --SEL_names "${SEL_name}" \
                --int_radius ${int_radius} \
                --int_perc_cutoff ${int_perc_cutoff} \
                --plot ${plot} \
                --MD_top "/home/nwz.wwu.de/mgozzi/storage/GIV_inhibitors/dynamics/8OY1_Apo/${run}/step3_input.psf" \
                --MD_trj "/home/nwz.wwu.de/mgozzi/storage/GIV_inhibitors/dynamics/8OY1_Apo/${run}/step5_1_aln.xtc" \
                --output_dir "../results/${system_name}/${run}/"             
done

