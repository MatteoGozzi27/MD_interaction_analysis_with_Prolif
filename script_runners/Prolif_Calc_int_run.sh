#!/bin/bash

# UV_env on pz-koch12:
# source ~/UV_venvs/prolif/bin/activate

# Variable specific for each system
system_name="8OY1_apo_F215A"
SEL="resid 200-219 and protein"
SEL_name="switch-region-II"
int_radius=6
int_perc_cutoff=20

plot=yes

MD_top="../test_data/8OY1_apo_F215A/run1/step3_input.psf"
MD_trj="../test_data/8OY1_apo_F215A/run1/step5_1_aln.xtc"
output_dir="../test-resuts"


# This for cylce does not need to be modified
for run in run1 run2 run3; do
        # Switch II
        uv run python ../scripts/Interaction_Analysis_2.0.py \
                --sim_name "${system_name}_${run}" \
                --SELs "resid 200-219 and protein" "resname GDP"\
                --SEL_names "switch-regionII" "GDP"\
                --int_radius ${int_radius} \
                --int_perc_cutoff ${int_perc_cutoff} \
                --plot ${plot} \
                --MD_top "${MD_top}" \
                --MD_trj "${MD_trj}" \
                --output_dir "../results/${system_name}/${run}/"             
done

