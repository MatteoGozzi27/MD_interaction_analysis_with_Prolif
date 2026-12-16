#!/bin/bash

# UV_env on pz-koch12:
# source ~/UV_venvs/prolif/bin/activate

# Variable specific for each system
# If more selections are used, they should be contained between () in the SEL and SEL_name variables
system_name="8OY1_Apo"
MD_dir="/home/nwz.wwu.de/mgozzi/storage/GIV_inhibitors/dynamics/${system_name}" # folder containing the run folders
SEL="resid 200-219 and protein"
SEL_name="switch-region-II"
int_radius=6
int_perc_cutoff=20
plot=yes

# Detects the replicas: all the folders named run1, run2, ... in MD_dir
runs=()
for run_dir in "${MD_dir}"/run[0-9]*/; do
        [ -d "${run_dir}" ] && runs+=("$(basename "${run_dir}")")
done
n_runs=${#runs[@]}
if [ ${n_runs} -eq 0 ]; then
        echo "Error: no run folders found in ${MD_dir}"
        exit 1
fi

# ProLIF already parallelises each run: the available cores are equally divided between the replicas
n_cores=20
PROLIF_N_JOBS=$(( n_cores / n_runs ))
[ ${PROLIF_N_JOBS} -lt 1 ] && PROLIF_N_JOBS=1
export PROLIF_N_JOBS
echo "Found ${n_runs} replicas (${runs[*]}): using ${PROLIF_N_JOBS} workers for each of them (${n_cores} cores available)"


# This for cylce does not need to be modified
for run in "${runs[@]}"; do
        {
        uv run python ../scripts/Interaction_Analysis_2.1.py \
                --sim_name "${system_name}_${run}" \
                --SELs "${SEL}" \
                --SEL_names "${SEL_name}" \
                --int_radius ${int_radius} \
                --int_perc_cutoff ${int_perc_cutoff} \
                --plot ${plot} \
                --MD_top "${MD_dir}/${run}/step3_input.psf" \
                --MD_trj "${MD_dir}/${run}/step5_1_aln.xtc" \
                --output_dir "../test-results/${system_name}/${run}/" &&
    echo "Finished ${system_name} ${run}"
    } &
done
wait
echo "All runs completed."
