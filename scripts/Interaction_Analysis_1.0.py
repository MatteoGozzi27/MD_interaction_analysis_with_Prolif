# Last Mod: 2026/12/07

# Created on 2026/03/31
# Based on ProLIF_Clc7_LIG_Interaction_Analysis_1.0.ipynb. The purpose of this .py file is to run the calculation at night on his own

#%%
import matplotlib.pyplot as plt 
import MDAnalysis as mda
import prolif as plf
from prolif.plotting.barcode import Barcode
from matplotlib.ticker import LinearLocator
import argparse

from datetime import date
import os

#%% - Functions

def barcode_plotter(fp, output_path, output_name, fig_size=[15, 9]):
    #style definition
    #plt.style.use('/nfs/home/mgozzi/Presentations_Posters/matplotlib_style_sheets/papers.mplstyle')
    Barcode.COLORS["PiStacking"] = "#D200FF"
    Barcode.COLORS["Hydrophobic"] = "#FFB83D"
    Barcode.COLORS["Anionic"] = "#1100fc"

    # Barcode generation

    #%matplotlib ipympl
    ax = fp.plot_barcode(
        figsize=fig_size
    )

    # Barcode Formatting

    ## X Ticks
    ax.tick_params(axis='y', pad=7)
    ax.xaxis.set_major_locator(LinearLocator(numticks=11))
    ax.set_xticklabels([0,50,100,150,200,250,300,350,400,450,500])
    ax.set_xlabel("Time (ns)")

    ## Y Labels
    new_labels = [tick.get_text()[:-3] for tick in ax.get_yticklabels()]
    ax.set_yticklabels(new_labels)
    ax.get_legend().remove()

    fig = ax.get_figure()
    plt.tight_layout()
    plt.savefig(f"{output_path}_{output_name}.svg")
    #plt.show()


#%% - Variable Initialisation
parser = argparse.ArgumentParser(description="Calculating interaction during MDs using ProLIF. Optional: for protein-protein interaction the barcode can be plotted.")
parser.add_argument('--sim_name', required=True, help="Name of the simulation used to name the output file folders and names. I has to include the run number (es. _run1)")
parser.add_argument('--SEL', required=True, help="The interactions will be calculated between this selection and the surrounding protein atoms. The selection follows the MDanalysis syntax.")
parser.add_argument('--SEL_name', required=True, help="Selection-specific name used for the output files.")
parser.add_argument('--int_radius', type=float, help="Radius around SEL that will be used to select protein residues to calculate the interactions.")

parser.add_argument('--plot', type=bool, help="Boolean selection to generate the plot. If SEL includes only protein, the plot can be generated straight away.")

parser.add_argument("--MD_top", required=True, help="Absolute path to the topology file of the MD (either .psf or .pdb).")
parser.add_argument("--MD_trj", required=True, help="Absolute path to the trajectory file of the MD.")
parser.add_argument("--output_dir", required=True, help="Absolute path to the output folder.")
args = parser.parse_args()


sim_name = args.sim_name
SEL = args.SEL
SEL_name = args.SEL_name
int_radius = args.int_int_radius

plot = args.plot

MD_trj = args.MD_trj
MD_top = args.MD_top
output_dir = args.output_dir


#%%
sim_name = "8OY1_apo_F215A_run1"
SEL = "resid 200-219 and protein"
SEL_name = "switch-region-II"
int_radius = 6

plot = True

MD_top = "../test_data/8OY1_apo_F215A/run1/step3_input.psf"
MD_trj = "../test_data/8OY1_apo_F215A/run1/step5_1_aln.xtc"
output_dir = "../test-resuts"

#%%
today = date.today().strftime("%Y%m%d")
output_path = os.path.join(output_dir, sim_name)

#Create Output Directory
if not os.path.exists(output_path):
    #Checks if the output directory already exixts. If not it geenrates it
    os.makedirs(output_path)
    print(f"Created directory: {output_path}\n")
else:
    print(f"Directory {output_path} already exists! Do you want to overwrite the content?\n")

#%%
# Load topology and trajectory
# The elements are also guessed using the most up to date feature of MDanalysis (default_guesser)
u = mda.Universe(MD_top,  # a .psf file is expected for the topology
                 MD_trj,
                 to_guess=['elements'],
                 )

sel = u.select_atoms(SEL)

# Protein around PIP chain A
# With this the selection is made every 10 trj frames (1 ns with timestep 2 fs and frames written every 50000 steps), so that it accounts also for changes in the selection env 
protein = plf.select_over_trajectory(
    u,
    u.trajectory[::10],
    f"protein and byres around {int_radius} group SEL",
    SEL=sel
)


#%%
# Fingerprint Calculation across the trj
interactions_set = ['Anionic', 'Cationic', 'HBAcceptor', 'HBDonor', 'Hydrophobic', 'PiCation', 'CationPi', 'PiStacking', 'MetalDonor', 'MetalAcceptor']

# Calculate interactions of ligand 1
fp = plf.Fingerprint(interactions_set, count= True)
fp.run(u.trajectory, sel, protein)
# Write calculated interaction fingerprints
fp.to_pickle(os.path.join(output_path, f'{today}_{sim_name}_int-fingerprint_{SEL_name}_{int_radius}.pkl'))

#%%
if plot:
    barcode_plotter(fp, output_path, f'{today}_{sim_name}_interactions_{SEL_name}_{int_radius}.svg')


# %%
