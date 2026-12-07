# Created on 2026/03/31
# Based on ProLIF_Clc7_LIG_Interaction_Analysis_1.0.ipynb. The purpose of this .py file is to run the calculation at night on his own

import matplotlib.pyplot as plt 
import MDAnalysis as mda
import prolif as plf
from prolif.plotting.barcode import Barcode
from matplotlib.ticker import LinearLocator
import argparse

from datetime import date
import os

#%% - Functions

def barcode_plotter(fp, fig_name, fig_size=[15, 9]):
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
    plt.savefig(f"{folder_name}{namec}_{fig_name}.svg")
    #plt.show()


#%% - Variable Initialisation
parser = argparse.ArgumentParser(description="Calculating interaction during MDs using ProLIF. Optional: for protein-protein interaction the barcode can be plotted.")
parser.add_argument('--sim_name', required=True, help="Name of the simulation used to name the output file folders and names.")
parser.add_argument('--SEL', required=True, help="The interactions will be calculated between this selection and the surrounding protein atoms. The selection follows the MDanalysis syntax.")
parser.add_argument('--SEL_name', required=True, help="Selection-specific name used for the output files.")
parser.add_argument('--int_radius', type=float, help="Radius around SEL that will be used to select protein residues to calculate the interactions.")

parser.add_argument('--plot', type=bool, help="Boolean selection to generate the plot. If SEL includes only protein, the plot can be generated straight away.")

parser.add_argument("--MD_trj", required=True, help="Absolute path to the trajectory file of the MD.")
parser.add_argument("--MD_top", required=True, help="Absolute path to the topology file of the MD (either .psf or .pdb).")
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
name=os.getcwd()
directories = name.split("/")
#Name of the output folder
folder_name = date.today().strftime("%Y%m%d") + "_ProLIF_Interaction_Analysis/"

#Input files for MD analysis
namea = "../gromacs/step5_input" # a .sdf file is expected for the topology
nameb = "./step7_1_aln"

#trj specific file prefix
namec = directories[-2] + "_" + directories[-1]

#Create Output Directory
if not os.path.exists(folder_name):
    #Checks if the output directory already exixts. If not it geenrates it
    os.mkdir(folder_name)
    print(f"Created dyrectory: {folder_name}\n")
else:
    print(f"Dyrectory {folder_name} already exists! Do you want to overwrite the content?\n")

#print(f"psf file: {namea}\ntrj file: {nameb}\ntrj specific file prefix: {namec}")

#####################################################################################################################

# Load topology and trajectory
# The elements are also guessed using the most up to date feature of MDanalysis (default_guesser)
u = mda.Universe(F'{namea}.psf',  # a .psf file is expected for the topology
                 F'{nameb}.xtc',
                 to_guess=['elements'])

# PIP molecule in chain A
lig_1 = u.select_atoms("resname LIG and segid HETA")

# Protein around PIP chain A
# With this the selection is made every 1 ns of the trj, so that it accounts also for changes in the ligand env 
protein_1 = plf.select_over_trajectory(
    u,
    u.trajectory[::10],
    "protein and byres around 6.0 group LIG",
    LIG=lig_1
)

# PIP molecule in chain C
lig_2 = u.select_atoms("resname LIG and segid HETB")

# Protein around PIP chain C
# With this the selection is made every 1 ns of the trj, so that it accounts also for changes in the ligand env
protein_2 = plf.select_over_trajectory(
    u,
    u.trajectory[::10],
    "protein and byres around 6.0 group LIG",
    LIG=lig_2
)

# ATP molecule in chain A
lig_3 = u.select_atoms("resname ATP and segid HETC")

# Protein around PIP chain A
# With this the selection is made every 1 ns of the trj, so that it accounts also for changes in the ligand env 
protein_3 = plf.select_over_trajectory(
    u,
    u.trajectory[::10],
    "(protein or name MG) and byres around 6.0 group ATP",
    ATP=lig_3
)

# ATP molecule in chain A
lig_4 = u.select_atoms("resname ATP and segid HETF")

# Protein around PIP chain A
# With this the selection is made every 1 ns of the trj, so that it accounts also for changes in the ligand env 
protein_4 = plf.select_over_trajectory(
    u,
    u.trajectory[::10],
    "(protein or name MG) and byres around 6.0 group ATP",
    ATP=lig_4
)

#####################################################################################################################
# Fingerprint Calculation across the trj
interactions_LIG = ['Anionic', 'Cationic', 'HBAcceptor', 'HBDonor', 'Hydrophobic', 'PiCation', 'CationPi', 'PiStacking']
interactions_ATP = ['Anionic', 'Cationic', 'HBAcceptor', 'HBDonor', 'Hydrophobic', 'PiCation', 'CationPi', 'PiStacking', 'MetalDonor', 'MetalAcceptor']

# Calculate interactions of ligand 1
fp_1 = plf.Fingerprint(interactions_LIG, count= True)
fp_1.run(u.trajectory, lig_1, protein_1)
# Write calculated interaction fingerprints
fp_1.to_pickle(F"{folder_name}{namec}_fingerprint_LIG-A.pkl")


# Calculate interactions of ligand 2
fp_2 = plf.Fingerprint(interactions_LIG, count= True)
fp_2.run(u.trajectory, lig_2, protein_2)
# Write calculated interaction fingerprints
fp_2.to_pickle(F"{folder_name}{namec}_fingerprint_LIG-C.pkl")

# Calculate interactions of ligand 3
fp_3 = plf.Fingerprint(interactions_ATP, count= True)
fp_3.run(u.trajectory, lig_3, protein_3)
# Write calculated interaction fingerprints
fp_3.to_pickle(F"{folder_name}{namec}_fingerprint_ATP-A.pkl")

# Calculate interactions of ligand 3
fp_4 = plf.Fingerprint(interactions_ATP, count= True)
fp_4.run(u.trajectory, lig_4, protein_4)
# Write calculated interaction fingerprints
fp_4.to_pickle(F"{folder_name}{namec}_fingerprint_ATP-C.pkl")

# Read intractions from file
fp_1 = plf.Fingerprint.from_pickle(f"{folder_name}{namec}_fingerprint_LIG-A.pkl")
fp_2 = plf.Fingerprint.from_pickle(f"{folder_name}{namec}_fingerprint_LIG-C.pkl")
fp_3 = plf.Fingerprint.from_pickle(f"{folder_name}{namec}_fingerprint_ATP-A.pkl")
fp_4 = plf.Fingerprint.from_pickle(f"{folder_name}{namec}_fingerprint_ATP-C.pkl")

# Barcode Plotting 
barcode_plotter(fp_1, "Clc7_LIG-A")
barcode_plotter(fp_2, "Clc7_LIG-C")
barcode_plotter(fp_3, "Clc7_ATP-A")
barcode_plotter(fp_4, "Clc7_ATP-C")
