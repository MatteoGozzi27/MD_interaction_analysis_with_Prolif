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

def plotter(df_bin, df_perc, int_perc_cutoff, len_trj_ns, outpath, size=[15, 9], x_label="Time (ns)"):
    # Style definition
    #plt.style.use('~/file_preziosi/matplotlib_style_sheets/papers.mplstyle')
    Barcode.COLORS["PiStacking"] = "#D200FF"
    Barcode.COLORS["Hydrophobic"] = "#FFB83D"
    Barcode.COLORS["Anionic"] = "#1100fc"

    # Filtering only interactions with occurrency >= int_perc_cutoff
    mask = df_perc.iloc[0] >= int_perc_cutoff
    common_cols = df_bin.columns.intersection(df_perc.columns)
    df_binary_filt = df_bin.loc[:, common_cols].loc[:, mask]
    df_perc_filt = df_perc.loc[:, common_cols].loc[:, mask]
    
    # Check if there are any interactions to plot
    if len(df_binary_filt.columns) == 0:
        print(f"No interactions above {int_perc_cutoff}% cutoff for this selection.")
        return

    plt.clf()
    barcode_plotter = Barcode(df_binary_filt)
    ax = barcode_plotter.display(
        figsize=size,
        #dpi=600,
    )

    # Barcode Formatting
    ## X Ticks Formatting - Currently plots 11 ticks
    ax.tick_params(axis='y', pad=7, )
    n_ticks = 11
    ax.xaxis.set_major_locator(LinearLocator(numticks=n_ticks)) 
    ax.set_xticks(ax.get_xticks()) # This fixes the tick position and solves the Userwarning
    x_ticks_labels = [int(t * len_trj_ns/(n_ticks-1)) for t in range(0,n_ticks) ]
    print(x_ticks_labels)
    ax.set_xticklabels(x_ticks_labels, size=20)       
    ax.set_xlabel(x_label, size=24, labelpad=20)

    ## Y Labels
    labels_y_left = []
    for l in ax.get_yticklabels():
        parts = str(l.get_text()).split("-")
        residue = parts[0].split(".")[0]  # Remove .X chain-identifying suffix from the labels
        chain = parts[1].split(".")[0]    # Remove .X chain-identifying suffix from the labels
        labels_y_left.append(f"{residue} - {chain}")

    labels_y_right = []
    for (columnName, value) in df_perc_filt.iloc[0].items():
        labels_y_right.append("%.2f" % value + " %")

    ax.set_yticks(ax.get_yticks()) # This fixes the tick position and solves the Userwarning
    ax.set_yticklabels(labels_y_left)

    ax_right = ax.secondary_yaxis('right')
    ax_right.set_yticks(list(range(len(labels_y_right))))
    ax_right.set_yticklabels(labels_y_right)
    ax_right.tick_params(axis='y', pad=7)

    # Legend
    legend = ax.get_legend()
    handles = legend.legend_handles
    labels = [t.get_text() for t in legend.get_texts()]
    legend.remove()
    ax.legend(handles, labels, 
                   loc='upper left', 
                   bbox_to_anchor=(1.15, 1), # x > 1 pushes the legend out of the plot
                   frameon=False)

    fig = ax.get_figure()
    plt.tight_layout()
    plt.savefig(outpath)
    plt.show()


#%% - Variable Initialisation
parser = argparse.ArgumentParser(description="Calculating interaction during MDs using ProLIF. Optional: for protein-protein interaction the barcode can be plotted.")
parser.add_argument('--sim_name', required=True, 
                    help="Name of the simulation used to name the output file folders and names. I has to include the run number (es. _run1)")
parser.add_argument('--SELs', required=True, nargs='+', 
                    help="The interactions will be calculated between this selection and the surrounding protein atoms. The selection follows the MDanalysis syntax.")
parser.add_argument('--SEL_names', required=True, nargs='+', 
                    help="Selection-specific name used for the output files.")
parser.add_argument('--int_radius', type=float, 
                    help="Radius around SEL that will be used to select protein residues to calculate the interactions.")
parser.add_argument('--int_perc_cutoff', type=int,
                    help='Minimum persistency for an interaction to be plotted. It is required if the plots are generated')

parser.add_argument('--plot', type=bool, 
                    help="Boolean selection to generate the plot. If SEL includes only protein, the plot can be generated straight away.")

parser.add_argument("--MD_top", required=True, 
                    help="Absolute path to the topology file of the MD (either .psf or .pdb).")
parser.add_argument("--MD_trj", required=True, 
                    help="Absolute path to the trajectory file of the MD.")
parser.add_argument("--output_dir", required=True, 
                    help="Absolute path to the output folder.")
args = parser.parse_args()


sim_name = args.sim_name
SELs = args.SELs
SEL_names = args.SEL_names
int_radius = args.int_radius
int_perc_cutoff = args.int_perc_cutoff

plot = args.plot

MD_trj = args.MD_trj
MD_top = args.MD_top
output_dir = args.output_dir

if len(SEL_names) != len(SELs):
    parser.error(f"Number of selections ({len(SELs)}) must match number of names ({len(SEL_names)})")

if plot and int_perc_cutoff is None:
    parser.error("When plot == True --int_perc_cutoff must be specified")

#%%
sim_name = "8OY1_apo_F215A_run1"
SELs = ["resid 200-219 and protein"]
SEL_names = ["switch-region-II"]
int_radius = 6
int_perc_cutoff = 10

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

for SEL, SEL_name in zip(SELs, SEL_names):
    sel = u.select_atoms(SEL)

    # With this the selection is made every 10 trj frames (1 ns with timestep 2 fs and frames written every 50000 steps), so that it accounts also for changes in the selection env 
    protein = plf.select_over_trajectory(
        u,
        u.trajectory[::10],
        f"protein and byres around {int_radius} group SEL",
        SEL=sel
    )

    # Fingerprint Calculation across the trj
    interactions_set = ['Anionic', 'Cationic', 'HBAcceptor', 'HBDonor', 'Hydrophobic', 'PiCation', 'CationPi', 'PiStacking', 'MetalDonor', 'MetalAcceptor']

    # Calculate interactions of the selection
    fp = plf.Fingerprint(interactions_set, count= True)
    fp.run(u.trajectory, sel, protein)
    # Write calculated interaction fingerprints
    fp.to_pickle(os.path.join(output_path, f'{today}_{sim_name}_int-fingerprint_{SEL_name}_{int_radius}.pkl'))

    df_binary = fp.to_dataframe() > 0
    df_perc = df_binary.mean().sort_values(ascending=False).to_frame(name="%").T*100
    df_perc.to_csv(os.path.join(output_path, f'{today}_{sim_name}_int-perc_{SEL_name}_{int_radius}'), sep='\t', encoding='utf-8')

    if plot:
        plotter(df_binary, df_perc, 
                int_perc_cutoff, 
                len(u.trajectory)/10, 
                os.path.join(output_path, f'{today}_{sim_name}_interactions_{SEL_name}_radius-{int_radius}_above-{int_perc_cutoff}.svg'))

# %%
