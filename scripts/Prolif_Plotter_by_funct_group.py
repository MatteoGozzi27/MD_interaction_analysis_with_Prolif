#2026/05/12
# This script groups the ligand-protein interactions by the defined functional group of the ligand, and thene generates the respective plot
# The newly grouped dataframe is also saved

# UV_env on pz-koch12:
# source ~/UV_venvs/prolif/bin/activate

import matplotlib.pyplot as plt 
import prolif as plf
from prolif.plotting.barcode import Barcode
from matplotlib.ticker import LinearLocator
import pandas as pd

import argparse
import json

from datetime import date
import os

# Functions

# This function takes fp database ad creates a df in which interaction is indicated for the specific ligand functional gropu that participates
def group_df_by_functional_group(funct_groups, fp):
    
    custom_interactions = []
    for frame, residue_pairs in fp.ifp.items():
        for (lig_res, prot_res), interactions in residue_pairs.items():
            for interaction_name, metadata_tuple in interactions.items():
                
                for metadata in metadata_tuple:
                    # Extract the ligand atoms involved in the interaction
                    lig_atoms = metadata.get("indices", {}).get("ligand", [])
                                    
                    in_funct_groups = False # This flag is used to indicate if the extracted ligand atoms belong to one of the defined groups
                    
                    # Check if the ligand atoms involved in the interaction belong to a group
                    for group_name, group_atoms in funct_groups.items():

                        # If any atom in the functional group is involved in the interaction, the "ligand" record in the df is updated with the group_name
                        if any(atom in group_atoms for atom in lig_atoms):
                            custom_interactions.append({
                                "Frame": frame,
                                "ligand": group_name, # instead of the general ligand name, the group name is inserted
                                "protein": prot_res,
                                "interaction": interaction_name,
                                "value": True
                            })
                            in_funct_groups = True
                    
                    # Grouping interactions involving ligand residues which are not incuded in any of the defined groups
                    if not in_funct_groups:
                        custom_interactions.append({
                            "Frame": frame,
                            "ligand": "Other", # group name for the atoms not folling in any user defined group
                            "protein": prot_res,
                            "interaction": interaction_name,
                            "value": True
                        })

    df_custom = pd.DataFrame(custom_interactions)

    # Generating a list of the functional groups to use to group the interactions
    label_order = []
    for l in funct_groups:
        label_order.append(l)
    label_order.append("Other")

    # Generates a category for sorting based on the custom order
    df_custom["ligand"] = pd.Categorical(
        df_custom["ligand"], 
        categories=label_order, 
        ordered=True
    )

    if not df_custom.empty:
        # This checks for duplicate interactions. With the count=True option, each functional group could establish the same interaction type with the same residue multiple times
        # The barcode plotter would not work if the same interactions is present more than once
        df_custom = df_custom.drop_duplicates(subset=["Frame", "ligand", "protein", "interaction"])
        
        # The Barcode class uses a MultiIndex df, so here df_custom is converted to this format
        df_pivot = df_custom.pivot_table(
            index="Frame", 
            columns=["ligand", "protein", "interaction"], 
            values="value", 
            aggfunc=any, # adds True if any interaction is present
            fill_value=False
        )

        # Sorts the dataframe based on the previously generated category
        df_pivot = df_pivot.sort_index(axis=1)

    else:
        print("No interactions found for the defined functional groups")

    return(df_pivot)

# Personalized function for barcode plotting
def plotter(df, df_perc, outpath, size=[15, 9], x_label="Time (ns)"):

    # Style definition
    plt.style.use('~/file_preziosi/matplotlib_style_sheets/papers.mplstyle')
    Barcode.COLORS["PiStacking"] = "#D200FF"
    Barcode.COLORS["Hydrophobic"] = "#FFB83D"
    Barcode.COLORS["Anionic"] = "#1100fc"

    plt.clf()
    barcode_plotter = Barcode(df)
    ax = barcode_plotter.display(
        figsize=size,
        #dpi=600
    )

    # Barcode Formatting

    ## X Ticks Formatting - Currently its defined for 500ns trj
    ax.tick_params(axis='y', pad=7, )
    ax.xaxis.set_major_locator(LinearLocator(numticks=11)) 
    ax.set_xticks(ax.get_xticks()) # This fixes the tick position and solves the Userwarnig
    ax.set_xticklabels([0,50,100,150,200,250,300,350,400,450,500], size=20)       
    ax.set_xlabel(x_label, size=24, labelpad=20)

    ## Y Labels
    # This formats the Y label
    labels_y_left = []
    for l in ax.get_yticklabels():
        temp = []
        temp = (str(l.get_text()).split("-")) 
        temp = [temp[0], temp[1][:temp[1].find(".")]] # The chain definition in the residue (es ".10") gets removed
        labels_y_left.append(f"{temp[0]} - {temp[1]}") # The new label gets formatted in a more readable way, and the percentage is added

    labels_y_right = []
    for (columnName, value) in df_perc.iloc[0].items():
        labels_y_right.append("%.2f" % value + " %")


    ax.set_yticks(ax.get_yticks()) # This fixes the tick position and solves the Userwarnig
    ax.set_yticklabels(labels_y_left)

    ax_right = ax.secondary_yaxis('right')
    ax_right.set_yticks(list(range(len(labels_y_right))))
    ax_right.set_yticklabels(labels_y_right)
    ax_right.tick_params(axis='y', pad=7)

    legend = ax.get_legend()
    handles = legend.legend_handles
    labels = [t.get_text() for t in legend.get_texts()]
    legend.remove()
    ax.legend(handles, labels, 
                   loc='upper left', 
                   bbox_to_anchor=(1.15, 1), # x > 1 la spinge fuori dal grafico a destra
                   frameon=False)

    fig = ax.get_figure()
    plt.tight_layout()
    plt.savefig(outpath)
    #plt.show()


# File and dir input
parser = argparse.ArgumentParser(description="Plotting ProLIF Barcode with interactions grouped by functional group")
parser.add_argument("--data", required=True, help="Absolute path to the folder containing interaction data calcualted with ProLIF")
parser.add_argument("--output", required=True, help="Absolute path to the output folder")
parser.add_argument('--funct_groups_PIP', type=json.loads, required=True, help="Definition of the PIP functional groups. It is a dictionary passed as a JSON string")
parser.add_argument('--funct_groups_ATP', type=json.loads, required=True, help="Definition of the ATP functional groups. It is a dictionary passed as a JSON string")
parser.add_argument('--sim_name', required=True, help="Name of the simulation used for the output file folders and names")
args = parser.parse_args()

data_path = args.data
output_path = args.output
funct_groups_PIP = args.funct_groups_PIP
funct_groups_ATP = args.funct_groups_ATP
sim_name = args.sim_name

date = date.today().strftime("%Y%m%d")
os.makedirs(output_path, exist_ok=True) #Creates the output directory


# Data Loading and Barcode Plotting

for ligand in ["LIG-A", "LIG-C", "ATP-A", "ATP-C"]:
    df_regrouped = pd.DataFrame()
    df_perc = pd.DataFrame()
    file_ending = ligand # Used to search the correct input file, and to generate the name of the output file
    input_file = [f for f in os.listdir(data_path) if f.endswith(f"{file_ending}.pkl")] # Finds the interaction file name

    fp = plf.Fingerprint.from_pickle(f"{data_path}{input_file[0]}") # Loads the interaction file name
    if ligand.startswith("LIG"):
        df_regrouped = group_df_by_functional_group(funct_groups_PIP, fp)
    elif ligand.startswith("ATP"):
        df_regrouped = group_df_by_functional_group(funct_groups_ATP, fp)
        
    df_regrouped.to_csv(f"{output_path}/{date}_interaction_fingerprint_grouped_{sim_name}_{file_ending}.txt", sep='\t', encoding='utf-8') # Saving the interaction dataframe grouped by functional group
    
    df_perc = (df_regrouped.mean().to_frame(name="%").T * 100).round(2)
    height = len(df_regrouped.columns) * 0.4  # The hight of the plot (y axis) is based on the number of interactions to plot
    plotter(df_regrouped, df_perc, f"{output_path}/{date}_interaction_plot_grouped_{sim_name}_{file_ending}.svg", [18, height]) # Plots the interactions


