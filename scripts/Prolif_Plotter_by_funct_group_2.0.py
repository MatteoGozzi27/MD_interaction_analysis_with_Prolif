# 2026/12/16 - Version 2.0, based on Prolif_Plotter_by_funct_group.py
# This script groups the ligand-protein interactions by the defined functional groups of the ligand, and then generates the respective plots.
# The newly grouped dataframes are also saved.
#
# Any number of ligands can be analysed in one run: all the functional groups are passed with the single flag --funct_groups,
# as a JSON dictionary with one entry per ligand:
#   {"LIG": {"P_1": [32, 33], "OH_2": [29, 85]}, "ATP": {"Adenine": [5, 6, 7]}}
#
# The ligand name is searched in the names of the .pkl files, as a "_"-separated element:
#   - "LIG" matches *_LIG_*.pkl, and also all its copies (*_LIG-A_*.pkl, *_LIG-C_*.pkl, ...), which then share the same functional groups
#   - "LIG-A" matches only *_LIG-A_*.pkl. If both "LIG" and "LIG-A" are defined, "LIG-A" is used for that copy

# UV_env:
# source ~/.venv/uv/prolif/bin/activate

import argparse
import json
import os
import re
from datetime import date

import matplotlib.pyplot as plt
import pandas as pd
import prolif as plf
from matplotlib.ticker import LinearLocator
from prolif.plotting.barcode import Barcode

STYLE_SHEET = os.path.expanduser('~/settings/matplotlib_style_sheets/papers.mplstyle')

# Functions

# Parses and checks the --funct_groups dictionary
def parse_funct_groups(text):
    try:
        funct_groups = json.loads(text)
    except json.JSONDecodeError as e:
        raise argparse.ArgumentTypeError(f"not a valid JSON: {e}")

    if not isinstance(funct_groups, dict) or not funct_groups:
        raise argparse.ArgumentTypeError('expected a dictionary like {"LIG": {"P_1": [32, 33]}}')
    for lig_name, groups in funct_groups.items():
        if not isinstance(groups, dict):
            raise argparse.ArgumentTypeError(f'"{lig_name}" must contain a dictionary of functional groups, like {{"P_1": [32, 33]}}')
        for group_name, atoms in groups.items():
            if not isinstance(atoms, list) or not all(type(a) is int for a in atoms):
                raise argparse.ArgumentTypeError(f'"{lig_name}" - "{group_name}" must be a list of atom indices')
    return funct_groups


# The cutoff is an integer percentage, as in Interaction_Analysis_2.1.py: 0.10 is not accepted instead of 10
def parse_perc_cutoff(text):
    try:
        value = int(text)
    except ValueError:
        value = -1
    if not 0 <= value <= 100:
        raise argparse.ArgumentTypeError("must be an integer percentage between 0 and 100 (es. 10 for 10%)")
    return value


# Associates each ligand copy found in data_dir (es. LIG-A) with its .pkl file and its functional groups
def find_ligand_files(data_dir, funct_groups, sim_name):
    ligand_files = {}
    used_names = set()

    for file_name in sorted(f for f in os.listdir(data_dir) if f.endswith(".pkl")):
        # sim_name is removed, so that a ligand named in it (es. Clc7_ATP_run1) is not matched in every file
        elements = file_name.removesuffix(".pkl").replace(sim_name, "")

        matches = {} # {name in funct_groups: name of the ligand copy in the file}
        for lig_name in funct_groups:
            match = re.search(rf"(?:^|_)({re.escape(lig_name)}(?:-[^_]+)?)(?=_|$)", elements)
            if match:
                matches[lig_name] = match.group(1)

        if not matches:
            print(f"Skipping {file_name}: no functional groups defined for this ligand")
            continue

        # An exact match (LIG-A) has the priority over a generic one (LIG)
        exact = [lig_name for lig_name, copy_name in matches.items() if lig_name == copy_name]
        candidates = exact or list(matches)
        if len(candidates) > 1:
            raise SystemExit(f"Error: {file_name} matches more than one ligand: {', '.join(candidates)}")

        used_names.update(matches)
        copy_name = matches[candidates[0]]
        if copy_name in ligand_files:
            raise SystemExit(f"Error: more than one .pkl file found for {copy_name} in {data_dir}: {ligand_files[copy_name][0]}, {file_name}")
        ligand_files[copy_name] = (file_name, funct_groups[candidates[0]])

    missing = [lig_name for lig_name in funct_groups if lig_name not in used_names]
    if missing:
        raise SystemExit(f"Error: no .pkl file found in {data_dir} for: {', '.join(missing)}")

    return ligand_files


# This function takes the fp database and creates a df in which the interactions are indicated for the specific ligand functional group that participates
# It returns None if there are no interactions
def group_df_by_functional_group(funct_groups, fp):

    custom_interactions = []
    for frame, residue_pairs in fp.ifp.items():
        for (lig_res, prot_res), interactions in residue_pairs.items():
            for interaction_name, metadata_tuple in interactions.items():
                for metadata in metadata_tuple:
                    # Extract the ligand atoms involved in the interaction
                    lig_atoms = metadata["indices"]["ligand"]

                    # The interaction is assigned to every group containing at least one of the atoms, or to "Other" if there are none
                    groups = [name for name, atoms in funct_groups.items() if any(a in atoms for a in lig_atoms)]
                    for group_name in groups or ["Other"]:
                        custom_interactions.append({
                            "Frame": frame,
                            "ligand": group_name, # instead of the general ligand name, the group name is inserted
                            "protein": prot_res,
                            "interaction": interaction_name,
                            "value": True
                        })

    if not custom_interactions:
        return None

    df_custom = pd.DataFrame(custom_interactions)

    # With count=True each functional group can establish the same interaction type with the same residue multiple times
    # The barcode plotter would not work if the same interaction is present more than once
    df_custom = df_custom.drop_duplicates(subset=["Frame", "ligand", "protein", "interaction"])

    # Generates a category for sorting the groups in the order in which they were defined
    label_order = [name for name in funct_groups if name != "Other"] + ["Other"]
    df_custom["ligand"] = pd.Categorical(df_custom["ligand"], categories=label_order, ordered=True)

    # The Barcode class uses a MultiIndex df, so here df_custom is converted to this format
    df_pivot = df_custom.pivot_table(
        index="Frame",
        columns=["ligand", "protein", "interaction"],
        values="value",
        aggfunc=any, # adds True if any interaction is present
        fill_value=False,
        observed=True
    )

    # Frames without any interaction are added back, otherwise the persistency would be overestimated
    df_pivot = df_pivot.reindex(list(fp.ifp), fill_value=False).rename_axis(index="Frame")

    # Sorts the dataframe based on the previously generated category
    return df_pivot.sort_index(axis=1)


# Personalized function for barcode plotting
def plotter(df, df_perc, len_trj_ns, outpath, size=(15, 9), x_label="Time (ns)"):

    # Style definition
    if os.path.exists(STYLE_SHEET):
        plt.style.use(STYLE_SHEET)
    else:
        print(f"Warning: style sheet {STYLE_SHEET} not found, using the current matplotlib style")
    Barcode.COLORS["PiStacking"] = "#D200FF"
    Barcode.COLORS["Hydrophobic"] = "#FFB83D"
    Barcode.COLORS["Anionic"] = "#1100fc"

    # A copy is passed, because Barcode modifies the columns of the df
    ax = Barcode(df.copy()).display(figsize=size)

    # Barcode Formatting

    ## X Ticks Formatting - Currently plots 11 ticks (same strategy of Interaction_Analysis_2.0.py)
    n_ticks = 11
    ax.xaxis.set_major_locator(LinearLocator(numticks=n_ticks))
    ax.set_xticks(ax.get_xticks()) # This fixes the tick position and solves the Userwarning
    x_ticks_labels = [round(t * len_trj_ns/(n_ticks-1)) for t in range(0, n_ticks)]
    ax.set_xticklabels(x_ticks_labels, size=20)
    ax.set_xlabel(x_label, size=24, labelpad=20)

    ## Y Labels
    # The labels are built from the df and not from the Barcode ones, which do not include the group name if only one group is present
    # One label is added at the first interaction of each group - residue pair. The chain definition in the residue (es ".10") gets removed
    positions, labels_y_left = [], []
    previous = None
    for i, (group, residue, _) in enumerate(df.columns):
        if (group, residue) != previous:
            positions.append(i)
            labels_y_left.append(f"{group} - {str(residue).split('.')[0]}")
            previous = (group, residue)
    ax.set_yticks(positions)
    ax.set_yticklabels(labels_y_left)
    ax.tick_params(axis='y', pad=7)

    # Here the interaction persistency is added to the plot
    labels_y_right = [f"{value:.2f} %" for value in df_perc.iloc[0]]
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
              bbox_to_anchor=(1.15, 1), # x > 1 pushes the legend out of the plot
              frameon=False)

    fig = ax.get_figure()
    fig.tight_layout()
    fig.savefig(outpath)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Plotting ProLIF Barcode with interactions grouped by functional group, for one or more ligands")
    parser.add_argument('--sim_name', required=True,
                        help="Name of the simulation used for the output file names")
    parser.add_argument('--funct_groups', type=parse_funct_groups, required=True,
                        help='Functional groups of all the ligands, as a JSON string: {"LIG": {"P_1": [32, 33]}, "ATP": {"Adenine": [5, 6]}}. '
                             'The ligand names have to be present in the .pkl file names. "LIG" is also used for LIG-A, LIG-C, ...')
    parser.add_argument('--data_dir', required=True,
                        help="Path to the folder containing the interaction data (.pkl) calculated with ProLIF")
    parser.add_argument('--output_dir', required=True,
                        help="Path to the output folder")
    parser.add_argument('--int_perc_cutoff', type=parse_perc_cutoff, default=0,
                        help="Minimum persistency for an interaction to be plotted, in percentage (es. 10 for 10%%). Default: all are plotted")
    parser.add_argument('--ns_per_frame', type=float, default=0.1,
                        help="Time between two analysed frames in ns, used for the x axis. Default: 0.1 (timestep 2 fs and frames written every 50000 steps)")
    args = parser.parse_args()

    today = date.today().strftime("%Y%m%d")
    ligand_files = find_ligand_files(args.data_dir, args.funct_groups, args.sim_name)
    os.makedirs(args.output_dir, exist_ok=True) # Creates the output directory

    # Data Loading and Barcode Plotting
    for ligand, (file_name, funct_groups) in ligand_files.items():
        print(f"{ligand}: {file_name}")
        fp = plf.Fingerprint.from_pickle(os.path.join(args.data_dir, file_name))

        # The atom indices are relative to each residue, so different ligand residues in the same file would be merged together
        lig_residues = sorted({str(lig_res) for pairs in fp.ifp.values() for lig_res, _ in pairs})
        if len(lig_residues) > 1:
            print(f"Warning: {file_name} contains more than one ligand residue ({', '.join(lig_residues)}): their interactions are merged in the same groups")

        df_regrouped = group_df_by_functional_group(funct_groups, fp)
        if df_regrouped is None:
            print(f"No interactions found for {ligand}")
            continue

        # Saving the interaction dataframe grouped by functional group (not filtered)
        df_regrouped.to_csv(os.path.join(args.output_dir, f"{today}_interaction_fingerprint_grouped_{args.sim_name}_{ligand}.txt"), sep='\t', encoding='utf-8')

        # Here the dataframe is filtered removing interactions with persistency < int_perc_cutoff
        df_filtered = df_regrouped.loc[:, df_regrouped.mean() * 100 >= args.int_perc_cutoff]
        if df_filtered.empty:
            print(f"No interactions above the {args.int_perc_cutoff}% cutoff for {ligand}")
            continue

        df_perc = (df_filtered.mean().to_frame(name="%").T * 100).round(2)
        height = max(len(df_filtered.columns) * 0.4, 4)  # The height of the plot (y axis) is based on the number of interactions to plot
        len_trj_ns = len(fp.ifp) * args.ns_per_frame
        plotter(df_filtered, df_perc, len_trj_ns,
                os.path.join(args.output_dir, f"{today}_interaction_plot_grouped_{args.sim_name}_{ligand}_threshold-{args.int_perc_cutoff}.svg"),
                (18, height))


if __name__ == "__main__":
    main()
