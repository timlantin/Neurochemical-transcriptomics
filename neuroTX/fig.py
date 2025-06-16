import scanpy as sc
import os

hostname = os.uname().nodename

# INSERT YOUR FILEPATH HERE AS ELIF

if hostname == "BetaDroid":
    data_file = "/mnt/a/local_seq_data/20241006_AV100007_CSQW002_CSQW003_combined/processed_neurochemical_transcriptomics/out/preproc_adata.h5ad"
elif "notinventedhere" in hostname:
    data_file = "/Users/timothylantin/Desktop/scripts/lc_stim_full/preproc_adata_200.h5ad"
else:
    data_file = "FILEPATH"  


def load_adata():
    return sc.read_h5ad(data_file)

# LAST UPDATED 6/16/25 Tim Lantin

# FIGURE 2: CLUSTERING AND COMPOSITION OF RECOVERED NUCLEI
    # FIGURE 2A: CLASS CLUSTERING OF NUCLEI
    # FIGURE 2B: COMPOSITION OF RECOVERED NUCLEI ACROSS CLASSES
        # FIGURE 2B-ALTERNATE 1: COMPOSITION OF RECOVERED NUCLEI ACROSS CLASSES (PERCENTAGE OF TOTAL)
    # FIGURE 2C: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS
        # FIGURE 2C-ALTERNATE 1: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS (ALL LABELS)
        # FIGURE 2C-ALTERNATE 2: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS (PERCENTAGE OF TOTAL)
        # FIGURE 2C-ALTERNATE 3: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS (ALL LABELS, PERCENTAGE OF TOTAL)
    # FIGURE 2D: COMPOSITION OF RECOVERED NUCLEI ACROSS NEUROTRANSMITTERS
        # FIGURE 2D-ALTERNATE 1: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS (PERCENTAGE OF TOTAL)

# FIGURE 3: UMIS AND UNIQUE GENE DISTRIBUTIONS
    # FIGURE 3A/3D: UMIS AND FEATURES ACROSS CLASSES
    # FIGURE 3B: UMIS AND FEATURES ACROSS TREATMENTS
    # FIGURE 3C: UMIS AND FEATURES ACROSS BRAIN REGIONS

# FIGURE 4: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION ACROSS CLASSES

# FIGURE 5/6: DIFFERENTIAL GENE EXPRESSION SUMMARY (5-HYPERACTIVATION, 6-HYPOACTIVATION)
    # FIGURE 5A/6A: DEG SUMMARY BY TREATMENT ACROSS CLASSES
        # Figure 5A-1/6A-1: Number of differentially expressed genes across classes
        # Figure 5A-2/6A-2: Breakdown of nuclei by major brain region across classes
        # Figure 5A-3/6A-3: Breakdown of nuclei by treatment across classes
    # FIGURE 5B/6B: DEG SUMMARY BY TREATMENT ACROSS NEUROTRANSMITTERS
        # Figure 5B-1/6B-1: Number of differentially expressed genes across neurotransmitters
        # Figure 5B-2/6B-2: Breakdown of nuclei by major brain region across neurotransmitters
        # Figure 5B-3/6B-3: Breakdown of nuclei by treatment across neurotransmitters
    # FIGURE 5C/6C: PSEUDO BULK DEG BY TREATMENT ACROSS CLASSES

# FIGURE 7: GENE SET ENRICHMENT ANALYSIS, TONIC LC HYPERACTIVITY VS. CONTROLS
    # FIGURE 7A: SUMMARY OF GENE ONTOLOGY BY TREATMENT ACROSS CLASSES
    # FIGURE 7B: CLASS-SPECIFIC GENE ONTOLOGY

# SUPPLEMENTARY FIGURE 1: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION BY TREATMENT ACROSS CLASSES AND BRAIN REGIONS

# ----------------------------------------------------------------------------------------------------------------- #

### ----- FIGURE 2: CLUSTERING AND COMPOSITION OF RECOVERED NUCLEI ----- ###

# FIGURE 2A: CLASS CLUSTERING OF RECOVERED NUCLEI

# []

# FIGURE 2B: COMPOSITION OF RECOVERED NUCLEI ACROSS CLASSES

import matplotlib.pyplot as plt
import pandas as pd

def class_composition(
    adata,
    class_col,
    sample_col,
    color_col='class_color',
    exclude_class="Unmapped"
):
    """
    Plot absolute counts of recovered nuclei by class, with per-sample variability and optional class exclusion.
    X-axis is log-scaled to visualize differences across magnitudes.
    """
    obs_df = adata.obs.copy()

    # Normalize exclude_class to a list
    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]

    # Calculate absolute counts of each class per sample
    sample_class_counts = obs_df.groupby([sample_col, class_col]).size().unstack(fill_value=0)

    # Compute mean and standard deviation
    avg_class_counts = sample_class_counts.mean().sort_values(ascending=False)
    std_class_counts = sample_class_counts[avg_class_counts.index].std()

    # Get class list in sorted order
    class_list = avg_class_counts.index.tolist()

    # Assign class colors
    class_colors = (
        obs_df.groupby(class_col)[color_col]
        .first()
        .reindex(class_list)
        .astype(str)
        .fillna("gray")
    )
    for cls in exclude_class:
        if cls in class_colors.index:
            class_colors.loc[cls] = "gray"

    # Filter out excluded classes
    filtered_classes = [cls for cls in class_list if cls not in exclude_class]

    # Plot
    fig, ax = plt.subplots(figsize=(9, 0.5 * len(filtered_classes) + 3))
    bars = ax.barh(
        filtered_classes,
        avg_class_counts[filtered_classes],
        xerr=std_class_counts[filtered_classes],
        color=class_colors[filtered_classes],
        capsize=5,
        error_kw={'linewidth': 1}  # thinner error bars
    )

    # Add per-sample scatter
    for class_name in filtered_classes:
        x_values = sample_class_counts[class_name]
        ax.scatter(x_values, [class_name] * len(x_values), color='black', s=20, alpha=0.7, zorder=3)  # larger dots

    ax.set_xscale("log")
    ax.set_xlabel('log(Cell Count)')
    #ax.set_ylabel('Class')
    #ax.set_title('Nuclei Count by Class')
    ax.invert_yaxis()

    # Remove top and right borders
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    #ax.spines['left'].set_visible(False)

    plt.tight_layout()
    plt.xlim([1, 10000])
    plt.savefig("manuscript_2b.svg", format='svg', bbox_inches="tight")
    plt.show()


# FIGURE 2B-ALTERNATE 1: COMPOSITION OF RECOVERED NUCLEI ACROSS CLASSES (PERCENTAGE OF TOTAL)

import matplotlib.pyplot as plt

def class_composition_percentage(
    adata,
    class_col,
    sample_col,
    color_col,
    exclude_class
):
    """
    Plot composition of recovered nuclei by class, with per-sample variability and optional class exclusion.

    Parameters:
    - adata: AnnData object with .obs containing class, sample, and color information.
    - class_col (str): Column in .obs with class labels to plot (e.g., 'class_nameHC0.99').
    - sample_col (str): Column in .obs with sample identifiers.
    - color_col (str): Column in .obs with color values corresponding to classes (typically 'class_color').
    - exclude_class (str): Class to exclude from the plot (default is 'Unmapped').
    """
    obs_df = adata.obs.copy()

    # Calculate percentage of each class per sample
    sample_class_counts = obs_df.groupby([sample_col, class_col]).size().unstack(fill_value=0)
    sample_class_percentage = sample_class_counts.div(sample_class_counts.sum(axis=1), axis=0) * 100

    # Compute mean and standard deviation
    avg_class_percentage = sample_class_percentage.mean().sort_values(ascending=False)
    std_class_percentage = sample_class_percentage[avg_class_percentage.index].std()

    # Get unique classes
    class_list = avg_class_percentage.index.tolist()

    # Assign class colors
    # Only get one color per class (first occurrence), default to gray if missing or unmapped
    class_colors = (
        obs_df.groupby(class_col)[color_col]
        .first()
        .reindex(class_list)
        .astype(str)
        .fillna("gray")
    )
    if exclude_class in class_colors.index:
        class_colors.loc[exclude_class] = "gray"

    # Filter out the excluded class
    filtered_classes = [cls for cls in class_list if cls != exclude_class]

    # Plot
    fig, ax = plt.subplots(figsize=(10, 0.5 * len(filtered_classes) + 3))
    bars = ax.barh(
        filtered_classes,
        avg_class_percentage[filtered_classes],
        xerr=std_class_percentage[filtered_classes],
        color=class_colors[filtered_classes],
        capsize=5
    )

    # Add per-sample scatter
    for class_name in filtered_classes:
        x_values = sample_class_percentage[class_name]
        ax.scatter(x_values, [class_name] * len(x_values), color='black', s=10, alpha=0.7, zorder=3)

    ax.set_yticks(range(len(filtered_classes)))
    ax.set_yticklabels(filtered_classes)
    ax.set_xlabel('Percentage (%)')
    ax.set_ylabel('Class')
    ax.set_title('Percent Abundance by Class')
    ax.invert_yaxis()

    # Add legend
    #handles = [plt.Rectangle((0, 0), 1, 1, color=class_colors[class_name]) for class_name in filtered_classes]
    #ax.legend(handles, filtered_classes, title='Class', loc='best')

    plt.tight_layout()
    plt.savefig("manuscript_2b-percentage.svg")
    plt.show()

# FIGURE 2C: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS

import matplotlib.pyplot as plt
import pandas as pd

def region_composition(
    adata,
    registration_category='unique',
    roi_col='roi_registration_category',
    region_col='region_of_interest_acronym',
    color_col='region_of_interest_color',
    sample_col='Sample_ID',
    class_col='class_name',
    exclude_class=None,
    exclude_region=None
):
    """
    Plots the composition of recovered nuclei by major brain region 
    using absolute counts (not percentages) with a log-scale x-axis.
    For 'multi', combines counts from both 'multi' and 'unique' registrations per region.

    Parameters:
    - exclude_class (str or list): Class name(s) to exclude (from class_col)
    - exclude_region (str or list): Region name(s) to exclude (from region_col)
    """
    # Normalize inputs
    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]
    if exclude_class is None:
        exclude_class = []

    if isinstance(exclude_region, str):
        exclude_region = [exclude_region]
    if exclude_region is None:
        exclude_region = []

    # Filter out excluded classes
    adata = adata[~adata.obs[class_col].isin(exclude_class)].copy()

    if registration_category == 'multi':
        # === Unique-mapped ===
        adata_unique = adata[adata.obs[roi_col] == 'unique'].copy()
        unique_counts = (
            adata_unique.obs.groupby([sample_col, region_col])
            .size()
            .unstack(fill_value=0)
        )

        # === Multi-mapped (expanded) ===
        adata_multi = adata[adata.obs[roi_col] == 'multi'].copy()
        expanded_rows = []
        for _, row in adata_multi.obs.iterrows():
            regions = row[region_col].split('_')
            for region in regions:
                if region not in exclude_region:
                    new_row = row.copy()
                    new_row[region_col] = region
                    expanded_rows.append(new_row)
        multi_df = pd.DataFrame(expanded_rows)

        multi_counts = (
            multi_df.groupby([sample_col, region_col])
            .size()
            .unstack(fill_value=0)
        )

        # === Combine counts ===
        combined_counts = unique_counts.add(multi_counts, fill_value=0)

        # === Compute stats ===
        avg_class_counts = combined_counts.mean()
        std_class_counts = combined_counts.std()

        # === Region colors ===
        region_color_map = adata_unique.obs[[region_col, color_col]].dropna().drop_duplicates()
        region_color_dict = dict(zip(region_color_map[region_col], region_color_map[color_col]))
        class_colors = pd.Series(region_color_dict).reindex(avg_class_counts.index)

        # === Filter valid classes ===
        valid_classes = class_colors.dropna().index
        avg_class_counts = avg_class_counts.loc[valid_classes]
        std_class_counts = std_class_counts.loc[valid_classes]
        class_colors = class_colors.loc[valid_classes]

        # === Exclude specific regions ===
        avg_class_counts = avg_class_counts.drop(exclude_region, errors='ignore')
        std_class_counts = std_class_counts.drop(exclude_region, errors='ignore')
        class_colors = class_colors.drop(exclude_region, errors='ignore')

        # === Sort ===
        sorted_indices = avg_class_counts.sort_values(ascending=False).index
        avg_class_counts = avg_class_counts.loc[sorted_indices]
        std_class_counts = std_class_counts.loc[sorted_indices]
        class_colors = class_colors.loc[sorted_indices]

        # === Plot ===
        fig, ax = plt.subplots(figsize=(9, 0.5 * len(avg_class_counts) + 3))
        ax.barh(
            avg_class_counts.index,
            avg_class_counts.values,
            xerr=std_class_counts,
            color=class_colors,
            capsize=5,
            error_kw={'linewidth': 1}  # thinner error bars
        )

        for class_name in avg_class_counts.index:
            if class_name in combined_counts.columns:
                x_values = combined_counts[class_name]
                ax.scatter(x_values, [class_name] * len(x_values), color='black', s=20, alpha=0.7, zorder=3)  # larger dots

        ax.set_xscale("log")
        ax.set_xlabel('log(Cell Count)')
        #ax.set_ylabel('Region of Interest')
        #ax.set_title('Composition of Recovered Nuclei by Brain Region (Absolute, Multi+Unique)')
        ax.invert_yaxis()

        # Remove top and right borders
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        plt.tight_layout()
        plt.tick_params(axis='y', labelleft=True)
        plt.savefig("manuscript_2c.svg")
        plt.show()

        return pd.DataFrame({'ROI': avg_class_counts.index, 'Nuclei_Count': avg_class_counts.values})

    # === Unique-only path ===
    else:
        adata_sub = adata[adata.obs[roi_col] == 'unique'].copy()
        obs_df = adata_sub.obs[~adata_sub.obs[region_col].isin(exclude_region)].copy()

        sample_class_counts = obs_df.groupby([sample_col, region_col]).size().unstack(fill_value=0)
        avg_class_counts = sample_class_counts.mean()
        std_class_counts = sample_class_counts.std()

        class_colors = obs_df.groupby(region_col)[color_col].first().reindex(avg_class_counts.index)
        valid_classes = class_colors.dropna().index
        avg_class_counts = avg_class_counts.loc[valid_classes]
        std_class_counts = std_class_counts.loc[valid_classes]
        class_colors = class_colors.loc[valid_classes]

        sorted_indices = avg_class_counts.sort_values(ascending=False).index
        avg_class_counts = avg_class_counts.loc[sorted_indices]
        std_class_counts = std_class_counts.loc[sorted_indices]
        class_colors = class_colors.loc[sorted_indices]

        # Add average multi/none bars
        sample_ids = adata.obs[sample_col].unique()
        multi_counts = adata[adata.obs[roi_col] == 'multi'].obs[sample_col].value_counts().reindex(sample_ids, fill_value=0)

        avg_class_counts['ROI Nonspecific'] = multi_counts.mean()
        std_class_counts['ROI Nonspecific'] = multi_counts.std()
        class_colors['ROI Nonspecific'] = '#D3D3D3'

        nuclei_df = pd.DataFrame({'ROI': avg_class_counts.index, 'Nuclei_Count': avg_class_counts.values})

        fig, ax = plt.subplots(figsize=(9, 0.5 * len(avg_class_counts) + 3))
        ax.barh(
            avg_class_counts.index,
            avg_class_counts.values,
            xerr=std_class_counts,
            color=class_colors,
            capsize=5,
            error_kw={'linewidth': 1}  # thinner error bars
        )

        for class_name in avg_class_counts.index:
            if class_name in sample_class_counts.columns:
                x_values = sample_class_counts[class_name]
                ax.scatter(x_values, [class_name] * len(x_values), color='black', s=20, alpha=0.7, zorder=3)  # larger dots
            elif class_name == 'ROI Nonspecific':
                x_values = multi_counts
                ax.scatter(x_values, [class_name] * len(x_values), color='black', s=20, alpha=0.7, zorder=3)

        ax.set_xscale("log")
        ax.set_xlabel('log(Cell Count)')
        #ax.set_ylabel('Region of Interest')
        #ax.set_title('Composition of Recovered Nuclei by Brain Region (Absolute, Unique)')
        ax.invert_yaxis()

        # Remove top and right borders
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        plt.tight_layout()
        plt.xlim([1,10000])
        plt.tick_params(axis='y', labelleft=True)
        plt.savefig("manuscript_2c.svg")
        plt.show()

        return nuclei_df


# FIGURE 2C-ALTERNATE 1: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS (ALL LABELS)

import matplotlib.pyplot as plt
import pandas as pd

def region_composition_all_labels(
    adata,
    roi_col='roi_registration_category',
    region_col='region_of_interest_acronym',
    color_col='region_of_interest_color',
    sample_col='Sample_ID',
    class_col='class_name',
    exclude_class=None,
    exclude_region=None
):
    """
    Plots the composition of recovered nuclei by brain region using absolute counts
    (including 'unique', 'multi', and 'none' registration categories) with x-axis in log scale.

    Parameters:
        adata (AnnData): The annotated data object.
        roi_col (str): Column in .obs indicating registration category.
        region_col (str): Column in .obs with region of interest acronyms.
        color_col (str): Column in .obs with color values for each region.
        sample_col (str): Column in .obs with sample IDs.
        class_col (str): Column in .obs containing class labels.
        exclude_class (str or list): Class name(s) to exclude from analysis.
        exclude_region (str or list): Region(s) to exclude from final plot.

    Returns:
        pd.DataFrame: Nuclei count per region of interest, including 'Multi' and 'None'.
    """
    # Normalize exclude_class and exclude_region to lists
    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]
    if exclude_class is None:
        exclude_class = []

    if isinstance(exclude_region, str):
        exclude_region = [exclude_region]
    if exclude_region is None:
        exclude_region = []

    # Exclude specified classes
    adata = adata[~adata.obs[class_col].isin(exclude_class)].copy()

    # Subset the data
    data_u = adata[adata.obs[roi_col] == 'unique'].copy()
    data_m = adata[adata.obs[roi_col] == 'multi'].copy()
    data_n = adata[adata.obs[roi_col] == 'none'].copy()

    obs_df_u = data_u.obs.copy()
    obs_df_m = data_m.obs.copy()
    obs_df_n = data_n.obs.copy()

    # Expand multi ROI rows
    expanded_rows = []
    for _, row in obs_df_m.iterrows():
        regions = row[region_col].split('_')
        for region in regions:
            new_row = row.copy()
            new_row[region_col] = region
            expanded_rows.append(new_row)
    expanded_obs_df_m = pd.DataFrame(expanded_rows)

    # Get region-color map from unique cells
    region_color_map = data_u.obs[[region_col, color_col]].dropna().drop_duplicates()
    region_color_dict = dict(zip(region_color_map[region_col], region_color_map[color_col]))
    expanded_obs_df_m[color_col] = expanded_obs_df_m[region_col].map(region_color_dict)

    # Compute absolute counts from unique + expanded multi
    combined_obs = pd.concat([obs_df_u, expanded_obs_df_m], axis=0)

    # Exclude specified regions before counting
    combined_obs = combined_obs[~combined_obs[region_col].isin(exclude_region)]

    region_counts = combined_obs[region_col].value_counts()

    # Sort and filter colors
    region_colors = combined_obs.groupby(region_col)[color_col].first().reindex(region_counts.index)
    region_colors = region_colors.astype(str).fillna("gray")

    # Add Multi and None
    region_counts["Multi"] = len(data_m)
    region_counts["None"] = len(data_n)
    region_colors["Multi"] = "lightgray"
    region_colors["None"] = "gray"

    # Plot
    fig, ax = plt.subplots(figsize=(10, 0.5 * len(region_counts) + 3))
    ax.barh(
        region_counts.index,
        region_counts.values,
        color=region_colors.loc[region_counts.index],
    )

    ax.set_xscale("log")
    ax.set_xlabel('Number of Region of Interest Tags')
    ax.set_ylabel('Region of Interest')
    ax.set_title('Number of Region of Interest Tags')
    ax.invert_yaxis()
    plt.tight_layout()
    plt.savefig("manuscript_2c-all_labels.svg")
    plt.show()

    return pd.DataFrame({
        "ROI": region_counts.index,
        "Nuclei_Count": region_counts.values
    })

# FIGURE 2C-ALTERNATE 2: COMPOSITION OF RECOVERED NUCLEI ACROSS BRAIN REGIONS (PERCENTAGE OF TOTAL)

def region_composition_percentage(
    adata,
    registration_category='unique',
    roi_col='roi_registration_category',
    region_col='region_of_interest_acronym',
    color_col='region_of_interest_color',
    sample_col='Sample_ID'
):
    """
    Plots the composition of recovered nuclei by major brain region 
    for either 'unique' or 'multi' registration categories.

    Parameters:
        adata (AnnData): The annotated data object.
        registration_category (str): Either 'unique' or 'multi'.
        roi_col (str): Column in .obs indicating registration category.
        region_col (str): Column in .obs with region of interest acronyms.
        color_col (str): Column in .obs with color values for each region.
        sample_col (str): Column in .obs with sample IDs.

    Returns:
        pd.DataFrame: Nuclei count per region of interest.
    """
    # Subset AnnData to selected registration category
    adata_sub = adata[adata.obs[roi_col] == registration_category].copy()
    obs_df = adata_sub.obs.copy()

    if registration_category == 'multi':
        # Expand underscore-separated ROI acronyms into separate rows
        expanded_rows = []
        for _, row in obs_df.iterrows():
            regions = row[region_col].split('_')
            for region in regions:
                new_row = row.copy()
                new_row[region_col] = region
                expanded_rows.append(new_row)
        obs_df = pd.DataFrame(expanded_rows)

        # Get region-color mapping from unique-mapped cells
        adata_unique = adata[adata.obs[roi_col] == 'unique'].copy()
        region_color_map = adata_unique.obs[[region_col, color_col]].dropna().drop_duplicates()
        region_color_dict = dict(zip(region_color_map[region_col], region_color_map[color_col]))

        # Apply mapping to expanded multi-mapped obs_df
        obs_df[color_col] = obs_df[region_col].map(region_color_dict)
    else:
        # For unique mapping, colors are already in the obs
        pass

    # Compute sample x region percentages
    sample_class_counts = obs_df.groupby([sample_col, region_col]).size().unstack(fill_value=0)
    sample_class_percentage = sample_class_counts.div(sample_class_counts.sum(axis=1), axis=0) * 100

    # Compute average and std across samples
    avg_class_percentage = sample_class_percentage.mean()
    std_class_percentage = sample_class_percentage.std()

    # Get valid colors
    class_colors = obs_df.groupby(region_col)[color_col].first().reindex(avg_class_percentage.index)
    valid_classes = class_colors.dropna().index
    avg_class_percentage = avg_class_percentage.loc[valid_classes]
    std_class_percentage = std_class_percentage.loc[valid_classes]
    class_colors = class_colors.loc[valid_classes]

    # Sort
    sorted_indices = avg_class_percentage.sort_values(ascending=False).index
    avg_class_percentage = avg_class_percentage.loc[sorted_indices]
    std_class_percentage = std_class_percentage.loc[sorted_indices]
    class_colors = class_colors.loc[sorted_indices]

    # Nuclei counts per ROI
    nuclei_counts = obs_df[region_col].value_counts().reindex(sorted_indices)
    nuclei_df = pd.DataFrame({'ROI': sorted_indices, 'Nuclei_Count': nuclei_counts.values})

    # Plot
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.barh(avg_class_percentage.index, avg_class_percentage,
            xerr=std_class_percentage, color=class_colors, capsize=5)

    for class_name in avg_class_percentage.index:
        x_values = sample_class_percentage[class_name]
        ax.scatter(x_values, [class_name] * len(x_values), color='black', s=5, alpha=0.7, zorder=3)

    handles = [plt.Rectangle((0, 0), 1, 1, color=color) for color in class_colors]
    ax.legend(handles, avg_class_percentage.index, title='Region of Interest', loc='best')
    ax.set_xlabel('Percentage of Total (%)')
    ax.set_ylabel('Region of Interest')
    title_map = {'unique': 'Composition of Recovered Nuclei by Brain Region, Unique',
                 'multi': 'Composition of Recovered Nuclei by Brain Region, Multi Only'}
    ax.set_title(title_map.get(registration_category, 'ROI Composition'))
    ax.invert_yaxis()

    plt.tight_layout()
    plt.tick_params(axis='y', labelleft=True)
    plt.savefig("manuscript_2c-percentage.svg")
    plt.show()

    return nuclei_df

# FIGURE 2C-ALTERNATE 3: COMPOSITION OF RECOVERED NUCLEI BY BRAIN REGION (ALL LABELS, PERCENTAGE OF TOTAL)

def region_composition_all_labels_percentage(
    adata,
    roi_col='roi_registration_category',
    region_col='region_of_interest_acronym',
    color_col='region_of_interest_color',
    sample_col='Sample_ID'
):
    """
    Plots the composition of recovered nuclei by brain region, including
    'unique', 'multi', and 'none' registration categories. Adds overall
    percentage of multi-mapped and unregistered nuclei.

    Parameters:
        adata (AnnData): The annotated data object.
        roi_col (str): Column in .obs indicating registration category.
        region_col (str): Column in .obs with region of interest acronyms.
        color_col (str): Column in .obs with color values for each region.
        sample_col (str): Column in .obs with sample IDs.

    Returns:
        pd.DataFrame: Nuclei count per region of interest, including 'Multi' and 'None'.
    """
    # Subset the data
    data_u = adata[adata.obs[roi_col] == 'unique'].copy()
    data_m = adata[adata.obs[roi_col] == 'multi'].copy()
    data_n = adata[adata.obs[roi_col] == 'none'].copy()

    obs_df_u = data_u.obs.copy()
    obs_df_m = data_m.obs.copy()
    obs_df_n = data_n.obs.copy()

    # Expand multi ROI rows
    expanded_rows = []
    for _, row in obs_df_m.iterrows():
        regions = row[region_col].split('_')
        for region in regions:
            new_row = row.copy()
            new_row[region_col] = region
            expanded_rows.append(new_row)
    expanded_obs_df_m = pd.DataFrame(expanded_rows)

    # Get region-color map from unique cells
    region_color_map = data_u.obs[[region_col, color_col]].dropna().drop_duplicates()
    region_color_dict = dict(zip(region_color_map[region_col], region_color_map[color_col]))
    expanded_obs_df_m[color_col] = expanded_obs_df_m[region_col].map(region_color_dict)

    # Unique ROI percentage calc
    sample_class_counts_u = obs_df_u.groupby([sample_col, region_col]).size().unstack(fill_value=0)
    sample_class_percentage_u = sample_class_counts_u.div(sample_class_counts_u.sum(axis=1), axis=0) * 100
    avg_class_percentage_u = sample_class_percentage_u.mean()
    std_class_percentage_u = sample_class_percentage_u.std()

    class_colors_u = obs_df_u.groupby(region_col)[color_col].first().reindex(avg_class_percentage_u.index)
    valid_classes_u = class_colors_u.dropna().index
    avg_class_percentage_u = avg_class_percentage_u.loc[valid_classes_u]
    std_class_percentage_u = std_class_percentage_u.loc[valid_classes_u]
    class_colors_u = class_colors_u.loc[valid_classes_u]

    sorted_indices_u = avg_class_percentage_u.sort_values(ascending=False).index
    avg_class_percentage_u = avg_class_percentage_u.loc[sorted_indices_u]
    std_class_percentage_u = std_class_percentage_u.loc[sorted_indices_u]
    class_colors_u = class_colors_u.loc[sorted_indices_u]

    # Compute total proportions
    total_nuclei = len(data_u) + len(data_m) + len(data_n)
    multi_percentage = (len(data_m) / total_nuclei) * 100
    none_percentage = (len(data_n) / total_nuclei) * 100

    # Append Multi/None to values and color map
    total_bars = pd.Series(avg_class_percentage_u, index=sorted_indices_u)
    total_bars.loc['Multi'] = multi_percentage
    total_bars.loc['None'] = none_percentage

    class_colors_u.loc['Multi'] = 'lightgray'
    class_colors_u.loc['None'] = 'gray'

    # Append std values (zero for Multi/None)
    std_combined = std_class_percentage_u.reindex(total_bars.index, fill_value=0)

    # Nuclei count output
    nuclei_counts = pd.Series({roi: (obs_df_u[region_col] == roi).sum() for roi in sorted_indices_u})
    nuclei_counts['Multi'] = len(data_m)
    nuclei_counts['None'] = len(data_n)
    nuclei_df = pd.DataFrame({'ROI': total_bars.index, 'Nuclei_Count': nuclei_counts.values})

    # Plot
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.barh(total_bars.index, total_bars, 
            xerr=std_combined, color=class_colors_u.reindex(total_bars.index), capsize=5)

    ax.set_xlabel('Percentage of Total (%)')
    ax.set_ylabel('Region of Interest')
    ax.set_title('Composition of Recovered Nuclei by Brain Region')
    ax.invert_yaxis()

    plt.tight_layout()
    plt.tick_params(axis='y', labelleft=True)
    plt.savefig("manuscript_2c-all_labels_percentage.svg")
    plt.show()

    return nuclei_df

# FIGURE 2D: COMPOSITION OF RECOVERED NUCLEI ACROSS NEUROTRANSMITTERS

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def neurotransmitter_composition(
    adata,
    neurotransmitter_col='neurotransmitter',
    color_col='neurotransmitter_color',
    sample_col='Sample_ID',
    class_col='class_name',
    exclude_class=None,
    exclude_neurotransmitter=None
):
    """
    Plots the composition of recovered nuclei by neurotransmitter type using absolute counts (log scale).
    Filters out missing or 'Unmapped' neurotransmitters.
    """
    obs_df = adata.obs.copy()

    # === Normalize exclusion inputs ===
    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]
    if exclude_class is None:
        exclude_class = []

    if isinstance(exclude_neurotransmitter, str):
        exclude_neurotransmitter = [exclude_neurotransmitter]
    if exclude_neurotransmitter is None:
        exclude_neurotransmitter = []

    # === Exclude specified classes ===
    obs_df = obs_df[~obs_df[class_col].isin(exclude_class)]

    # === Fix categorical issue and fill "Unmapped" ===
    if pd.api.types.is_categorical_dtype(obs_df[neurotransmitter_col]):
        if "Unmapped" not in obs_df[neurotransmitter_col].cat.categories:
            obs_df[neurotransmitter_col] = obs_df[neurotransmitter_col].cat.add_categories(["Unmapped"])

    obs_df[neurotransmitter_col] = obs_df[neurotransmitter_col].fillna("Unmapped")
    obs_df.loc[obs_df[neurotransmitter_col].astype(str).str.strip() == "", neurotransmitter_col] = "Unmapped"

    # === Exclude 'Unmapped' and user-defined exclusions ===
    obs_df = obs_df[~obs_df[neurotransmitter_col].isin(["Unmapped", ""] + exclude_neurotransmitter)]

    # === Count nuclei per neurotransmitter per sample ===
    sample_class_counts = obs_df.groupby([sample_col, neurotransmitter_col]).size().unstack(fill_value=0)

    avg_class_counts = sample_class_counts.mean()
    std_class_counts = sample_class_counts.std()

    # === Drop any neurotransmitter with 0 count across all samples ===
    nonzero = avg_class_counts[avg_class_counts > 0].sort_values(ascending=False)
    avg_class_counts = avg_class_counts.loc[nonzero.index]
    std_class_counts = std_class_counts.loc[nonzero.index]

    # === Get colors ===
    class_colors = (
        obs_df.groupby(neurotransmitter_col)[color_col]
        .first()
        .reindex(avg_class_counts.index)
        .astype(str)
        .fillna("#A9A9A9")
    )

    # === Plot ===
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.barh(
        avg_class_counts.index,
        avg_class_counts.values,
        xerr=std_class_counts,
        color=class_colors.values,
        capsize=5,
        error_kw={'linewidth': 1}
    )

    for nt in avg_class_counts.index:
        x_values = sample_class_counts[nt]
        ax.scatter(x_values, [nt] * len(x_values), color='black', s=5, alpha=0.7, zorder=3)

    ax.set_xlabel('log(Cell Count)')
    #ax.set_ylabel('Neurotransmitter')
    #ax.set_title('Composition of Recovered Nuclei by Neurotransmitter (Absolute)')
    ax.set_xscale("log")
    ax.invert_yaxis()

    # Remove top and right borders
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.tight_layout()
    plt.xlim([1,10000])
    plt.tick_params(axis='y', labelleft=True)
    plt.savefig("manuscript_2d.svg", format="svg", bbox_inches="tight")
    plt.show()

    return pd.DataFrame({
        'Neurotransmitter': avg_class_counts.index,
        'Average_Count': avg_class_counts.values,
        'Std_Dev': std_class_counts.values
    })

# FIGURE 2D-ALTERNATE: COMPOSITION OF RECOVERED NUCLEI ACROSS NEUROTRANSMITTERS, PERCENTAGE RECOVERY

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def neurotransmitter_composition_percentage(
    adata,
    neurotransmitter_col='neurotransmitter',
    color_col='neurotransmitter_color',
    sample_col='Sample_ID'
):
    """
    Plots the composition of recovered nuclei by neurotransmitter type, with error bars and per-sample dots.
    Replaces missing or empty neurotransmitter labels with "Unmapped", and assigns default gray if color is missing.
    
    Returns:
        pd.DataFrame: Dataframe with average and std percentage per neurotransmitter.
    """
    obs_df = adata.obs.copy()

    # Ensure "Unmapped" is a valid category if column is categorical
    if pd.api.types.is_categorical_dtype(obs_df[neurotransmitter_col]):
        if "Unmapped" not in obs_df[neurotransmitter_col].cat.categories:
            obs_df[neurotransmitter_col] = obs_df[neurotransmitter_col].cat.add_categories("Unmapped")

    # Replace missing or blank values
    obs_df[neurotransmitter_col] = obs_df[neurotransmitter_col].fillna("Unmapped")
    obs_df.loc[obs_df[neurotransmitter_col].astype(str).str.strip() == "", neurotransmitter_col] = "Unmapped"

    # Count per neurotransmitter per sample
    sample_class_counts = obs_df.groupby([sample_col, neurotransmitter_col]).size().unstack(fill_value=0)
    sample_class_percentage = sample_class_counts.div(sample_class_counts.sum(axis=1), axis=0) * 100

    avg_class_percentage = sample_class_percentage.mean()
    std_class_percentage = sample_class_percentage.std()

    sorted_indices = avg_class_percentage.sort_values(ascending=False).index
    avg_class_percentage = avg_class_percentage.loc[sorted_indices]
    std_class_percentage = std_class_percentage.loc[sorted_indices]

    # Get class colors and sanitize
    class_colors = (
        obs_df.groupby(neurotransmitter_col)[color_col]
        .first()
        .reindex(sorted_indices)
        .astype(str)  # force to string to catch all NaNs
        .replace("nan", "#A9A9A9")  # replace 'nan' string with gray
    )

    # Plot
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.barh(
        avg_class_percentage.index,
        avg_class_percentage.values,
        xerr=std_class_percentage,
        color=class_colors.values,
        capsize=5
    )

    for class_name in avg_class_percentage.index:
        x_values = sample_class_percentage[class_name]
        ax.scatter(x_values, [class_name] * len(x_values), color='black', s=5, alpha=0.7, zorder=3)

    handles = [plt.Rectangle((0, 0), 1, 1, color=color) for color in class_colors]
    ax.legend(handles, avg_class_percentage.index, title='Neurotransmitter Name', loc='best')

    ax.set_xlabel('Percentage of Total (%)')
    ax.set_ylabel('Neurotransmitter')
    ax.set_title('Composition of Recovered Nuclei by Neurotransmitter')
    ax.invert_yaxis()

    plt.tight_layout()
    plt.tick_params(axis='y', labelleft=True)
    plt.savefig("manuscript_2d-percentage.svg")
    plt.show()

    return pd.DataFrame({
        'Neurotransmitter': avg_class_percentage.index,
        'Average_Percentage': avg_class_percentage.values,
        'Std_Dev': std_class_percentage.values
    })



### ----- FIGURE 3: UMI AND UNIQUE GENE DISTRIBUTION ----- ###

# FIGURE 3A/3D: UMIS AND FEATURES ACROSS CLASSES

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd

def umi_feature_class(
    adata,
    umi_min=1000,
    umi_max=20000,
    class_col='class_name',
    color_col='class_color',
    sample_col='Sample_ID',
    exclude_class=None
):
    """
    Plots violin plots for total_UMIs and nFeature_RNA by class,
    including combined 'All Glia' and 'All Neurons' classes appended at the end.
    """

    neuron_classes = {
        "01 IT-ET Glut", "02 NP-CT-L6b Glut", "03 OB-CR Glut", "04 DG-IMN Glut",
        "05 OB-IMN GABA", "06 CTX-CGE GABA", "07 CTX-MGE GABA", "08 CNU-MGE GABA",
        "09 CNU-LGE GABA", "10 LSX GABA", "11 CNU-HYa GABA", "12 HY GABA",
        "13 CNU-HYa Glut", "14 HY Glut", "15 HY Gnrh1 Glut", "16 HY MM Glut",
        "17 MH-LH Glut", "18 TH Glut", "19 MB Glut", "20 MB GABA", "21 MB Dopa",
        "22 MB-HB Sero", "23 P Glut", "24 MY Glut", "25 Pineal Glut", "26 P GABA",
        "27 MY GABA", "28 CB GABA", "29 CB Glut"
    }

    glia_classes = {
        "30 Astro-Epen", "31 OPC-Oligo", "32 OEC", "33 Vascular", "34 Immune"
    }

    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]
    elif exclude_class is None:
        exclude_class = []

    # Filter and copy
    filtered_adata = adata[
        (adata.obs['total_UMIs'] >= umi_min) &
        (adata.obs['total_UMIs'] <= umi_max)
    ].copy()
    obs_df = filtered_adata.obs.copy()

    # Create "All Glia" and "All Neurons"
    glia_df = obs_df[obs_df[class_col].isin(glia_classes)].copy()
    neuron_df = obs_df[obs_df[class_col].isin(neuron_classes)].copy()
    glia_df[class_col] = 'All Glia'
    neuron_df[class_col] = 'All Neurons'

    # Combine into a single DataFrame
    combined_df = pd.concat([obs_df, glia_df, neuron_df], ignore_index=True)

    # Compute class counts for ordering
    sample_class_counts = combined_df.groupby([sample_col, class_col]).size().unstack(fill_value=0)
    avg_class_counts = sample_class_counts.mean()

    # Initial order without all-neuron/glia classes
    ordered_classes = avg_class_counts.drop(['All Glia', 'All Neurons'], errors='ignore').sort_values(ascending=False).index.tolist()

    # Append new classes at the end if present
    if 'All Glia' in avg_class_counts:
        ordered_classes.append('All Glia')
    if 'All Neurons' in avg_class_counts:
        ordered_classes.append('All Neurons')

    # Filter exclusions
    class_list = [cls for cls in ordered_classes if cls not in exclude_class]

    # Build class color mapping
    class_colors_raw = combined_df.groupby(class_col)[color_col].first()
    if pd.api.types.is_categorical_dtype(class_colors_raw):
        if "gray" not in class_colors_raw.cat.categories:
            class_colors_raw = class_colors_raw.cat.add_categories(["gray"])
    class_colors_raw = class_colors_raw.fillna("gray")

    class_colors = {cls: class_colors_raw.get(cls, "gray") for cls in class_list}
    class_colors['All Neurons'] = 'white'
    class_colors['All Glia'] = 'black'

    # === Plot total_UMIs ===
    fig, ax = plt.subplots(figsize=(20, 4))
    sns.violinplot(
        x=class_col, y='total_UMIs',
        data=combined_df,
        order=class_list,
        inner=None, dodge=False,
        bw=0.1, width=0.5, palette=class_colors, ax=ax
    )
    sns.stripplot(
        x=class_col, y='total_UMIs',
        data=combined_df,
        order=class_list,
        color='black', jitter=0.4, size=0, alpha=0.6, ax=ax
    )
    ax.set_yscale("log")
    ax.set_ylim(100, 100000)
    ax.set_ylabel("")
    ax.set_xlabel("")
    for label in ax.get_xticklabels():
        label.set_rotation(45)
        label.set_ha('right')
    ax.tick_params(axis='x', bottom=False, labelbottom=False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    plt.tight_layout()
    plt.savefig("manuscript_3a_3d-umi.svg", format="svg")
    plt.show()

    # === Plot nFeature_RNA ===
    fig, ax = plt.subplots(figsize=(20, 4))
    sns.violinplot(
        x=class_col, y='nFeature_RNA',
        data=combined_df,
        order=class_list,
        inner=None, dodge=False,
        bw=0.1, width=0.5, palette=class_colors, ax=ax
    )
    sns.stripplot(
        x=class_col, y='nFeature_RNA',
        data=combined_df,
        order=class_list,
        color='black', jitter=0.4, size=0, alpha=0.6, ax=ax
    )
    ax.set_yscale("log")
    ax.set_ylim(100, 10000)
    ax.set_ylabel("")
    ax.set_xlabel("")
    #ax.tick_params(axis='x', labelbottom=False)
    for label in ax.get_xticklabels():
        label.set_rotation(45)
        label.set_ha('right')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()
    plt.savefig("manuscript_3a_3d-feature.svg", format="svg")
    plt.show()


# FIGURE 3B: UMIS AND FEATURES ACROSS TREATMENTS

import matplotlib.pyplot as plt
import seaborn as sns

def umi_feature_treatment(
    adata,
    stim_treat,
    inhib_treat,
    controls,
    umi_min=1000,
    umi_max=20000,
    custom_labels=None 
):
    """
    Plots violin plots for total_UMIs and nFeature_RNA by treatment category,
    combining specified controls into one group.
    """

    # Treatment color map
    treatment_colors = {
        inhib_treat: '#00AFEEF4',
        stim_treat: '#39B54ABD',
        'Combined Saline Control': '#9394989E'
    }

    custom_labels = [
    'Tonic LC hyperactivation', 
    'Tonic LC hypoactivation', 
    'Control group'
]

    # Filter and copy the data
    filtered_adata = adata[
        (adata.obs['total_UMIs'] >= umi_min) &
        (adata.obs['total_UMIs'] <= umi_max)
    ].copy()

    # Create a combined treatment column
    def label_treatment(treat):
        if treat == stim_treat:
            return stim_treat
        elif treat == inhib_treat:
            return inhib_treat
        elif treat in controls:
            return 'Combined Saline Control'
        else:
            return 'Other'

    filtered_adata.obs['Treatment_combined'] = filtered_adata.obs['Treatment'].apply(label_treatment)
    filtered_adata = filtered_adata[filtered_adata.obs['Treatment_combined'] != 'Other']

    order = [stim_treat, inhib_treat, 'Combined Saline Control']

    # === Plot total_UMIs ===
    fig, ax = plt.subplots(figsize=(3, 4.5))
    sns.violinplot(
        x='Treatment_combined', y='total_UMIs',
        data=filtered_adata.obs,
        order=order,
        inner=None, dodge=False,
        palette=treatment_colors, bw=0.1, width=0.5, ax=ax
    )
    sns.stripplot(
        x='Treatment_combined', y='total_UMIs',
        data=filtered_adata.obs,
        order=order,
        color='black', jitter=0.4, size=0, alpha=0.6, ax=ax
    )
    ax.set_yscale("log")
    ax.set_ylim(100, 100000)
    ax.set_ylabel("")
    ax.set_xlabel("")
    ax.tick_params(axis='x', bottom=False, labelbottom=False)

    # Set manual tick labels if provided
    if custom_labels:
        ax.set_xticklabels(custom_labels, rotation=45, ha='right')
    else:
        for label in ax.get_xticklabels():
            label.set_rotation(45)
            label.set_ha('right')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    plt.tight_layout()
    plt.savefig("manuscript_3b-umi.svg", format="svg")
    plt.show()

    # === Plot nFeature_RNA ===
    fig, ax = plt.subplots(figsize=(3, 4.5))
    sns.violinplot(
        x='Treatment_combined', y='nFeature_RNA',
        data=filtered_adata.obs,
        order=order,
        inner=None, dodge=False,
        palette=treatment_colors, bw=0.1, width=0.5, ax=ax
    )
    sns.stripplot(
        x='Treatment_combined', y='nFeature_RNA',
        data=filtered_adata.obs,
        order=order,
        color='black', jitter=0.4, size=0, alpha=0.6, ax=ax
    )
    ax.set_yscale("log")
    ax.set_ylim(100, 10000)
    ax.set_ylabel("")
    ax.set_xlabel("")
    ax.tick_params(axis='x', labelbottom=False)

    if custom_labels:
        ax.set_xticklabels(custom_labels, rotation=45, ha='right')
    else:
        for label in ax.get_xticklabels():
            label.set_rotation(45)
            label.set_ha('right')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()
    plt.savefig("manuscript_3b-feature.svg", format="svg")
    plt.show()


# FIGURE 3C: UMIS AND FEATURES ACROSS BRAIN REGIONS

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd

def umi_feature_region(
    adata,
    umi_min=1000,
    umi_max=20000,
    exclude_region=None,
    registration_category='unique',
    region_col='region_of_interest_acronym',
    roi_col='roi_registration_category',
    color_col='region_of_interest_color'
):
    """
    Plots violin plots for total_UMIs and nFeature_RNA by region_of_interest_acronym,
    filtered by UMI thresholds and ROI registration category.
    """

    if exclude_region is None:
        exclude_region = []
    if isinstance(exclude_region, str):
        exclude_region = [exclude_region]

    if registration_category == 'multi':
        adata_sub = adata[adata.obs[roi_col] == 'multi'].copy()
        expanded_rows = []
        for _, row in adata_sub.obs.iterrows():
            regions = row[region_col].split('_')
            for region in regions:
                if region not in exclude_region:
                    new_row = row.copy()
                    new_row[region_col] = region
                    expanded_rows.append(new_row)
        obs_df = pd.DataFrame(expanded_rows)
    else:  # unique
        adata_sub = adata[adata.obs[roi_col] == 'unique'].copy()
        obs_df = adata_sub.obs.copy()
        obs_df = obs_df[~obs_df[region_col].isin(exclude_region)]

    obs_df = obs_df[(obs_df['total_UMIs'] >= umi_min) & (obs_df['total_UMIs'] <= umi_max)]

    # Region order and palette
    region_order = obs_df[region_col].unique().tolist()
    region_colors = obs_df.groupby(region_col)[color_col].first()

    if pd.api.types.is_categorical_dtype(region_colors):
        if 'gray' not in region_colors.cat.categories:
            region_colors = region_colors.cat.add_categories(['gray'])

    region_colors = region_colors.reindex(region_order).fillna('gray').to_dict()
    palette = [region_colors.get(region, 'gray') for region in region_order]

    # === Plot total_UMIs ===
    fig, ax = plt.subplots(figsize=(14, 6))
    sns.violinplot(
        x=region_col, y='total_UMIs',
        data=obs_df,
        inner=None, dodge=False, bw=0.1, width=0.5,
        palette=palette, order=region_order, ax=ax
    )
    sns.stripplot(
        x=region_col, y='total_UMIs',
        data=obs_df,
        color='black', dodge=True, jitter=0.4, size=0, alpha=0.6,
        order=region_order, ax=ax
    )
    ax.set_yscale("log")
    ax.set_ylim(100, 100000)
    ax.set_ylabel("")
    ax.set_xlabel("")
    for label in ax.get_xticklabels():
        label.set_rotation(45)
        label.set_ha('right')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.tick_params(axis='x', bottom=False, labelbottom=False)
    plt.tight_layout()
    plt.savefig("manuscript_2d-umi.svg", format="svg")
    plt.show()

    # === Plot nFeature_RNA ===
    fig, ax = plt.subplots(figsize=(14, 6))
    sns.violinplot(
        x=region_col, y='nFeature_RNA',
        data=obs_df,
        inner=None, dodge=False, bw=0.1,
        palette=palette, order=region_order, ax=ax
    )
    sns.stripplot(
        x=region_col, y='nFeature_RNA',
        data=obs_df,
        color='black', dodge=True, jitter=0.4, size=0, alpha=0.6,
        order=region_order, ax=ax
    )
    ax.set_yscale("log")
    ax.set_ylim(100, 10000)
    ax.set_ylabel("")
    ax.set_xlabel("")
    #ax.tick_params(axis='x', labelbottom=False)
    for label in ax.get_xticklabels():
        label.set_rotation(45)
        label.set_ha('right')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()
    plt.savefig("manuscript_2d-feature.svg", format="svg")
    plt.show()

# Figure 3X: UMIS AND FEATURES ACROSS SAMPLES

# import matplotlib.pyplot as plt
# import seaborn as sns
# import pandas as pd

# def umi_feature_sample(adata, umi_min=1000, umi_max=30000):
#     """
#     Plots violin plots for total_UMIs and nFeature_RNA by Sample_ID,
#     filtered by UMI thresholds, with cleaned and numerically sorted x-axis labels.

#     Parameters:
#     - adata: AnnData object
#     - umi_min: minimum total_UMIs for filtering
#     - umi_max: maximum total_UMIs for filtering
#     """

#     # Filter and copy data
#     filtered_adata = adata[(adata.obs['total_UMIs'] >= umi_min) & (adata.obs['total_UMIs'] <= umi_max)].copy()

#     # Clean Sample_ID labels: remove '.0' and convert to string
#     filtered_adata.obs['Sample_ID'] = filtered_adata.obs['Sample_ID'].astype(str).str.replace(r'\.0$', '', regex=True)

#     # Sort Sample_IDs numerically
#     sample_order = sorted(filtered_adata.obs['Sample_ID'].unique(), key=lambda x: float(x))

#     # === Plot total_UMIs ===
#     fig, ax = plt.subplots(figsize=(12, 6))
#     sns.violinplot(
#         x='Sample_ID', y='total_UMIs',
#         data=filtered_adata.obs,
#         order=sample_order,
#         inner=None, dodge=False,
#         bw=0.1, width=0.5, palette='Spectral', ax=ax
#     )
#     sns.stripplot(
#         x='Sample_ID', y='total_UMIs',
#         data=filtered_adata.obs,
#         order=sample_order,
#         color='black', jitter=0.4, size=0, alpha=0.6, ax=ax
#     )
#     ax.set_yscale("log")
#     ax.set_ylim(100, 100000)
#     #ax.set_title("Total UMIs per Sample")
#     ax.set_ylabel("UMIs")
#     ax.set_xlabel("")
#     ax.tick_params(axis='x', rotation=45)
#     ax.spines['top'].set_visible(False)
#     ax.spines['right'].set_visible(False)
#     plt.tight_layout()
#     plt.savefig("manuscript_3x-umi.svg", format="svg")
#     plt.show()

#     # === Plot nFeature_RNA ===
#     fig, ax = plt.subplots(figsize=(12, 6))
#     sns.violinplot(
#         x='Sample_ID', y='nFeature_RNA',
#         data=filtered_adata.obs,
#         order=sample_order,
#         inner=None, dodge=False,
#         bw=0.1, width=0.5, palette='Spectral', ax=ax
#     )
#     sns.stripplot(
#         x='Sample_ID', y='nFeature_RNA',
#         data=filtered_adata.obs,
#         order=sample_order,
#         color='black', jitter=0.4, size=0, alpha=0.6, ax=ax
#     )
#     ax.set_yscale("log")
#     ax.set_ylim(100, 100000)
#     #ax.set_title("Number of Genes Detected per Sample")
#     ax.set_ylabel("Genes")
#     ax.set_xlabel("")
#     ax.tick_params(axis='x', rotation=45)
#     ax.spines['top'].set_visible(False)
#     ax.spines['right'].set_visible(False)
#     plt.tight_layout()
#     plt.savefig("manuscript_3x-feature.svg", format="svg")
#     plt.show()

### ----- FIGURE 4: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION ACROSS CLASSES ----- ###

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns
import pandas as pd
import numpy as np

def gene_expression_class(adata, gene_names, excluded_classes=None):
    fig, axes = plt.subplots(len(gene_names), 1, figsize=(24, 2 * len(gene_names)), sharex=True)
    plt.subplots_adjust(hspace=0.3)  # <-- Add vertical space between subplots

    if not isinstance(gene_names, list):
        raise ValueError("gene_names must be a list of gene names.")
    if 'class_color' not in adata.obs.columns:
        raise ValueError("adata.obs must contain a 'class_color' column.")
    if isinstance(excluded_classes, str):
        excluded_classes = [excluded_classes]

    all_expression_data = []
    class_order_all = []

    for i, gene_name in enumerate(gene_names):
        if gene_name not in adata.var_names:
            raise ValueError(f"Gene '{gene_name}' not found in the dataset.")
        
        gene_expression = adata[:, gene_name].X
        if not isinstance(gene_expression, np.ndarray):
            gene_expression = gene_expression.toarray().flatten()
        else:
            gene_expression = gene_expression.flatten()
        
        plot_data = pd.DataFrame({
            "Gene_Expression": gene_expression,
            "Class_Name": adata.obs["class_name"].values,
            "Class_Color": adata.obs["class_color"].values
        })

        if excluded_classes is not None:
            plot_data = plot_data[~plot_data["Class_Name"].isin(excluded_classes)]

        plot_data = plot_data[plot_data["Gene_Expression"] > 0]
        plot_data["Gene_Name"] = gene_name
        all_expression_data.append(plot_data[["Gene_Name", "Class_Name", "Gene_Expression"]])

        if i == 0:
            class_order_all = plot_data["Class_Name"].value_counts().index.tolist()

        class_color_df = plot_data[["Class_Name", "Class_Color"]].drop_duplicates()
        class_to_color = dict(zip(class_color_df['Class_Name'], class_color_df['Class_Color']))
        palette = {cls: class_to_color.get(cls, '#333333') for cls in class_order_all}

        ax = axes[i] if len(gene_names) > 1 else axes
        sns.violinplot(
            x="Class_Name", y="Gene_Expression", data=plot_data,
            order=class_order_all, inner=None, common_norm=True,
            density_norm="width", bw_adjust=1, palette=palette, ax=ax
        )
        sns.stripplot(
            x="Class_Name", y="Gene_Expression", data=plot_data,
            order=class_order_all, color="black", size=0,
            jitter=True, alpha=0.6, ax=ax
        )

        ax.set_ylabel(f"{gene_name}")
        #ax.set_ylabel("")
        ax.set_xlabel("")
        ax.tick_params(axis='x', labelbottom=(i == len(gene_names) - 1))
        ax.set_ylim(0, 10)
        ax.set_yticks([0, 10])  # <-- Only show "0" and "10"

        # Remove top and right spines
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # Remove bottom spine for all but last subplot
        if i != len(gene_names) - 1:
            ax.spines['bottom'].set_visible(False)
            ax.tick_params(axis='x', bottom=False)

    plt.xticks(rotation=45, ha='right')
    #plt.tick_params(axis='x', labelbottom=False)
    plt.savefig("manuscript_4.svg", format="svg")
    plt.show()

    combined_df = pd.concat(all_expression_data, ignore_index=True)
    pivoted = combined_df.groupby(["Class_Name", "Gene_Name"])["Gene_Expression"].mean().unstack()
    pivoted = pivoted.loc[class_order_all]
    return pivoted.transpose()

### ----- FIGURE 5 (LC HYPERACTIVATION) & FIGURE 6 (LC HYPOACTIVATION): DIFFERENTIAL GENE EXPRESSION SUMMARY ----- ###

# FIGURE 5A (LC HYPERACTIVATION) & FIGURE 6A (LC HYPOACTIVATION): SUMMARY BY TREATMENT ACROSS CLASSES

# Figure 5A-1 & Figure 6A-1: Number of differentially expressed genes across classes

### test

# def deg_class_summary(
#     adata,
#     exp_treatment,
#     control_treatments,
#     class_col='class_nameHC0.99',
#     treatment_col='Treatment',
#     color_col='class_color',
#     logfc_threshold=2,
#     pval_threshold=0.05,
#     confidence_label='Unmapped',
#     logscale=False,
#     exclude_class=None,
#     ymax=None,
#     bar_width=1.0,
#     height=2.5
# ):
#     if isinstance(exclude_class, str):
#         exclude_class = [exclude_class]
#     elif exclude_class is None:
#         exclude_class = []

#     results = []
#     de_tables = {}

#     for subclass in adata.obs[class_col].unique():
#         if subclass == confidence_label or subclass in exclude_class:
#             continue

#         adata_subclass = adata[adata.obs[class_col] == subclass]
#         adata_subset = adata_subclass[adata_subclass.obs[treatment_col].isin(
#             [exp_treatment] + control_treatments
#         )]

#         treatment_counts = adata_subset.obs[treatment_col].value_counts()

#         if treatment_counts.get(exp_treatment, 0) < 2:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': 'Not enough samples in exp group'
#             })
#             continue

#         if sum([treatment_counts.get(t, 0) for t in control_treatments]) < 2:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': 'Not enough samples in controls'
#             })
#             continue

#         try:
#             adata_subset.obs['Treatment_collapsed'] = adata_subset.obs[treatment_col].replace(
#                 {t: 'Control' for t in control_treatments}
#             ).astype(str)

#             sc.tl.rank_genes_groups(
#                 adata_subset,
#                 groupby='Treatment_collapsed',
#                 groups=[exp_treatment],
#                 reference='Control',
#                 method='t-test'
#             )

#             de_results = pd.DataFrame({
#                 'gene': adata_subset.uns['rank_genes_groups']['names'][exp_treatment],
#                 'logfoldchanges': adata_subset.uns['rank_genes_groups']['logfoldchanges'][exp_treatment],
#                 'pvals_adj': adata_subset.uns['rank_genes_groups']['pvals_adj'][exp_treatment]
#             })

#             de_results['-log10(pval)'] = -np.log10(de_results['pvals_adj'] + 1e-300)
#             de_results['significant'] = (
#                 (abs(de_results['logfoldchanges']) > logfc_threshold) &
#                 (de_results['pvals_adj'] < pval_threshold)
#             )

#             significant_genes = de_results[de_results['significant']]
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': len(significant_genes),
#                 'status': 'Processed successfully'
#             })

#             de_tables[subclass] = de_results

#         except Exception as e:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': f'Error: {str(e)}'
#             })

#     # === DEG summary bar plot ===
#     deg_counts_df = pd.DataFrame(results)
#     deg_counts_df = deg_counts_df[deg_counts_df[class_col] != confidence_label]
#     deg_counts_df = deg_counts_df.sort_values(class_col)

#     # === Top classes display ===
#     top_classes_df = deg_counts_df.sort_values('DEG_count', ascending=False).head(10)
#     top_classes = top_classes_df[class_col].tolist()
#     print("\nTop classes by number of DEGs:")
#     for _, row in top_classes_df.iterrows():
#         print(f"  {row[class_col]}: {row['DEG_count']} DEGs")

#     # === Plotting ===
#     class_colors = adata.obs.groupby(class_col)[color_col].first().reindex(deg_counts_df[class_col])

#     x = np.arange(len(deg_counts_df))
#     figsize = (len(deg_counts_df) * bar_width, height)
#     fig, ax = plt.subplots(figsize=figsize)
#     ax.bar(x, deg_counts_df['DEG_count'], color=class_colors.values, width=bar_width)

#     if logscale:
#         ax.set_yscale('log')
#     else:
#         ax.set_ylim(0, ymax if ymax is not None else 10)

#     ax.tick_params(axis='y', width=4, length=20)
#     for spine in ['top', 'right']:
#         ax.spines[spine].set_visible(False)
#     ax.spines['left'].set_linewidth(5)

#     plt.tight_layout()
#     plt.savefig("manuscript_5a-1_6a-1.svg", format="svg")
#     plt.show()

#     # === Volcano plots for top classes ===
#     n_cols = 3
#     n_rows = int(np.ceil(len(top_classes) / n_cols))
#     fig, axes = plt.subplots(n_rows, n_cols, figsize=(6 * n_cols, 5 * n_rows))
#     axes = axes.flatten()

#     for i, cls in enumerate(top_classes):
#         df = de_tables[cls].copy()
#         ax = axes[i]

#         sns.scatterplot(
#             data=df,
#             x='logfoldchanges', y='-log10(pval)',
#             hue='significant',
#             palette={True: 'red', False: 'gray'},
#             ax=ax,
#             s=10,
#             edgecolor=None,
#             legend=False
#         )

#         ax.axvline(x=logfc_threshold, linestyle='--', color='black')
#         ax.axvline(x=-logfc_threshold, linestyle='--', color='black')
#         ax.axhline(y=-np.log10(pval_threshold), linestyle='--', color='black')
#         ax.set_title(cls)
#         ax.set_xlabel("log2 Fold Change")
#         ax.set_ylabel("-log10 adj p-value")
#         ax.set_ylim(0, 10)

#         top_sig = df[df['significant']].copy()
#         texts = []
#         points = []

#         for _, row in top_sig.iterrows():
#             x_val = row['logfoldchanges']
#             y_val = row['-log10(pval)']
#             text = ax.text(
#                 x_val,
#                 y_val + 0.4,
#                 row['gene'],
#                 fontsize=8,
#                 ha='left',
#                 va='bottom'
#             )
#             texts.append(text)
#             points.append((x_val, y_val))

#         # adjust_text(
#         #     texts,
#         #     ax=ax,
#         #     only_move={'points': 'y', 'texts': 'xy'},
#         #     expand_points=(1.2, 1.2),
#         #     force_text=0.5,
#         #     force_points=0.2
#         # )

#         for text, (x_val, y_val) in zip(texts, points):
#             ax.annotate(
#                 '',
#                 xy=(x_val, y_val),
#                 xytext=text.get_position(),
#                 arrowprops=dict(arrowstyle='-', color='black', lw=0.5),
#                 annotation_clip=False
#             )

#         for j in range(i + 1, len(axes)):
#             fig.delaxes(axes[j])

#         plt.tight_layout()
#         plt.savefig("manuscript_5c_6c.svg", format="svg")
#         plt.show()

#         class_deg_list = list(zip(deg_counts_df[class_col], deg_counts_df['DEG_count']))
#         return deg_counts_df, top_classes, class_deg_list

# end test

import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
import scanpy as sc
from adjustText import adjust_text

def deg_class_summary(
    adata,
    exp_treatment,
    control_treatments,
    class_col='class_nameHC0.99',
    treatment_col='Treatment',
    color_col='class_color',
    logfc_threshold=2,
    pval_threshold=0.05,
    confidence_label='Unmapped',
    logscale=False,
    exclude_class=None,
    ymax=None,
    bar_width=1.0,
    height=2.5
):
    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]
    elif exclude_class is None:
        exclude_class = []

    results = []
    de_tables = {}
    significant_gene_tables = {}

    for subclass in adata.obs[class_col].unique():
        if subclass == confidence_label or subclass in exclude_class:
            continue

        adata_subclass = adata[adata.obs[class_col] == subclass]
        adata_subset = adata_subclass[adata_subclass.obs[treatment_col].isin(
            [exp_treatment] + control_treatments
        )]

        treatment_counts = adata_subset.obs[treatment_col].value_counts()

        if treatment_counts.get(exp_treatment, 0) < 2:
            results.append({
                class_col: subclass,
                'DEG_count': 0,
                'status': 'Not enough samples in exp group'
            })
            continue

        if sum([treatment_counts.get(t, 0) for t in control_treatments]) < 2:
            results.append({
                class_col: subclass,
                'DEG_count': 0,
                'status': 'Not enough samples in controls'
            })
            continue

        try:
            adata_subset.obs['Treatment_collapsed'] = adata_subset.obs[treatment_col].replace(
                {t: 'Control' for t in control_treatments}
            ).astype(str)

            sc.tl.rank_genes_groups(
                adata_subset,
                groupby='Treatment_collapsed',
                groups=[exp_treatment],
                reference='Control',
                method='t-test'
            )

            de_results = pd.DataFrame({
                'gene': adata_subset.uns['rank_genes_groups']['names'][exp_treatment],
                'logfoldchanges': adata_subset.uns['rank_genes_groups']['logfoldchanges'][exp_treatment],
                'pvals_adj': adata_subset.uns['rank_genes_groups']['pvals_adj'][exp_treatment]
            })

            de_results['-log10(pval)'] = -np.log10(de_results['pvals_adj'] + 1e-300)
            de_results['significant'] = (
                (abs(de_results['logfoldchanges']) > logfc_threshold) &
                (de_results['pvals_adj'] < pval_threshold)
            )

            significant_genes = de_results[de_results['significant']]
            results.append({
                class_col: subclass,
                'DEG_count': len(significant_genes),
                'status': 'Processed successfully'
            })

            de_tables[subclass] = de_results
            significant_gene_tables[subclass] = significant_genes[['gene', 'logfoldchanges', '-log10(pval)']]

        except Exception as e:
            results.append({
                class_col: subclass,
                'DEG_count': 0,
                'status': f'Error: {str(e)}'
            })

    # === DEG summary bar plot ===
    deg_counts_df = pd.DataFrame(results)
    deg_counts_df = deg_counts_df[deg_counts_df[class_col] != confidence_label]
    deg_counts_df = deg_counts_df.sort_values(class_col)

    adata.obs[color_col] = adata.obs[color_col].astype(str)

    valid_colors = (
        adata.obs[adata.obs[color_col] != 'gray']
        .drop_duplicates(subset=class_col)
        .set_index(class_col)[color_col]
    )

    fallback_colors = (
        adata.obs[[class_col, color_col]]
        .drop_duplicates(subset=class_col)
        .set_index(class_col)[color_col]
    )

    class_colors = valid_colors.combine_first(fallback_colors)

    fig, ax = plt.subplots(figsize=(20, 8))
    ax.bar(
        deg_counts_df[class_col],
        deg_counts_df['DEG_count'],
        color=deg_counts_df[class_col].map(class_colors),
        width=bar_width
    )

    ax.set_xticks(np.arange(len(deg_counts_df[class_col])))
    ax.set_xticklabels(deg_counts_df[class_col], rotation=45, ha='right')

    if logscale:
        ax.set_yscale('log')
    else:
        ax.set_ylim(0, ymax if ymax is not None else 10)

    ax.tick_params(axis='y', width=4, length=20)
    for spine in ['top', 'right']:
        ax.spines[spine].set_visible(False)
    ax.spines['left'].set_linewidth(5)

    plt.tight_layout()
    plt.savefig("manuscript_5a-1_6a-1.svg", format="svg")
    plt.show()

    # === Volcano plots for top classes ===
    top_classes = deg_counts_df[
        deg_counts_df['DEG_count'] >= deg_counts_df['DEG_count'].nlargest(3).min()
    ][class_col].tolist()

    n_cols = 3
    n_rows = int(np.ceil(len(top_classes) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(6 * n_cols, 5 * n_rows))
    axes = axes.flatten()

    for i, cls in enumerate(top_classes):
        df = de_tables[cls].copy()
        ax = axes[i]

        sns.scatterplot(
            data=df,
            x='logfoldchanges', y='-log10(pval)',
            hue='significant',
            palette={True: 'red', False: 'gray'},
            ax=ax,
            s=10,
            edgecolor=None,
            legend=False
        )

        ax.axvline(x=logfc_threshold, linestyle='--', color='black')
        ax.axvline(x=-logfc_threshold, linestyle='--', color='black')
        ax.axhline(y=-np.log10(pval_threshold), linestyle='--', color='black')
        ax.set_title(cls)
        ax.set_xlabel("log2 Fold Change")
        ax.set_ylabel("-log10 adj p-value")
        ax.set_ylim(0, 10)

        top_sig = df[df['significant']].copy()
        texts = []
        points = []

        for _, row in top_sig.iterrows():
            x_val = row['logfoldchanges']
            y_val = row['-log10(pval)']
            text = ax.text(
                x_val,
                y_val + 0.4,
                row['gene'],
                fontsize=8,
                ha='left',
                va='bottom'
            )
            texts.append(text)
            points.append((x_val, y_val))

        adjust_text(
            texts,
            ax=ax,
            only_move={'points': 'y', 'texts': 'xy'},
            expand_points=(1.2, 1.2),
            force_text=0.5,
            force_points=0.2
        )

        for text, (x_val, y_val) in zip(texts, points):
            ax.annotate(
                '',
                xy=(x_val, y_val),
                xytext=text.get_position(),
                arrowprops=dict(arrowstyle='-', color='black', lw=0.5),
                annotation_clip=False
            )

    for j in range(i + 1, len(axes)):
        fig.delaxes(axes[j])

    plt.tight_layout()
    plt.savefig("manuscript_5c_6c.svg", format="svg")
    plt.show()

    return deg_counts_df, significant_gene_tables


# old, without returns

# import matplotlib.pyplot as plt
# import seaborn as sns
# import numpy as np
# import pandas as pd
# import scanpy as sc
# from adjustText import adjust_text

# def deg_class_summary(
#     adata,
#     exp_treatment,
#     control_treatments,
#     class_col='class_nameHC0.99',
#     treatment_col='Treatment',
#     color_col='class_color',
#     logfc_threshold=2,
#     pval_threshold=0.05,
#     confidence_label='Unmapped',
#     logscale=False,
#     exclude_class=None,
#     ymax=None,
#     bar_width=1.0,
#     height=2.5
# ):
#     if isinstance(exclude_class, str):
#         exclude_class = [exclude_class]
#     elif exclude_class is None:
#         exclude_class = []

#     results = []
#     de_tables = {}

#     for subclass in adata.obs[class_col].unique():
#         if subclass == confidence_label or subclass in exclude_class:
#             continue

#         adata_subclass = adata[adata.obs[class_col] == subclass]
#         adata_subset = adata_subclass[adata_subclass.obs[treatment_col].isin(
#             [exp_treatment] + control_treatments
#         )]

#         treatment_counts = adata_subset.obs[treatment_col].value_counts()

#         if treatment_counts.get(exp_treatment, 0) < 2:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': 'Not enough samples in exp group'
#             })
#             continue

#         if sum([treatment_counts.get(t, 0) for t in control_treatments]) < 2:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': 'Not enough samples in controls'
#             })
#             continue

#         try:
#             adata_subset.obs['Treatment_collapsed'] = adata_subset.obs[treatment_col].replace(
#                 {t: 'Control' for t in control_treatments}
#             ).astype(str)

#             sc.tl.rank_genes_groups(
#                 adata_subset,
#                 groupby='Treatment_collapsed',
#                 groups=[exp_treatment],
#                 reference='Control',
#                 method='t-test'
#             )

#             de_results = pd.DataFrame({
#                 'gene': adata_subset.uns['rank_genes_groups']['names'][exp_treatment],
#                 'logfoldchanges': adata_subset.uns['rank_genes_groups']['logfoldchanges'][exp_treatment],
#                 'pvals_adj': adata_subset.uns['rank_genes_groups']['pvals_adj'][exp_treatment]
#             })

#             de_results['-log10(pval)'] = -np.log10(de_results['pvals_adj'] + 1e-300)
#             de_results['significant'] = (
#                 (abs(de_results['logfoldchanges']) > logfc_threshold) &
#                 (de_results['pvals_adj'] < pval_threshold)
#             )

#             significant_genes = de_results[de_results['significant']]
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': len(significant_genes),
#                 'status': 'Processed successfully'
#             })

#             de_tables[subclass] = de_results

#         except Exception as e:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': f'Error: {str(e)}'
#             })

#     # === DEG summary bar plot ===
#     deg_counts_df = pd.DataFrame(results)
#     deg_counts_df = deg_counts_df[deg_counts_df[class_col] != confidence_label]
#     deg_counts_df = deg_counts_df.sort_values(class_col)

#     # === Improved class color mapping ===
#     adata.obs[color_col] = adata.obs[color_col].astype(str)

#     valid_colors = (
#         adata.obs[adata.obs[color_col] != 'gray']
#         .drop_duplicates(subset=class_col)
#         .set_index(class_col)[color_col]
#     )

#     fallback_colors = (
#         adata.obs[[class_col, color_col]]
#         .drop_duplicates(subset=class_col)
#         .set_index(class_col)[color_col]
#     )

#     class_colors = valid_colors.combine_first(fallback_colors)

#     fig, ax = plt.subplots(figsize=(20, 8))
#     ax.bar(
#         deg_counts_df[class_col],
#         deg_counts_df['DEG_count'],
#         color=deg_counts_df[class_col].map(class_colors),
#         width=bar_width
#     )

#     ax.set_xticks(np.arange(len(deg_counts_df[class_col])))
#     ax.set_xticklabels(deg_counts_df[class_col], rotation=45, ha='right')

#     if logscale:
#         ax.set_yscale('log')
#     else:
#         ax.set_ylim(0, ymax if ymax is not None else 10)

#     ax.tick_params(axis='y', width=4, length=20)
#     for spine in ['top', 'right']:
#         ax.spines[spine].set_visible(False)
#     ax.spines['left'].set_linewidth(5)

#     plt.tight_layout()
#     plt.savefig("manuscript_5a-1_6a-1.svg", format="svg")
#     plt.show()

#     # === Volcano plots for top classes ===
#     top_classes = deg_counts_df[
#         deg_counts_df['DEG_count'] >= deg_counts_df['DEG_count'].nlargest(3).min()
#     ][class_col].tolist()

#     n_cols = 3
#     n_rows = int(np.ceil(len(top_classes) / n_cols))
#     fig, axes = plt.subplots(n_rows, n_cols, figsize=(6 * n_cols, 5 * n_rows))
#     axes = axes.flatten()

#     for i, cls in enumerate(top_classes):
#         df = de_tables[cls].copy()
#         ax = axes[i]

#         sns.scatterplot(
#             data=df,
#             x='logfoldchanges', y='-log10(pval)',
#             hue='significant',
#             palette={True: 'red', False: 'gray'},
#             ax=ax,
#             s=10,
#             edgecolor=None,
#             legend=False
#         )

#         ax.axvline(x=logfc_threshold, linestyle='--', color='black')
#         ax.axvline(x=-logfc_threshold, linestyle='--', color='black')
#         ax.axhline(y=-np.log10(pval_threshold), linestyle='--', color='black')
#         ax.set_title(cls)
#         ax.set_xlabel("log2 Fold Change")
#         ax.set_ylabel("-log10 adj p-value")
#         ax.set_ylim(0, 10)

#         # Label all significant genes
#         top_sig = df[df['significant']].copy()
#         texts = []
#         points = []

#         for _, row in top_sig.iterrows():
#             x_val = row['logfoldchanges']
#             y_val = row['-log10(pval)']
#             text = ax.text(
#                 x_val,
#                 y_val + 0.4,
#                 row['gene'],
#                 fontsize=8,
#                 ha='left',
#                 va='bottom'
#             )
#             texts.append(text)
#             points.append((x_val, y_val))

#         adjust_text(
#             texts,
#             ax=ax,
#             only_move={'points': 'y', 'texts': 'xy'},
#             expand_points=(1.2, 1.2),
#             force_text=0.5,
#             force_points=0.2
#         )

#         for text, (x_val, y_val) in zip(texts, points):
#             ax.annotate(
#                 '',
#                 xy=(x_val, y_val),
#                 xytext=text.get_position(),
#                 arrowprops=dict(arrowstyle='-', color='black', lw=0.5),
#                 annotation_clip=False
#             )

#     for j in range(i + 1, len(axes)):
#         fig.delaxes(axes[j])

#     plt.tight_layout()
#     plt.savefig("manuscript_5c_6c.svg", format="svg")
#     plt.show()

#     return deg_counts_df


# import pandas as pd
# import numpy as np
# import matplotlib.pyplot as plt
# import scanpy as sc

# def calculate_figsize(num_bars, bar_width=1.0, height=2.5):
#     return (num_bars * bar_width, height)

# def deg_class_summary_old(
#     adata,
#     exp_treatment,
#     control_treatments,
#     class_col='class_nameHC0.99',
#     treatment_col='Treatment',
#     color_col='class_color',
#     logfc_threshold=2,
#     pval_threshold=0.05,
#     confidence_label='Unmapped',
#     logscale=False,
#     exclude_class=None,
#     ymax=None,
#     bar_width=1.0,
#     height=2.5
# ):
#     if isinstance(exclude_class, str):
#         exclude_class = [exclude_class]
#     elif exclude_class is None:
#         exclude_class = []

#     results = []

#     for subclass in adata.obs[class_col].unique():
#         if subclass == confidence_label or subclass in exclude_class:
#             continue

#         adata_subclass = adata[adata.obs[class_col] == subclass]
#         adata_subset = adata_subclass[adata_subclass.obs[treatment_col].isin(
#             [exp_treatment] + control_treatments
#         )]

#         treatment_counts = adata_subset.obs[treatment_col].value_counts()

#         if treatment_counts.get(exp_treatment, 0) < 2:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': 'Not enough samples in exp group'
#             })
#             continue

#         if sum([treatment_counts.get(t, 0) for t in control_treatments]) < 2:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': 'Not enough samples in controls'
#             })
#             continue

#         try:
#             adata_subset.obs['Treatment_collapsed'] = adata_subset.obs[treatment_col].replace(
#                 {t: 'Control' for t in control_treatments}
#             ).astype(str)

#             sc.tl.rank_genes_groups(
#                 adata_subset,
#                 groupby='Treatment_collapsed',
#                 groups=[exp_treatment],
#                 reference='Control',
#                 method='t-test'
#             )

#             de_results = pd.DataFrame({
#                 'gene': adata_subset.uns['rank_genes_groups']['names'][exp_treatment],
#                 'logfoldchanges': adata_subset.uns['rank_genes_groups']['logfoldchanges'][exp_treatment],
#                 'pvals_adj': adata_subset.uns['rank_genes_groups']['pvals_adj'][exp_treatment]
#             })

#             significant_genes = de_results[
#                 (abs(de_results['logfoldchanges']) > logfc_threshold) &
#                 (de_results['pvals_adj'] < pval_threshold)
#             ]

#             results.append({
#                 class_col: subclass,
#                 'DEG_count': len(significant_genes),
#                 'status': 'Processed successfully'
#             })

#         except Exception as e:
#             results.append({
#                 class_col: subclass,
#                 'DEG_count': 0,
#                 'status': f'Error: {str(e)}'
#             })

#     deg_counts_df = pd.DataFrame(results)
#     deg_counts_df = deg_counts_df[deg_counts_df[class_col] != confidence_label]
#     deg_counts_df = deg_counts_df.sort_values(class_col)

#     class_colors = adata.obs.groupby(class_col)[color_col].first().reindex(deg_counts_df[class_col])

#     # === Plot ===
#     x = np.arange(len(deg_counts_df))
#     figsize = calculate_figsize(n_bars=len(deg_counts_df), bar_width=bar_width, height=height)
#     fig, ax = plt.subplots(figsize=figsize)
#     ax.bar(x, deg_counts_df['DEG_count'], color=class_colors.values, width=bar_width)

#     if logscale:
#         ax.set_yscale('log')
#     else:
#         if ymax is not None:
#             ax.set_ylim(0, ymax)
#         else:
#             ax.set_ylim(0, 10)

#     ax.set_xticks([])  # Remove x-axis ticks
#     ax.tick_params(axis='y', width=4, length=20)
#     ax.tick_params(bottom=False)

#     for spine in ['top', 'right', 'bottom']:
#         ax.spines[spine].set_visible(False)
#     ax.spines['left'].set_linewidth(5)

#     plt.tight_layout()
#     plt.savefig("manuscript_3a-1_4a-1.svg", format="svg")
#     plt.show()

#     return deg_counts_df


# Figure 5A-2 & Figure 6A-2: Breakdown of nuclei by brain structure across classes

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def region_proportion_class(
    adata,
    exp_treatment,
    control_treatments,
    class_col='class_nameHC0.99',
    treatment_col='Treatment',
    region_col='region_of_interest_name',
    region_color_col='region_of_interest_color',
    exclude_class='Unmapped',
    bar_width=1.0
):
    """
    Plots a stacked bar chart showing the proportion of nuclei from each brain region,
    grouped by cell class. Only includes nuclei from exp_treatment or control_treatments groups.
    """

    def calculate_figsize(n_bars, bar_width=1.0, height=2.5):
        fig_width = bar_width * n_bars
        return (fig_width, height)

    if isinstance(exclude_class, str):
        exclude_class = [exclude_class]
    if isinstance(exp_treatment, str):
        exp_treatment = [exp_treatment]
    if isinstance(control_treatments, str):
        control_treatments = [control_treatments]

    # Filter to only include relevant treatments
    adata_filtered = adata[adata.obs[treatment_col].isin(exp_treatment + control_treatments)].copy()

    # Get groupings for region proportions within class
    nuclei_counts = (
        adata_filtered.obs
        .groupby([class_col, region_col])
        .size()
        .reset_index(name='Nuclei_Count')
    )

    nuclei_counts = nuclei_counts[
        (~nuclei_counts[class_col].isin(exclude_class)) &
        (~nuclei_counts[region_col].isna())
    ]

    all_classes = [c for c in adata_filtered.obs[class_col].unique() if c not in exclude_class]
    all_regions = adata_filtered.obs[region_col].unique()
    all_combinations = pd.MultiIndex.from_product(
        [all_classes, all_regions],
        names=[class_col, region_col]
    )

    nuclei_counts = (
        nuclei_counts
        .set_index([class_col, region_col])
        .reindex(all_combinations, fill_value=0)
        .reset_index()
    )

    pivoted = nuclei_counts.pivot(index=class_col, columns=region_col, values='Nuclei_Count').fillna(0)
    pivoted_normalized = pivoted.div(pivoted.sum(axis=1), axis=0).fillna(0)

    region_colors_df = adata.obs[[region_col, region_color_col]].drop_duplicates().set_index(region_col)
    region_colors = (
        region_colors_df[region_color_col]
        .reindex(pivoted.columns)
        .astype(str)
        .replace({'nan': 'gray'})
    )

    x = np.arange(len(pivoted_normalized))
    fig, ax = plt.subplots(figsize=calculate_figsize(len(x), 0.3))
    bottom = np.zeros(len(pivoted_normalized))

    for region in pivoted_normalized.columns:
        ax.bar(
            x,
            pivoted_normalized[region],
            bottom=bottom,
            width=1.0,
            color=region_colors.get(region, 'gray')
        )
        bottom += pivoted_normalized[region].values

    ax.set_ylabel('')
    ax.set_xticks([])
    ax.tick_params(axis='x', bottom=False, labelbottom=False)
    ax.tick_params(axis='y', left=False, labelleft=False)

    for spine in ['top', 'right', 'left', 'bottom']:
        ax.spines[spine].set_visible(False)

    plt.tight_layout()
    plt.savefig('manuscript_5a-2_6a-2.svg', format="svg")
    plt.show()

    legend_elements = [
        Line2D([0], [0], marker='s', color='none', label=region,
               markerfacecolor=color, markeredgecolor='none', markersize=27)
        for region, color in region_colors.items()
    ]

    fig_legend, ax_legend = plt.subplots(figsize=(2.5, len(legend_elements) * 0.1))
    ax_legend.axis('off')

    ax_legend.legend(
        handles=legend_elements,
        loc='center left',
        frameon=False,
        fontsize='small',
        handletextpad=0.5,
        borderpad=0.1
    )

    plt.tight_layout()
    plt.savefig('manuscript_5a-2_6a-2_legend.svg', format='svg', bbox_inches='tight', transparent=True)
    plt.show()

    return pivoted_normalized


# import pandas as pd
# import numpy as np
# import matplotlib.pyplot as plt
# from matplotlib.lines import Line2D

# def region_proportion_class(
#     adata,
#     class_col='class_nameHC0.99',
#     region_col='region_of_interest_name',
#     region_color_col='region_of_interest_color',
#     exclude_class='Unmapped',
#     bar_width=1.0
# ):
#     """
#     Plots a stacked bar chart showing the proportion of nuclei from each brain region,
#     grouped by cell class. The main plot and the legend are saved as separate figures.
#     """

#     def calculate_figsize(n_bars, bar_width=1.0, height=2.5):
#         fig_width = bar_width * n_bars
#         return (fig_width, height)

#     if isinstance(exclude_class, str):
#         exclude_class = [exclude_class]
#     elif exclude_class is None:
#         exclude_class = []

#     nuclei_counts = (
#         adata.obs.groupby([class_col, region_col])
#         .size()
#         .reset_index(name='Nuclei_Count')
#     )

#     nuclei_counts = nuclei_counts[
#         (~nuclei_counts[class_col].isin(exclude_class)) &
#         (~nuclei_counts[region_col].isna())
#     ]

#     all_classes = [c for c in adata.obs[class_col].unique() if c not in exclude_class]
#     all_regions = adata.obs[region_col].unique()
#     all_combinations = pd.MultiIndex.from_product(
#         [all_classes, all_regions],
#         names=[class_col, region_col]
#     )

#     nuclei_counts = (
#         nuclei_counts
#         .set_index([class_col, region_col])
#         .reindex(all_combinations, fill_value=0)
#         .reset_index()
#     )

#     pivoted = nuclei_counts.pivot(index=class_col, columns=region_col, values='Nuclei_Count').fillna(0)
#     pivoted_normalized = pivoted.div(pivoted.sum(axis=1), axis=0).fillna(0)

#     region_colors_df = adata.obs[[region_col, region_color_col]].drop_duplicates().set_index(region_col)
#     region_colors = (
#         region_colors_df[region_color_col]
#         .reindex(pivoted.columns)
#         .astype(str)
#         .replace({'nan': 'gray'})
#     )

#     x = np.arange(len(pivoted_normalized))
#     fig, ax = plt.subplots(figsize=calculate_figsize(len(x), 0.3))
#     bottom = np.zeros(len(pivoted_normalized))

#     for region in pivoted_normalized.columns:
#         ax.bar(
#             x,
#             pivoted_normalized[region],
#             bottom=bottom,
#             width=1.0,
#             color=region_colors.get(region, 'gray')
#         )
#         bottom += pivoted_normalized[region].values

#     ax.set_ylabel('')
#     ax.set_xticks([])
#     ax.tick_params(axis='x', bottom=False, labelbottom=False)
#     ax.tick_params(axis='y', left=False, labelleft=False)

#     for spine in ['top', 'right', 'left', 'bottom']:
#         ax.spines[spine].set_visible(False)

#     plt.tight_layout()
#     plt.savefig('manuscript_3a-2_4a-2.svg', format="svg")
#     plt.show()

#     legend_elements = [
#         Line2D([0], [0], marker='s', color='none', label=region,
#                markerfacecolor=color, markeredgecolor='none', markersize=27)
#         for region, color in region_colors.items()
#     ]

#     fig_legend, ax_legend = plt.subplots(figsize=(2.5, len(legend_elements) * 0.1))
#     ax_legend.axis('off')

#     ax_legend.legend(
#         handles=legend_elements,
#         loc='center left',
#         frameon=False,
#         fontsize='small',
#         handletextpad=0.5,
#         borderpad=0.1
#     )

#     plt.tight_layout()
#     plt.savefig('manuscript_3a-2_4a-2_legend.svg', format='svg', bbox_inches='tight', transparent=True)
#     plt.show()

#     return pivoted_normalized


# Figure 3A-3 & Figure 4A-3: Breakdown of nuclei by treatment across classes


# treatment_colors = {
#         inhib_treat: '#00AFEEF4',
#         stim_treat: '#39B54ABD',
#         'Combined Saline Control': '#9394989E'
#     }

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def calculate_figsize(n_bars, bar_width=1.0, height=2):
    return (n_bars * bar_width, height)

def treatment_proportion_class(
    adata,
    exp_treatment,
    control_treatments,
    class_col='class_nameHC0.99',
    treatment_col='Treatment',
    exp_color='#00AFEEF4',
    cont_color='#9394989E',
    deg_classes=None,
    exclude_class=None,
    bar_width=1.0
):
    """
    Plots the proportion of nuclei by class for exp vs control treatments and saves a separate legend figure.
    """

    if isinstance(exclude_class, (str, int)):
        exclude_class = [exclude_class]
    elif exclude_class is None:
        exclude_class = []

    adata.obs['Treatment_collapsed'] = adata.obs[treatment_col].replace(
        {t: 'Control' for t in control_treatments}
    ).astype(str)

    counts = (
        adata.obs.groupby([class_col, 'Treatment_collapsed'])
        .size()
        .reset_index(name='Nuclei_Count')
    )

    pivoted = counts.pivot(index=class_col, columns='Treatment_collapsed', values='Nuclei_Count').fillna(0)

    for col in [exp_treatment, 'Control']:
        if col not in pivoted.columns:
            pivoted[col] = 0

    totals = pivoted[[exp_treatment, 'Control']].sum()
    pivoted['Exp_Normalized'] = pivoted[exp_treatment] / totals[exp_treatment]
    pivoted['Control_Normalized'] = pivoted['Control'] / totals['Control']

    total_norm = pivoted['Exp_Normalized'] + pivoted['Control_Normalized']
    pivoted['Exp_Proportion'] = pivoted['Exp_Normalized'] / total_norm
    pivoted['Control_Proportion'] = pivoted['Control_Normalized'] / total_norm
    pivoted[['Exp_Proportion', 'Control_Proportion']] = pivoted[['Exp_Proportion', 'Control_Proportion']].fillna(0)

    if exclude_class:
        pivoted = pivoted[~pivoted.index.isin(exclude_class)]

    if deg_classes is not None:
        pivoted = pivoted.loc[pivoted.index.isin(deg_classes)].reindex(deg_classes)

    pivoted = pivoted.sort_index()
    x = np.arange(len(pivoted))

    exp_label = 'RL-LC-Gq-DREADD + JHU37160'
    control_label = 'Control'

    figsize = calculate_figsize(len(pivoted), 0.3)
    fig, ax = plt.subplots(figsize=figsize)
    ax.bar(x, pivoted['Exp_Proportion'], color=exp_color, width=bar_width)
    ax.bar(x, pivoted['Control_Proportion'], bottom=pivoted['Exp_Proportion'], color=cont_color, width=bar_width)

    ax.set_xticks([])
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.tick_params(bottom=False, left=False, labelleft=False)

    for spine in ['top', 'right', 'left', 'bottom']:
        ax.spines[spine].set_visible(False)

    plt.tight_layout()
    plt.savefig("manuscript_5a-3_6a-3.svg", format='svg')
    plt.show()

    fig_legend, ax_legend = plt.subplots(figsize=(2, 1))
    ax_legend.axis('off')

    ax_legend.text(0, 0.6, exp_label, color=exp_color, fontsize='small', va='center')
    ax_legend.text(0, 0.3, control_label, color=cont_color, fontsize='small', va='center')

    plt.tight_layout()
    plt.savefig("manuscript_5a-3_6a-3_legend.svg", format='svg', bbox_inches='tight', transparent=True)
    plt.show()

    return pivoted



# FIGURE 5B (LC HYPERACTIVATION) & FIGURE 6B (LC HYPOACTIVATION): SUMMARY BY TREATMENT ACROSS NEUROTRANSMITTERS

# Figure 5B-1 & 6B-1: DEG summary across neurotransmitters

def deg_neurotransmitter_summary(
    adata,
    exp_treatment,
    control_treatments,
    sample_col='Sample_ID',
    neurotransmitter_col='neurotransmitter',
    treatment_col='Treatment',
    color_col='neurotransmitter_color',
    logfc_threshold=2,
    pval_threshold=0.05,
    bar_width=1.0,
    exclude_neurotransmitter=None
):
    """
    Pseudobulk DEG analysis by neurotransmitter group and barplot of DEG counts.
    """

    if exclude_neurotransmitter is None:
        exclude_neurotransmitter = []
    if isinstance(exclude_neurotransmitter, str):
        exclude_neurotransmitter = [exclude_neurotransmitter]

    adata.obs['sample_neurotransmitter'] = (
        adata.obs[sample_col].astype(str) + "_" +
        adata.obs[neurotransmitter_col].astype(str)
    )

    pseudo_bulk = adata.to_df().groupby(adata.obs['sample_neurotransmitter']).sum()

    metadata = adata.obs[[sample_col, neurotransmitter_col, treatment_col]].copy()
    metadata['sample_neurotransmitter'] = (
        metadata[sample_col].astype(str) + "_" + metadata[neurotransmitter_col].astype(str)
    )
    metadata = metadata.drop_duplicates().set_index('sample_neurotransmitter')
    meta = metadata.loc[pseudo_bulk.index]

    neurotypes = sorted(meta[~meta[neurotransmitter_col].isin(exclude_neurotransmitter)][neurotransmitter_col].dropna().unique())
    deg_counts = []

    for nt in neurotypes:
        nt_samples = meta[meta[neurotransmitter_col] == nt]
        group1 = nt_samples[nt_samples[treatment_col] == exp_treatment].index
        group2 = nt_samples[nt_samples[treatment_col].isin(control_treatments)].index

        if len(group1) < 2 or len(group2) < 2:
            print(f"Skipping {nt} (not enough replicates)")
            deg_counts.append({'neurotransmitter': nt, 'n_DEGs': 0})
            continue

        expr1 = pseudo_bulk.loc[group1]
        expr2 = pseudo_bulk.loc[group2]

        pvals = []
        logfc = []

        for gene in pseudo_bulk.columns:
            x = expr1[gene]
            y = expr2[gene]
            stat, pval = ttest_ind(x, y, equal_var=False)
            pvals.append(pval)
            logfc.append(np.log2((x.mean() + 1e-6) / (y.mean() + 1e-6)))

        volcano_df = pd.DataFrame({
            'gene': pseudo_bulk.columns,
            'logFC': logfc,
            'pval': pvals
        })

        volcano_df['significant'] = (
            (np.abs(volcano_df['logFC']) > logfc_threshold) &
            (volcano_df['pval'] < pval_threshold)
        )

        deg_counts.append({
            'neurotransmitter': nt,
            'n_DEGs': volcano_df['significant'].sum()
        })

    deg_df = pd.DataFrame(deg_counts)

    color_map = (
        adata.obs[[neurotransmitter_col, color_col]]
        .drop_duplicates()
        .set_index(neurotransmitter_col)[color_col]
        .astype(str)
        .to_dict()
    )
    deg_df['color'] = deg_df['neurotransmitter'].map(color_map).fillna('gray')

    deg_df = deg_df.sort_values('neurotransmitter', ascending=True)

    x = np.arange(len(deg_df))
    fig, ax = plt.subplots(figsize=(3.25, 2.5))
    ax.bar(x, deg_df['n_DEGs'], color=deg_df['color'], width=1.0)

    ax.set_ylabel('')
    ax.set_xticks([])
    ax.tick_params(bottom=False)

    for spine in ['top', 'right', 'bottom']:
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    fig.savefig("manuscript_5b-1_6b-1.svg", format="svg")
    plt.show()

    return deg_df



# Figure 5B-2 & 6B-2: Breakdown of nuclei by major brain region across neurotransmitters

def region_proportion_neurotransmitter(
    adata,
    exp_treatment,
    control_treatments,
    neurotransmitter_col='neurotransmitter',
    treatment_col='Treatment',
    region_col='region_of_interest_name',
    region_color_col='region_of_interest_color',
    bar_width=1.0,
    exclude_neurotransmitter=None
):
    """
    Plots the proportion of brain regions per neurotransmitter as a stacked bar chart,
    restricted to only nuclei in exp_treatment or control_treatments groups.
    """

    if isinstance(exp_treatment, str):
        exp_treatment = [exp_treatment]
    if isinstance(control_treatments, str):
        control_treatments = [control_treatments]
    if exclude_neurotransmitter is None:
        exclude_neurotransmitter = []
    if isinstance(exclude_neurotransmitter, str):
        exclude_neurotransmitter = [exclude_neurotransmitter]

    # Filter to relevant treatment groups
    adata_filtered = adata[adata.obs[treatment_col].isin(exp_treatment + control_treatments)].copy()

    # Exclude specified neurotransmitters
    adata_filtered = adata_filtered[~adata_filtered.obs[neurotransmitter_col].isin(exclude_neurotransmitter)]

    # Group and count nuclei
    nuclei_counts = (
        adata_filtered.obs.groupby([neurotransmitter_col, region_col])
        .size()
        .reset_index(name='Nuclei_Count')
    )

    nuclei_counts = nuclei_counts[
        ~nuclei_counts[region_col].isna() & ~nuclei_counts[neurotransmitter_col].isna()
    ]

    all_nts = adata_filtered.obs[neurotransmitter_col].dropna().unique()
    all_regions = adata_filtered.obs[region_col].dropna().unique()
    all_combinations = pd.MultiIndex.from_product(
        [all_nts, all_regions],
        names=[neurotransmitter_col, region_col]
    )

    nuclei_counts = (
        nuclei_counts
        .set_index([neurotransmitter_col, region_col])
        .reindex(all_combinations, fill_value=0)
        .reset_index()
    )

    pivoted = nuclei_counts.pivot(
        index=neurotransmitter_col, columns=region_col, values='Nuclei_Count'
    ).fillna(0)
    pivoted_normalized = pivoted.div(pivoted.sum(axis=1), axis=0).fillna(0)

    region_colors_df = (
        adata.obs[[region_col, region_color_col]]
        .drop_duplicates()
        .set_index(region_col)
    )

    region_colors = (
        region_colors_df[region_color_col]
        .astype(str)
        .reindex(pivoted.columns)
        .fillna('gray')
    )

    x = np.arange(len(pivoted_normalized))
    fig_width, fig_height = calculate_figsize(len(x), bar_width=bar_width, height=2)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    bottom_values = np.zeros(len(pivoted_normalized))

    for region in pivoted_normalized.columns:
        ax.bar(
            x,
            pivoted_normalized[region],
            bottom=bottom_values,
            width=1.0,
            color=region_colors.get(region, 'gray')
        )
        bottom_values += pivoted_normalized[region].values

    ax.set_ylabel('')
    ax.set_xticks([])
    ax.tick_params(axis='x', bottom=False, labelbottom=False)
    ax.tick_params(axis='y', left=False, labelleft=False)

    for spine in ['top', 'right', 'left', 'bottom']:
        ax.spines[spine].set_visible(False)

    plt.tight_layout()
    fig.savefig("manuscript_5b-2_6b-2.svg", format='svg')
    plt.show()

    # === Create legend as a separate figure ===
    legend_elements = [
        Line2D([0], [0], marker='s', color='none', label=region,
               markerfacecolor=color, markeredgecolor='none', markersize=27)
        for region, color in region_colors.items()
    ]

    fig_legend, ax_legend = plt.subplots(figsize=(3, 2.5))
    ax_legend.axis('off')
    ax_legend.legend(
        handles=legend_elements,
        loc='center left',
        frameon=False,
        fontsize='small',
        handletextpad=0.5,
        borderpad=0.1
    )

    plt.tight_layout()
    fig_legend.savefig('manuscript_5b-2_6b-2_legend.svg', format='svg', bbox_inches='tight', transparent=True)
    plt.show()

    return pivoted_normalized

# Figure 5B-3 & 6B-3: Breakdown of nuclei by treatment across neurotransmitters

# treatment_colors = {
#         inhib_treat: '#00AFEEF4',
#         stim_treat: '#39B54ABD',
#         'Combined Saline Control': '#9394989E'
#     }

def treatment_proportion_neurotransmitter(
    adata,
    exp_treatment,
    control_treatments,
    neurotransmitter_col='neurotransmitter',
    treatment_col='Treatment',
    exp_color='#00AFEEF4',
    cont_color='gray',
    bar_width=1.0,
    exclude_neurotransmitter=None
):
    """
    Plots the proportion of nuclei from experimental vs control groups per neurotransmitter.
    """

    if exclude_neurotransmitter is None:
        exclude_neurotransmitter = []
    if isinstance(exclude_neurotransmitter, str):
        exclude_neurotransmitter = [exclude_neurotransmitter]

    # Filter out excluded neurotransmitters
    adata_filtered = adata[~adata.obs[neurotransmitter_col].isin(exclude_neurotransmitter)].copy()

    counts = (
        adata_filtered.obs.groupby([neurotransmitter_col, treatment_col])
        .size()
        .reset_index(name='Nuclei_Count')
    )

    pivoted = counts.pivot(index=neurotransmitter_col, columns=treatment_col, values='Nuclei_Count').fillna(0)

    pivoted['Exp'] = pivoted.get(exp_treatment, 0)
    pivoted['Control'] = pivoted[control_treatments].sum(axis=1)

    total_exp = pivoted['Exp'].sum()
    total_control = pivoted['Control'].sum()

    pivoted['Exp_Normalized'] = pivoted['Exp'] / total_exp
    pivoted['Control_Normalized'] = pivoted['Control'] / total_control

    total = pivoted['Exp_Normalized'] + pivoted['Control_Normalized']
    pivoted['Exp_proportion'] = pivoted['Exp_Normalized'] / total
    pivoted['Control_proportion'] = pivoted['Control_Normalized'] / total

    pivoted[['Exp_proportion', 'Control_proportion']] = pivoted[
        ['Exp_proportion', 'Control_proportion']
    ].fillna(0)

    pivoted = pivoted.sort_index()
    x = np.arange(len(pivoted))

    fig, ax = plt.subplots(figsize=(3, 1))
    ax.bar(x, pivoted['Exp_proportion'], color=exp_color, width=bar_width)
    ax.bar(x, pivoted['Control_proportion'], bottom=pivoted['Exp_proportion'], color=cont_color, width=bar_width)

    ax.set_xticks([])
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.tick_params(bottom=False, left=False, labelleft=False)

    for spine in ['top', 'right', 'left', 'bottom']:
        ax.spines[spine].set_visible(False)

    plt.tight_layout()
    plt.savefig("manuscript_5b-3_6b-3.svg", format="svg")
    plt.show()

    # Separate legend
    fig_legend, ax_legend = plt.subplots(figsize=(2, 1))
    ax_legend.axis('off')
    ax_legend.text(0, 1.6, 'RL-LC-Gi-DREADD + JHU37160', color=exp_color, fontsize='small', va='center')
    ax_legend.text(0, 0.3, 'Controls', color=cont_color, fontsize='small', va='center')

    plt.tight_layout()
    fig_legend.savefig("manuscript_5b-3_6b-3_legend.svg", format='svg', bbox_inches='tight', transparent=True)
    plt.show()

    return pivoted


# # FIGURE x (STIMULATION) & FIGURE x (INHIBITION): GLOBAL PSEUDO BULK DEG BY TREATMENT

# import numpy as np
# import pandas as pd
# import seaborn as sns
# import matplotlib.pyplot as plt
# from scipy.stats import ttest_ind
# from adjustText import adjust_text

# def global_pseudo_bulk_deg(
#     adata,
#     exp_treatment,
#     control_treatments,
#     logfc_threshold=2,
#     pval_threshold=0.05,
#     sample_col='Sample_ID',
#     treatment_col='Treatment',
#     n_genes_p=5,
#     n_genes_lfchange=5
# ):
#     """
#     Performs pseudobulk differential expression between experimental and control treatments
#     and plots a volcano plot with top gene callouts.

#     Parameters:
#     - adata: AnnData object (assumes raw counts in .X and treatment/sample metadata in .obs)
#     - exp_treatment: label of the experimental treatment group
#     - control_treatments: list of control treatment labels
#     - logfc_threshold: absolute log2 fold change threshold for significance
#     - pval_threshold: p-value threshold for significance
#     - sample_col: name of obs column containing sample IDs
#     - treatment_col: name of obs column containing treatment labels
#     - n_genes_p: number of top genes to annotate by p-value
#     - n_genes_lfchange: number of top genes to annotate by absolute log2 fold change
#     """

#     pseudo_bulk = adata.to_df().groupby(adata.obs[sample_col]).sum()
#     metadata = adata.obs[[sample_col, treatment_col]].drop_duplicates().set_index(sample_col)
#     meta = metadata.loc[pseudo_bulk.index]

#     group1 = meta[meta[treatment_col] == exp_treatment].index
#     group2 = meta[meta[treatment_col].isin(control_treatments)].index

#     print(f"Samples in treatment: {len(group1)}")
#     print(f"Samples in control: {len(group2)}")

#     expr1 = pseudo_bulk.loc[group1]
#     expr2 = pseudo_bulk.loc[group2]

#     pvals, logfc = [], []
#     for gene in pseudo_bulk.columns:
#         x, y = expr1[gene], expr2[gene]
#         stat, pval = ttest_ind(x, y, equal_var=False)
#         pvals.append(pval)
#         logfc.append(np.log2((x.mean() + 1e-6) / (y.mean() + 1e-6)))

#     volcano_df = pd.DataFrame({
#         'gene': pseudo_bulk.columns,
#         'logFC': logfc,
#         'pval': pvals,
#         '-log10(pval)': -np.log10(pvals),
#         'significant': (np.abs(logfc) > logfc_threshold) & (np.array(pvals) < pval_threshold)
#     })

#     plt.figure(figsize=(5, 5))
#     ax = sns.scatterplot(
#         data=volcano_df,
#         x='logFC',
#         y='-log10(pval)',
#         hue='significant',
#         palette={True: 'red', False: 'gray'},
#         s=10,
#         edgecolor=None,
#         legend=False
#     )

#     # Add threshold lines
#     plt.axvline(x=logfc_threshold, linestyle='--', color='black')
#     plt.axvline(x=-logfc_threshold, linestyle='--', color='black')
#     plt.axhline(y=-np.log10(pval_threshold), linestyle='--', color='black')

#     # Only consider significant genes for labeling
#     sig_volcano_df = volcano_df[volcano_df['significant']]

#     # Label top genes by p-value and absolute logFC within significant genes
#     top_p = sig_volcano_df.nsmallest(n_genes_p, 'pval')
#     top_lfc = sig_volcano_df.loc[sig_volcano_df['logFC'].abs().sort_values(ascending=False).index].drop_duplicates('gene').head(n_genes_lfchange)
#     labeled_genes = pd.concat([top_p, top_lfc]).drop_duplicates('gene')

#     texts = []
#     for _, row in labeled_genes.iterrows():
#         texts.append(
#             ax.text(
#                 row['logFC'],
#                 row['-log10(pval)'],
#                 row['gene'],
#                 fontsize=8,
#                 ha='right' if row['logFC'] < 0 else 'left',
#                 va='bottom'
#             )
#         )

#     adjust_text(texts, 
#                 expand_points=(1.2, 1.4), 
#                 expand_text=(1.2, 1.4),
#                 arrowprops=dict(arrowstyle='-', lw=0.5, color='black'))

#     plt.title(f"Global DEG: {exp_treatment} vs Controls")
#     plt.xlabel("log2 Fold Change")
#     plt.ylabel("-log10 p-value")
#     plt.tight_layout()
#     plt.savefig("manuscript_3c_4c.svg", format="svg")
#     plt.show()

#     return volcano_df

# ### ----- FIGURE x: PSEUDO BULK GENE EXPRESSION ----- ###

# # FIGURE x: PSEUDO BULK DEG BY TREATMENT ACROSS CLASSES

# from scipy.stats import ttest_ind
# from statsmodels.stats.multitest import multipletests
# import numpy as np
# import pandas as pd

# def pseudo_bulk_deg_class_summary(
#     adata,
#     exp_treatment,
#     control_treatments,
#     sample_col='Sample_ID',
#     class_col='class_nameHC0.99',
#     treatment_col='Treatment',
#     logfc_threshold=2,
#     pval_threshold=0.05,
#     selected_classes=None
# ):
#     adata.obs['sample_class'] = adata.obs[sample_col].astype(str) + "_" + adata.obs[class_col].astype(str)
#     pseudo_bulk = adata.to_df().groupby(adata.obs['sample_class']).sum()

#     metadata = adata.obs[[sample_col, class_col, treatment_col]].copy()
#     metadata['sample_class'] = metadata[sample_col].astype(str) + "_" + metadata[class_col].astype(str)
#     metadata = metadata.drop_duplicates().set_index('sample_class')
#     meta = metadata.loc[pseudo_bulk.index]

#     all_classes = meta[class_col].unique()
#     classes = [cls for cls in all_classes if selected_classes is None or cls in selected_classes]

#     summary = []

#     for cls in classes:
#         class_samples = meta[meta[class_col] == cls]
#         group1 = class_samples[class_samples[treatment_col] == exp_treatment].index
#         group2 = class_samples[class_samples[treatment_col].isin(control_treatments)].index

#         if len(group1) < 2:
#             summary.append({class_col: cls, 'DEG_count': 0, 'status': 'Not enough samples in exp group'})
#             continue
#         if len(group2) < 2:
#             summary.append({class_col: cls, 'DEG_count': 0, 'status': 'Not enough samples in control group'})
#             continue

#         expr1 = pseudo_bulk.loc[group1]
#         expr2 = pseudo_bulk.loc[group2]

#         pvals = []
#         logfc = []

#         for gene in pseudo_bulk.columns:
#             x = expr1[gene]
#             y = expr2[gene]
#             stat, pval = ttest_ind(x, y, equal_var=False)
#             pvals.append(pval)
#             logfc.append(np.log2((x.mean() + 1e-6) / (y.mean() + 1e-6)))

#         pval_adj = multipletests(pvals, method='fdr_bh')[1]
#         significant = (np.abs(logfc) > logfc_threshold) & (pval_adj < pval_threshold)

#         summary.append({
#             class_col: cls,
#             'DEG_count': np.sum(significant),
#             'status': 'Processed successfully'
#         })

#     return pd.DataFrame(summary).sort_values(class_col)



# # FIGURE x: PSEUDO BULK DEG BY TREATMENT ACROSS NEUROTRANSMITTERS

# def pseudo_bulk_deg_neurotransmitter(
#     adata,
#     exp_treatment,
#     control_treatments,
#     sample_col='Sample_ID',
#     neurotransmitter_col='neurotransmitter',
#     treatment_col='Treatment',
#     logfc_threshold=2,
#     pval_threshold=0.05,
#     selected_neurotransmitters=None
# ):
#     """
#     Performs pseudobulk DEG grouped by neurotransmitter class and plots volcano plots.

#     Parameters:
#     - adata: AnnData object
#     - exp_treatment: name of experimental treatment group
#     - control_treatments: list of control treatment names
#     - sample_col: column in .obs with sample IDs
#     - neurotransmitter_col: column in .obs with neurotransmitter class
#     - treatment_col: column in .obs with treatment condition
#     - logfc_threshold: threshold for log2 fold change significance
#     - pval_threshold: threshold for p-value significance
#     - selected_neurotransmitters: optional list of neurotransmitters to include in plots
#     """

#     adata.obs['sample_neurotransmitter'] = (
#         adata.obs[sample_col].astype(str) + "_" +
#         adata.obs[neurotransmitter_col].astype(str)
#     )

#     pseudo_bulk = adata.to_df().groupby(adata.obs['sample_neurotransmitter']).sum()

#     metadata = adata.obs[[sample_col, neurotransmitter_col, treatment_col]].copy()
#     metadata['sample_neurotransmitter'] = (
#         metadata[sample_col].astype(str) + "_" + metadata[neurotransmitter_col].astype(str)
#     )
#     metadata = metadata.drop_duplicates().set_index('sample_neurotransmitter')
#     meta = metadata.loc[pseudo_bulk.index]

#     # Filter neurotransmitters to include only selected ones if specified
#     all_neurotypes = meta[neurotransmitter_col].unique()
#     neurotypes = [nt for nt in all_neurotypes if selected_neurotransmitters is None or nt in selected_neurotransmitters]

#     n_rows = int(np.ceil(len(neurotypes) / 3))
#     fig, axes = plt.subplots(n_rows, 3, figsize=(18, 5 * n_rows))
#     axes = axes.flatten()

#     for i, nt in enumerate(neurotypes):
#         nt_samples = meta[meta[neurotransmitter_col] == nt]
#         group1 = nt_samples[nt_samples[treatment_col] == exp_treatment].index
#         group2 = nt_samples[nt_samples[treatment_col].isin(control_treatments)].index

#         if len(group1) < 2 or len(group2) < 2:
#             print(f"Skipping {nt} (not enough samples)")
#             continue

#         expr1 = pseudo_bulk.loc[group1]
#         expr2 = pseudo_bulk.loc[group2]

#         pvals = []
#         logfc = []

#         for gene in pseudo_bulk.columns:
#             x = expr1[gene]
#             y = expr2[gene]
#             stat, pval = ttest_ind(x, y, equal_var=False)
#             pvals.append(pval)
#             logfc.append(np.log2((x.mean() + 1e-6) / (y.mean() + 1e-6)))

#         volcano_df = pd.DataFrame({
#             'gene': pseudo_bulk.columns,
#             'logFC': logfc,
#             'pval': pvals,
#             '-log10(pval)': -np.log10(pvals),
#             'significant': (np.abs(logfc) > logfc_threshold) & (np.array(pvals) < pval_threshold)
#         })

#         ax = axes[i]
#         sns.scatterplot(
#             data=volcano_df,
#             x='logFC',
#             y='-log10(pval)',
#             hue='significant',
#             palette={True: 'red', False: 'gray'},
#             ax=ax,
#             s=10,
#             edgecolor=None,
#             legend=False
#         )

#         ax.axvline(x=logfc_threshold, linestyle='--', color='black')
#         ax.axvline(x=-logfc_threshold, linestyle='--', color='black')
#         ax.axhline(y=-np.log10(pval_threshold), linestyle='--', color='black')

#         ax.set_title(nt)
#         ax.set_xlabel("log2 Fold Change")
#         ax.set_ylabel("-log10 p-value")

#     for j in range(i + 1, len(axes)):
#         fig.delaxes(axes[j])

#     plt.tight_layout()
#     plt.savefig("manuscript_5b.svg", format="svg")
#     plt.show()

#     return meta[[sample_col, neurotransmitter_col, treatment_col]]

# # FIGURE 6B: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION ACROSS BRAIN REGIONS

# import matplotlib.pyplot as plt
# import matplotlib.ticker as ticker
# import seaborn as sns
# import pandas as pd
# import numpy as np

# def gene_expression_region(adata, gene_names, selected_regions):
#     """
#     Generates violin plots of gene expression for multiple genes across specified brain regions,
#     with jittered data points overlaid. The violins share the x-axis but have separate y-axes.
#     Violin colors are mapped to region-specific colors from adata.obs['region_of_interest_color'].
    
#     Parameters:
#     - adata (AnnData): The single-cell RNA-seq data.
#     - gene_names (list): List of genes to plot.
#     - selected_regions (list): List of brain region acronyms to include in the plot.
#     """
    
#     fig, axes = plt.subplots(len(gene_names), 1, figsize=(24, 2 * len(gene_names)), sharex=True)

#     if not isinstance(gene_names, list):
#         raise ValueError("gene_names must be a list of gene names.")
    
#     if 'region_of_interest_acronym' not in adata.obs.columns or 'region_of_interest_color' not in adata.obs.columns:
#         raise ValueError("adata.obs must contain 'region_of_interest_acronym' and 'region_of_interest_color' columns.")
    
#     # Build region-to-color mapping
#     region_color_df = adata.obs[['region_of_interest_acronym', 'region_of_interest_color']].drop_duplicates()
#     region_to_color = dict(zip(region_color_df['region_of_interest_acronym'], region_color_df['region_of_interest_color']))
    
#     # Palette for selected regions
#     palette = {region: region_to_color.get(region, '#333333') for region in selected_regions}
    
#     for i, gene_name in enumerate(gene_names):
#         if gene_name not in adata.var_names:
#             raise ValueError(f"Gene '{gene_name}' not found in the dataset.")
        
#         # Extract gene expression
#         gene_expression = adata[:, gene_name].X
#         if isinstance(gene_expression, np.ndarray):
#             gene_expression = gene_expression.flatten()
#         else:
#             gene_expression = gene_expression.toarray().flatten()
        
#         plot_data = pd.DataFrame({
#             "Gene_Expression": gene_expression,
#             "Region": adata.obs["region_of_interest_acronym"].values
#         })
        
#         plot_data = plot_data[(plot_data["Region"].isin(selected_regions)) & (plot_data["Gene_Expression"] > 0)]
        
#         region_counts = plot_data["Region"].value_counts()
#         min_count = region_counts.min() if not region_counts.empty else 1
#         widths = region_counts / min_count  # Currently unused, can be used for width scaling if desired
        
#         ax = axes[i] if len(gene_names) > 1 else axes
#         sns.violinplot(
#             x="Region", y="Gene_Expression", data=plot_data,
#             order=selected_regions, inner=None, common_norm=True,
#             density_norm="width", bw_adjust=1, palette=palette, ax=ax
#         )
#         sns.stripplot(
#             x="Region", y="Gene_Expression", data=plot_data,
#             order=selected_regions, color="black", size=0,
#             jitter=True, alpha=0.6, ax=ax
#         )
        
#         ax.set_ylabel(f"{gene_name}")
#         ax.tick_params(axis='x', labelbottom=(i == len(gene_names) - 1))
#         ax.set_ylim(0, 3)
#         ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=2))
    
#     plt.xticks(rotation=45, ha='right')
#     plt.tight_layout()
#     plt.savefig("manuscript_5b.svg", format="svg")
#     plt.show()

# # FIGURE 6C: BULK ADRENERGIC RECEPTOR SUBTYPE EXPRESSION ACROSS NEUROTRANSMITTERS

# import matplotlib.pyplot as plt
# import matplotlib.ticker as ticker
# import seaborn as sns
# import pandas as pd
# import numpy as np

# def gene_expression_neurotransmitter(adata, gene_names, selected_neurotransmitters):
#     """
#     Generates violin plots of gene expression for multiple genes across specified neurotransmitters,
#     with jittered data points overlaid. The violins share the x-axis but have separate y-axes.
#     Violin colors are mapped to neurotransmitter-specific colors from adata.obs['neurotransmitter_color'].
    
#     Parameters:
#     - adata (AnnData): The single-cell RNA-seq data.
#     - gene_names (list): List of genes to plot.
#     - selected_neurotransmitters (list): List of neurotransmitter names to include in the plot.
#     """
    
#     fig, axes = plt.subplots(len(gene_names), 1, figsize=(12, 2 * len(gene_names)), sharex=True)

#     if not isinstance(gene_names, list):
#         raise ValueError("gene_names must be a list of gene names.")
    
#     # Check if required metadata columns exist
#     if 'neurotransmitter' not in adata.obs.columns or 'neurotransmitter_color' not in adata.obs.columns:
#         raise ValueError("adata.obs must contain 'neurotransmitter' and 'neurotransmitter_color' columns.")
    
#     # Build neurotransmitter-to-color mapping
#     nt_color_df = adata.obs[['neurotransmitter', 'neurotransmitter_color']].drop_duplicates()
#     nt_to_color = dict(zip(nt_color_df['neurotransmitter'], nt_color_df['neurotransmitter_color']))
    
#     # Palette for selected neurotransmitters
#     palette = {nt: nt_to_color.get(nt, '#333333') for nt in selected_neurotransmitters}
    
#     for i, gene_name in enumerate(gene_names):
#         if gene_name not in adata.var_names:
#             raise ValueError(f"Gene '{gene_name}' not found in the dataset.")
        
#         gene_expression = adata[:, gene_name].X
#         if isinstance(gene_expression, np.ndarray):
#             gene_expression = gene_expression.flatten()
#         else:
#             gene_expression = gene_expression.toarray().flatten()
        
#         plot_data = pd.DataFrame({
#             "Gene_Expression": gene_expression,
#             "Neurotransmitter": adata.obs["neurotransmitter"].values
#         })
        
#         plot_data = plot_data[
#             (plot_data["Neurotransmitter"].isin(selected_neurotransmitters)) &
#             (plot_data["Gene_Expression"] > 0)
#         ]
        
#         nt_counts = plot_data["Neurotransmitter"].value_counts()
#         min_count = nt_counts.min() if not nt_counts.empty else 1
#         widths = nt_counts / min_count  # Currently unused
        
#         ax = axes[i] if len(gene_names) > 1 else axes
#         sns.violinplot(
#             x="Neurotransmitter", y="Gene_Expression", data=plot_data,
#             order=selected_neurotransmitters, inner=None, common_norm=True,
#             density_norm="width", bw_adjust=1, palette=palette, ax=ax
#         )
#         sns.stripplot(
#             x="Neurotransmitter", y="Gene_Expression", data=plot_data,
#             order=selected_neurotransmitters, color="black", size=0,
#             jitter=True, alpha=0.6, ax=ax
#         )
        
#         ax.set_ylabel(f"{gene_name}")
#         ax.tick_params(axis='x', labelbottom=(i == len(gene_names) - 1))
#         ax.set_ylim(0, 3)
#         ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=2))
    
#     plt.xticks(rotation=45, ha='right')
#     plt.tight_layout()
#     plt.savefig("manuscript_5c.svg", format="svg")
#     plt.show()


### ----- FIGURE 7: GENE SET ENRICHMENT ANALYSIS ----- ###

# FIGURE 7A: SUMMARY OF GENE ONTOLOGY BY TREATMENT ACROSS CLASSES

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from collections import defaultdict
from scipy.stats import zscore
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
from goatools.obo_parser import GODag
import scanpy as sc
from sklearn.metrics import pairwise_distances

def go_heatmap_clustered(
    adata,
    vmin,
    vmax,
    obo_path,
    gmt_path,
    n_go_terms,
    exp_treatment,
    control_treatments,
    hide_go_terms=False
):
    def normalize_msigdb_id(gene_set_id, obodag):
        if gene_set_id.startswith("GOBP_"):
            name = gene_set_id[5:].lower().replace("_", "_")
            name_to_go = {
                term.name.lower().replace(' ', '_'): go_id
                for go_id, term in obodag.items()
                if term.namespace == 'biological_process'
            }
            return name_to_go.get(name, gene_set_id)
        return gene_set_id

    def load_gmt(filepath, adata_genes, obodag):
        gmt_dict = {}
        adata_genes = set(g.upper() for g in adata_genes)
        with open(filepath, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) < 3:
                    continue
                raw_id = parts[0].strip().upper()
                mapped_id = normalize_msigdb_id(raw_id, obodag)
                genes = [g.upper() for g in parts[2:] if g.upper() in adata_genes]
                if genes:
                    gmt_dict[mapped_id] = genes
        return gmt_dict

    adata.X = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    obodag = GODag(obo_path)
    go_to_genes = load_gmt(gmt_path, adata.var_names, obodag)
    print(f"✅ Loaded {len(go_to_genes)} gene sets from GMT with overlapping genes")
    if len(go_to_genes) == 0:
        raise ValueError("No gene sets in GMT matched any genes in your dataset.")

    adata.obs['class_name'] = adata.obs['class_name'].astype(str)
    adata.obs['Treatment'] = adata.obs['Treatment'].astype(str)

    exp_cells = adata.obs['Treatment'] == exp_treatment
    ctrl_cells = adata.obs['Treatment'].isin(control_treatments)
    nt_names = sorted(set(adata.obs['class_name']))

    mean_expr_by_nt_exp = {}
    mean_expr_by_nt_ctrl = {}
    for nt_name in nt_names:
        nt_mask = adata.obs['class_name'] == nt_name
        exp_mask = exp_cells & nt_mask
        ctrl_mask = ctrl_cells & nt_mask

        if exp_mask.sum() > 0:
            mean_expr_by_nt_exp[nt_name] = np.asarray(adata[exp_mask].X.mean(axis=0)).flatten()
        if ctrl_mask.sum() > 0:
            mean_expr_by_nt_ctrl[nt_name] = np.asarray(adata[ctrl_mask].X.mean(axis=0)).flatten()

    mean_exp = pd.DataFrame(mean_expr_by_nt_exp, index=[g.upper() for g in adata.var_names])
    mean_ctrl = pd.DataFrame(mean_expr_by_nt_ctrl, index=[g.upper() for g in adata.var_names])

    go_term_matrix = pd.DataFrame(index=go_to_genes.keys(), columns=mean_exp.columns)
    for go_term, genes in go_to_genes.items():
        valid_genes = [g for g in genes if g in mean_exp.index and g in mean_ctrl.index]
        if valid_genes:
            go_term_matrix.loc[go_term] = mean_exp.loc[valid_genes].mean(axis=0) - mean_ctrl.loc[valid_genes].mean(axis=0)

    go_term_matrix = go_term_matrix.dropna().astype(float)
    go_term_matrix_z = go_term_matrix.apply(zscore, axis=1).transpose()

    var_series = go_term_matrix_z.var().sort_values(ascending=False)
    top_go_terms = var_series.head(min(n_go_terms, len(var_series))).index.tolist()
    go_term_matrix_z = go_term_matrix_z[top_go_terms]

    go_terms_subset = top_go_terms
    gene_sets = [set(go_to_genes[term]) for term in go_terms_subset if term in go_to_genes]
    gene_universe = sorted(set().union(*gene_sets))
    if not gene_sets or not gene_universe:
        raise ValueError("No gene sets contained genes from your dataset.")

    bin_matrix = np.zeros((len(gene_sets), len(gene_universe)), dtype=int)
    for i, gene_set in enumerate(gene_sets):
        bin_matrix[i] = [1 if g in gene_set else 0 for g in gene_universe]

    if bin_matrix.shape[0] == 0 or bin_matrix.shape[1] == 0:
        raise ValueError("Gene set matrix is empty; likely no overlap with dataset genes.")

    jaccard_dist = pairwise_distances(bin_matrix, metric='jaccard')
    link = linkage(squareform(jaccard_dist), method='average')
    ordered_go_terms = [go_terms_subset[i] for i in leaves_list(link)]

    go_term_matrix_z = go_term_matrix_z[ordered_go_terms]

    x_labels = go_term_matrix_z.columns.tolist()
    label_to_x = {label: idx for idx, label in enumerate(x_labels)}

    plt.figure(figsize=(64, 16))
    ax = sns.heatmap(
        go_term_matrix_z,
        cmap='RdBu_r',
        center=0,
        vmin=vmin,
        vmax=vmax,
        xticklabels=not hide_go_terms
    )

    ddata = dendrogram(link, labels=ordered_go_terms, no_plot=True)
    bracket_y = -2
    height_factor = 1

    for icoord, dcoord in zip(ddata['icoord'], ddata['dcoord']):
        x = [label_to_x[ordered_go_terms[int((pt - 5) / 10)]] for pt in icoord]
        y = [bracket_y - height_factor * d for d in dcoord]
        ax.plot(x, y, color='black', linewidth=1.5, clip_on=False)

    ax.set_ylim(ax.get_ylim()[0] - 2, ax.get_ylim()[1] + 3)
    ax.figure.subplots_adjust(top=0.85)
    if not hide_go_terms:
        ax.set_xticklabels(ax.get_xticklabels(), rotation=60, ha='right')
    else:
        ax.set_xticks([])

    plt.ylabel("")
    plt.xlabel("Gene Set (clustered by gene set overlap)")
    plt.title("Z-scored GO Activity (EXP vs CTRL, Per Neurotransmitter)")
    plt.tight_layout()
    plt.savefig("manuscript_s4.svg", format="svg")
    plt.show()

    return go_term_matrix_z.shape[0]

# FIGURE 7B: CLASS-SPECIFIC GENE ONTOLOGY

import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import zscore
from goatools.obo_parser import GODag
from functools import lru_cache
import re
import os

def go_class(
    adata,
    class_name,
    exp_treatment,
    control_treatments,
    n_terms,
    gmt_path,
    obo_path,
    bubble_scalar=5,
    class_col="class_name"
):
    @lru_cache(maxsize=1000)
    def fetch_go_description(go_id):
        if not go_id.startswith("GO:"):
            return go_id
        try:
            q = requests.get(f"https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{go_id}", timeout=2)
            if q.ok:
                return q.json()["results"][0]["name"]
        except Exception:
            pass
        try:
            ols_id = go_id.replace(":", "_")
            o = requests.get(f"https://www.ebi.ac.uk/ols/api/ontologies/go/terms/http%253A%252F%252Fpurl.obolibrary.org%252Fobo%252F{ols_id}", timeout=2)
            if o.ok:
                parsed = o.json()
                return parsed.get("label", parsed.get("short_form", go_id))
        except Exception:
            pass
        try:
            go_num = go_id.split(":")[1]
            r = requests.get(f"https://api.geneontology.org/api/ontology/term/GO%3A{go_num}", timeout=2)
            if r.ok:
                return r.json().get("label", go_id)
        except Exception:
            pass
        return go_id

    def normalize_msigdb_id(gene_set_id, obodag):
        if gene_set_id.startswith("GOBP_"):
            name = gene_set_id[5:].lower().replace("_", "_")
            name_to_go = {
                term.name.lower().replace(' ', '_'): go_id
                for go_id, term in obodag.items()
                if term.namespace == 'biological_process'
            }
            return name_to_go.get(name, gene_set_id)
        return gene_set_id

    def load_gmt(filepath, adata_genes, obodag):
        gmt_dict = {}
        adata_genes = set(g.upper() for g in adata_genes)
        with open(filepath, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) < 3:
                    continue
                raw_id = parts[0].strip().upper()
                mapped_id = normalize_msigdb_id(raw_id, obodag)
                genes = [g.upper() for g in parts[2:] if g.upper() in adata_genes]
                if genes:
                    gmt_dict[mapped_id] = genes
        return gmt_dict

    def sanitize_filename(name):
        return re.sub(r'[^\w\-_.]', '_', name)

    # === Handle single or multi-class input ===
    if isinstance(class_name, str):
        class_name = [s.strip() for s in class_name.split(',')]
    elif not isinstance(class_name, list):
        raise ValueError("class_name must be a string or list of strings.")

    adata.obs[class_col] = adata.obs[class_col].astype(str)
    adata.obs['Treatment'] = adata.obs['Treatment'].astype(str)

    obodag = GODag(obo_path)
    go_to_genes = load_gmt(gmt_path, adata.var_names, obodag)
    if len(go_to_genes) == 0:
        raise ValueError("No gene sets in GMT matched any genes in your dataset.")

    results_dict = {}

    for cname in class_name:
        print(f"\n🧠 Processing class: {cname}")

        exp_cells = (adata.obs['Treatment'] == exp_treatment) & (adata.obs[class_col] == cname)
        ctrl_cells = adata.obs['Treatment'].isin(control_treatments) & (adata.obs[class_col] == cname)

        n_exp = exp_cells.sum()
        n_ctrl = ctrl_cells.sum()

        if n_exp == 0 or n_ctrl == 0:
            print(f"⚠️ Skipping '{cname}' due to lack of cells (exp: {n_exp}, ctrl: {n_ctrl})")
            continue

        results_dict[cname] = (n_exp, n_ctrl)

        print(f"🔬 Experimental nuclei: {n_exp}")
        print(f"🔬 Control nuclei: {n_ctrl}")

        mean_exp = np.asarray(adata[exp_cells].X.mean(axis=0)).flatten()
        mean_ctrl = np.asarray(adata[ctrl_cells].X.mean(axis=0)).flatten()
        gene_index = [g.upper() for g in adata.var_names]
        expr_diff = pd.Series(mean_exp - mean_ctrl, index=gene_index)

        go_scores = {}
        term_sizes = {}
        for go_term, genes in go_to_genes.items():
            valid_genes = [g for g in genes if g in expr_diff.index]
            if valid_genes:
                go_scores[go_term] = expr_diff.loc[valid_genes].mean()
                term_sizes[go_term] = len(valid_genes)

        go_df = pd.Series(go_scores).dropna()
        go_z = zscore(go_df)

        top_terms = go_z.sort_values(ascending=False).head(n_terms)
        bottom_terms = go_z.sort_values(ascending=True).iloc[:n_terms][::-1]
        combined_terms = pd.concat([top_terms, bottom_terms])
        sizes = [term_sizes[term] for term in combined_terms.index]

        df = pd.DataFrame({
            'GO Term': combined_terms.index,
            'Z Score': combined_terms.values,
            'Term Size': sizes
        })

        print("\n🧬 GO Term Descriptions:")
        df["Description"] = [
            fetch_go_description(go).replace("_", " ").upper()
            for go in df["GO Term"]
        ]
        for idx, row in df.iterrows():
            print(f"{row['GO Term']}\t(Z={row['Z Score']:.2f}):\t{row['Description']}")

        # === Plotting ===
        fig, ax = plt.subplots(figsize=(24, 24))
        bubble_sizes = (df['Term Size'] ** 2) * bubble_scalar

        scatter = ax.scatter(
            x=df['Z Score'],
            y=df['Description'],
            s=bubble_sizes,
            c=df['Z Score'],
            cmap='RdBu_r',
            vmin=-20,
            vmax=20,
            alpha=0.7,
            edgecolors='black',
            linewidths=0.5
        )

        cbar = fig.colorbar(scatter, ax=ax)
        cbar.set_label('Z Score')
        cbar.set_ticks(np.linspace(-20, 20, 5))

        legend_gene_counts = [5, 10]
        bubble_legend_sizes = [(s**2) * bubble_scalar for s in legend_gene_counts]
        bubble_labels = [f'{s} genes' for s in legend_gene_counts]

        bubble_handles = [
            plt.scatter([], [], s=size, c='gray', alpha=0.5, edgecolors='black')
            for size in bubble_legend_sizes
        ]

        legend2 = ax.legend(
            bubble_handles,
            bubble_labels,
            title="Term Size",
            loc='upper left',
            frameon=True
        )
        ax.add_artist(legend2)

        ax.set_title(f"Top ±{n_terms} GO Terms for Class: {cname} (EXP - CTRL)")
        ax.set_xlabel("Z Score (mean EXP - mean CTRL)")
        ax.set_ylabel("GO Term")
        ax.set_xlim(df['Z Score'].min() - 1, df['Z Score'].max() + 1)
        ax.invert_yaxis()

        fig.subplots_adjust(right=0.85)

        safe_name = sanitize_filename(cname)
        out_path = f"manuscript_6b_{safe_name}.svg"
        plt.savefig(out_path, format="svg")
        print(f"✅ Saved plot: {out_path}")
        plt.show()

    return results_dict

### ----- SUPPLEMENTARY FIGURE 1: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION CHANGES BY REGION AND CLASS ----- ###

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu

def combined_gene_expression_plots(
    adata,
    gene_names,
    selected_classes,
    selected_regions,
    exp_treatment,
    control_treatments
):
    """
    Plots heatmaps of gene expression across both cell types and brain regions side by side
    for each gene, with significance stars (*).
    
    Parameters:
    - adata: AnnData object with .obs containing 'Treatment', 'class_name', and 'region_of_interest_acronym'.
    - gene_names: List of gene names to analyze.
    - selected_classes: List of cell types to include.
    - selected_regions: List of brain regions to include.
    - exp_treatment: Experimental treatment string.
    - control_treatments: List of control treatment strings.
    """

    for gene_name in gene_names:
        if gene_name not in adata.var_names:
            raise ValueError(f"Gene '{gene_name}' not found in the dataset.")

        gene_expression = adata[:, gene_name].X
        gene_expression = gene_expression.toarray().flatten() if not isinstance(gene_expression, np.ndarray) else gene_expression.flatten()

        obs = adata.obs.copy()
        obs['Gene_Expression'] = gene_expression
        obs = obs[obs['Treatment'].isin([exp_treatment] + control_treatments)]
        obs['Group'] = np.where(obs['Treatment'] == exp_treatment, 'Experimental', 'Control')

        # REGION DATA
        region_df = obs[obs['region_of_interest_acronym'].isin(selected_regions)]
        region_summary = region_df.groupby(['region_of_interest_acronym', 'Group'])['Gene_Expression'].mean().unstack().reindex(selected_regions)
        region_annot = pd.DataFrame('', index=region_summary.index, columns=region_summary.columns)

        print(f"\n--- {gene_name} (Regions) ---")
        for region in selected_regions:
            ctrl = region_df[(region_df['region_of_interest_acronym'] == region) & (region_df['Group'] == 'Control')]['Gene_Expression']
            exp = region_df[(region_df['region_of_interest_acronym'] == region) & (region_df['Group'] == 'Experimental')]['Gene_Expression']
            if len(ctrl) > 0 and len(exp) > 0:
                stat, pval = mannwhitneyu(ctrl, exp, alternative='two-sided')
                print(f"{region}: U={stat:.2f}, p={pval:.4g}")
                if pval < 0.05:
                    region_annot.loc[region, 'Control'] = '*'
                    region_annot.loc[region, 'Experimental'] = '*'
            else:
                print(f"{region}: Insufficient data")

        # CLASS DATA
        class_df = obs[obs['class_name'].isin(selected_classes)]
        class_summary = class_df.groupby(['class_name', 'Group'])['Gene_Expression'].mean().unstack().reindex(selected_classes)
        class_annot = pd.DataFrame('', index=class_summary.index, columns=class_summary.columns)

        print(f"\n--- {gene_name} (Cell Types) ---")
        for ctype in selected_classes:
            ctrl = class_df[(class_df['class_name'] == ctype) & (class_df['Group'] == 'Control')]['Gene_Expression']
            exp = class_df[(class_df['class_name'] == ctype) & (class_df['Group'] == 'Experimental')]['Gene_Expression']
            if len(ctrl) > 0 and len(exp) > 0:
                stat, pval = mannwhitneyu(ctrl, exp, alternative='two-sided')
                print(f"{ctype}: U={stat:.2f}, p={pval:.4g}")
                if pval < 0.05:
                    class_annot.loc[ctype, 'Control'] = '*'
                    class_annot.loc[ctype, 'Experimental'] = '*'
            else:
                print(f"{ctype}: Insufficient data")

        # PLOTTING (transposed)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(0.8 * max(len(selected_classes), len(selected_regions)) + 6, 6))

        # Plot region heatmap
        sns.heatmap(region_summary.T, annot=region_annot.T, fmt="", cmap="viridis", linewidths=0.5,
                    cbar_kws={'label': 'Mean Expression'}, ax=ax1)
        ax1.set_title(f"{gene_name} by Region", fontsize=18)
        ax1.set_ylabel("Treatment", fontsize=18)
        ax1.set_xlabel("Region", fontsize=18)
        ax1.set_yticklabels(ax1.get_yticklabels(), fontsize=18, rotation=0)

        # Force all x-ticks to show
        region_labels = region_summary.T.columns
        ax1.set_xticks(np.arange(len(region_labels)) + 0.5)
        ax1.set_xticklabels(region_labels, fontsize=18, rotation=45, ha='right')

        # Plot class heatmap
        sns.heatmap(class_summary.T, annot=class_annot.T, fmt="", cmap="viridis", linewidths=0.5,
                    cbar_kws={'label': 'Mean Expression'}, ax=ax2)
        ax2.set_title(f"{gene_name} by Cell Type", fontsize=18)
        ax2.set_ylabel("Treatment", fontsize=18)
        ax2.set_xlabel("Cell Type", fontsize=18)
        ax2.set_yticklabels(ax2.get_yticklabels(), fontsize=18, rotation=0)

        # Force all x-ticks to show
        class_labels = class_summary.T.columns
        ax2.set_xticks(np.arange(len(class_labels)) + 0.5)
        ax2.set_xticklabels(class_labels, fontsize=18, rotation=45, ha='right')

        plt.tight_layout()
        plt.savefig(f"manuscript_s1_{gene_name}.svg", format="svg")
        plt.show()

# ### ----- SUPPLEMENTARY FIGURE 2: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION ACROSS TREATMENTS ----- ###

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
import itertools

def gene_expression_treatment(
    adata,
    gene_names,
    inhib_treatment,
    stim_treatment,
    control_treatments
):
    """
    Generates violin plots of gene expression for multiple genes across treatment groups:
    Control, Inhibition, and Stimulation. Performs pairwise statistical comparisons and
    plots significance stars. Y-axes are standardized across genes. Also returns a table
    of the number of nonzero observations per gene-treatment group.

    Parameters:
    - adata: AnnData object
    - gene_names: list of gene names to plot
    - inhib_treatment: str or list of inhibition treatment(s)
    - stim_treatment: str or list of stimulation treatment(s)
    - control_treatments: str or list of control treatment(s)

    Returns:
    - count_table: DataFrame with gene names as rows and treatment groups as columns
    """
    if isinstance(inhib_treatment, str):
        inhib_treatment = [inhib_treatment]
    if isinstance(stim_treatment, str):
        stim_treatment = [stim_treatment]
    if isinstance(control_treatments, str):
        control_treatments = [control_treatments]

    treatment_groups = {
        'Inhibition': inhib_treatment,
        'Stimulation': stim_treatment,
        'Control': control_treatments
    }

    treatment_color = {
        'Inhibition': 'indianred',
        'Stimulation': 'green',
        'Control': 'gray'
    }

    # Assign treatment group labels
    adata.obs['Treatment_Group'] = 'Other'
    for group, treatments in treatment_groups.items():
        adata.obs.loc[adata.obs['Treatment'].isin(treatments), 'Treatment_Group'] = group

    # Prepare data and determine shared y-axis limit
    group_order = ['Control', 'Inhibition', 'Stimulation']
    all_expression = []

    for gene_name in gene_names:
        gene_expression = adata[:, gene_name].X
        gene_expression = gene_expression.toarray().flatten() if not isinstance(gene_expression, np.ndarray) else gene_expression.flatten()
        df = pd.DataFrame({
            "Gene_Expression": gene_expression,
            "Treatment_Group": adata.obs["Treatment_Group"].values
        })
        df = df[(df["Treatment_Group"].isin(group_order)) & (df["Gene_Expression"] > 0)]
        df["Gene_Name"] = gene_name
        all_expression.append(df)

    plot_data_all = pd.concat(all_expression, ignore_index=True)
    y_max = plot_data_all["Gene_Expression"].max()

    comparisons = list(itertools.combinations(group_order, 2))
    spacing_per_bar = 0.35
    ylim_buffer = spacing_per_bar * len(comparisons) + 0.3
    shared_ylim = y_max + ylim_buffer

    # Plot
    fig, axes = plt.subplots(len(gene_names), 1, figsize=(6, 3.5 * len(gene_names)), sharex=True)

    for i, gene_name in enumerate(gene_names):
        ax = axes[i] if len(gene_names) > 1 else axes
        plot_data = plot_data_all[plot_data_all["Gene_Name"] == gene_name]

        sns.violinplot(
            x="Treatment_Group", y="Gene_Expression", data=plot_data,
            order=group_order, inner=None, common_norm=True,
            density_norm="width", bw_adjust=1,
            palette=treatment_color, ax=ax
        )
        sns.stripplot(
            x="Treatment_Group", y="Gene_Expression", data=plot_data,
            order=group_order, color="black", size=0,
            jitter=True, alpha=0.6, ax=ax
        )

        # Pairwise stats and significance bars
        for j, (g1, g2) in enumerate(comparisons):
            vals1 = plot_data[plot_data["Treatment_Group"] == g1]["Gene_Expression"]
            vals2 = plot_data[plot_data["Treatment_Group"] == g2]["Gene_Expression"]
            if len(vals1) > 0 and len(vals2) > 0:
                stat, p = mannwhitneyu(vals1, vals2, alternative='two-sided')
                height = y_max + (j + 1) * spacing_per_bar
                x1, x2 = group_order.index(g1), group_order.index(g2)
                ax.plot([x1, x1, x2, x2], [height - 0.05, height, height, height - 0.05], color='black')
                if p < 0.001:
                    star = '***'
                elif p < 0.01:
                    star = '**'
                elif p < 0.05:
                    star = '*'
                else:
                    star = 'ns'
                ax.text((x1 + x2) / 2, height + 0.05, star, ha='center', va='bottom', fontsize=10)

        ax.set_ylabel(f"{gene_name}")
        ax.set_ylim(0, shared_ylim)
        ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=2))

    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig("manuscript_s2.svg", format="svg")
    plt.show()

    # Generate count pivot table
    count_table = plot_data_all.groupby(["Gene_Name", "Treatment_Group"]).size().unstack().fillna(0).astype(int)
    count_table = count_table[group_order]  # enforce column order
    return count_table

# import matplotlib.pyplot as plt
# import seaborn as sns
# import pandas as pd
# import numpy as np
# from scipy.stats import mannwhitneyu

# def individual_gene_expression_region_heatmap(adata, gene_names, selected_regions, exp_treatment, control_treatments):
#     """
#     For each gene, plots a heatmap of average expression across regions by treatment group.
#     Performs Mann-Whitney U test within each region and adds an asterisk (*) to both cells
#     if the difference is significant (p < 0.05).

#     Parameters:
#     - adata (AnnData): The single-cell RNA-seq data.
#     - gene_names (list): List of genes to analyze.
#     - selected_regions (list): List of brain region acronyms (heatmap rows).
#     - exp_treatment (str): Experimental treatment name.
#     - control_treatments (list): List of control treatment names.
#     """
#     for gene_name in gene_names:
#         if gene_name not in adata.var_names:
#             raise ValueError(f"Gene '{gene_name}' not found in the dataset.")

#         # Extract gene expression
#         gene_expression = adata[:, gene_name].X
#         gene_expression = gene_expression.toarray().flatten() if not isinstance(gene_expression, np.ndarray) else gene_expression.flatten()

#         # Build dataframe
#         df = pd.DataFrame({
#             "Gene_Expression": gene_expression,
#             "Region": adata.obs["region_of_interest_acronym"].values,
#             "Treatment": adata.obs["Treatment"].values
#         })

#         df = df[df["Region"].isin(selected_regions)]
#         df = df[df["Treatment"].isin([exp_treatment] + control_treatments)]
#         df["Group"] = np.where(df["Treatment"] == exp_treatment, "Experimental", "Control")

#         # Compute mean expression matrix
#         summary = df.groupby(["Region", "Group"])["Gene_Expression"].mean().unstack()
#         summary = summary.reindex(selected_regions)

#         # Generate asterisks based on significance
#         annotations = pd.DataFrame('', index=summary.index, columns=summary.columns)
#         print(f"\n--- {gene_name} ---")
#         for region in selected_regions:
#             ctrl = df[(df["Region"] == region) & (df["Group"] == "Control")]["Gene_Expression"]
#             exp = df[(df["Region"] == region) & (df["Group"] == "Experimental")]["Gene_Expression"]

#             if len(ctrl) > 0 and len(exp) > 0:
#                 stat, pval = mannwhitneyu(ctrl, exp, alternative='two-sided')
#                 print(f"{region}: U={stat:.2f}, p={pval:.4g}")
#                 if pval < 0.05:
#                     annotations.loc[region, "Control"] = "*"
#                     annotations.loc[region, "Experimental"] = "*"
#             else:
#                 print(f"{region}: Insufficient data for testing")

#         # Plot heatmap
#         fig, ax = plt.subplots(figsize=(6, 0.4 * len(selected_regions) + 2))
#         sns.heatmap(summary, annot=annotations, fmt="", cmap="viridis", linewidths=0.5,
#                     cbar_kws={'label': 'Mean Expression'}, ax=ax)

#         ax.set_title(f"{gene_name} Expression by Region and Treatment", fontsize=10)
#         ax.set_xlabel("Treatment", fontsize=8)
#         ax.set_ylabel("Region", fontsize=8)
#         ax.set_xticklabels(ax.get_xticklabels(), fontsize=8)
#         ax.set_yticklabels(ax.get_yticklabels(), fontsize=8, rotation=0)

#         plt.tight_layout()
#         plt.savefig(f"heatmap_{gene_name}_with_cellstars.svg", format="svg")
#         plt.show()

# import matplotlib.pyplot as plt
# import seaborn as sns
# import pandas as pd
# import numpy as np
# from scipy.stats import mannwhitneyu

# def individual_gene_expression_class_heatmap(adata, gene_names, selected_classes, exp_treatment, control_treatments):
#     """
#     For each gene, plots a heatmap of average expression across cell types by treatment group.
#     Performs Mann-Whitney U test within each cell type and adds an asterisk (*) to both cells
#     if the difference is significant (p < 0.05).

#     Parameters:
#     - adata (AnnData): The single-cell RNA-seq data.
#     - gene_names (list): List of genes to analyze.
#     - selected_classes (list): List of cell type names (heatmap rows).
#     - exp_treatment (str): Experimental treatment name.
#     - control_treatments (list): List of control treatment names.
#     """
#     for gene_name in gene_names:
#         if gene_name not in adata.var_names:
#             raise ValueError(f"Gene '{gene_name}' not found in the dataset.")

#         # Extract gene expression
#         gene_expression = adata[:, gene_name].X
#         gene_expression = gene_expression.toarray().flatten() if not isinstance(gene_expression, np.ndarray) else gene_expression.flatten()

#         # Build dataframe
#         df = pd.DataFrame({
#             "Gene_Expression": gene_expression,
#             "CellType": adata.obs["class_name"].values,
#             "Treatment": adata.obs["Treatment"].values
#         })

#         df = df[df["CellType"].isin(selected_classes)]
#         df = df[df["Treatment"].isin([exp_treatment] + control_treatments)]
#         df["Group"] = np.where(df["Treatment"] == exp_treatment, "Experimental", "Control")

#         # Compute mean expression matrix
#         summary = df.groupby(["CellType", "Group"])["Gene_Expression"].mean().unstack()
#         summary = summary.reindex(selected_classes)

#         # Generate asterisk annotations based on significance
#         annotations = pd.DataFrame('', index=summary.index, columns=summary.columns)
#         print(f"\n--- {gene_name} ---")
#         for celltype in selected_classes:
#             ctrl = df[(df["CellType"] == celltype) & (df["Group"] == "Control")]["Gene_Expression"]
#             exp = df[(df["CellType"] == celltype) & (df["Group"] == "Experimental")]["Gene_Expression"]

#             if len(ctrl) > 0 and len(exp) > 0:
#                 stat, pval = mannwhitneyu(ctrl, exp, alternative='two-sided')
#                 print(f"{celltype}: U={stat:.2f}, p={pval:.4g}")
#                 if pval < 0.05:
#                     annotations.loc[celltype, "Control"] = "*"
#                     annotations.loc[celltype, "Experimental"] = "*"
#             else:
#                 print(f"{celltype}: Insufficient data for testing")

#         # Plot heatmap
#         fig, ax = plt.subplots(figsize=(6, 0.4 * len(selected_classes) + 2))
#         sns.heatmap(summary, annot=annotations, fmt="", cmap="viridis", linewidths=0.5,
#                     cbar_kws={'label': 'Mean Expression'}, ax=ax)

#         ax.set_title(f"{gene_name} Expression by Cell Type and Treatment", fontsize=10)
#         ax.set_xlabel("Treatment", fontsize=8)
#         ax.set_ylabel("Cell Type", fontsize=8)
#         ax.set_xticklabels(ax.get_xticklabels(), fontsize=8)
#         ax.set_yticklabels(ax.get_yticklabels(), fontsize=8, rotation=0)

#         plt.tight_layout()
#         plt.savefig(f"heatmap_{gene_name}_celltypes_withstars.svg", format="svg")
#         plt.show()

### ----- SUPPLEMENTARY FIGURE 1: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION BY TREATMENT ACROSS CLASSES AND BRAIN REGIONS ----- ###

def percent_nuclei_summary(adata, gene_name, exp_threshold):
    """
    Prints the percentage of nuclei expressing a gene or any gene in a list above a threshold.

    Parameters:
    - adata (AnnData): The dataset.
    - gene_name (str or list of str): Single gene or list of genes.
    - exp_threshold (float): Minimum expression to be counted.
    """
    import numpy as np

    if isinstance(gene_name, str):
        gene_name = [gene_name]

    missing = [g for g in gene_name if g not in adata.var_names]
    if missing:
        raise ValueError(f"Gene(s) not found in adata.var_names: {missing}")

    percentages = {}
    
    # Individual gene stats
    for gene in gene_name:
        expr = adata[:, gene].X
        expr = expr.toarray().flatten() if not isinstance(expr, np.ndarray) else expr.flatten()
        n_expressing = np.sum(expr > exp_threshold)
        total = len(expr)
        percent = 100 * n_expressing / total
        percentages[gene] = percent
        print(f"{n_expressing} / {total} nuclei express '{gene}' above {exp_threshold} → {percent:.2f}%")

    # Summary across list
    if len(gene_name) > 1:
        expr_matrix = adata[:, gene_name].X
        expr_matrix = expr_matrix.toarray() if not isinstance(expr_matrix, np.ndarray) else expr_matrix
        mask = np.any(expr_matrix > exp_threshold, axis=1)
        total = expr_matrix.shape[0]
        n_expressing = np.sum(mask)
        percent_any = 100 * n_expressing / total
        print(f"\n{n_expressing} / {total} nuclei express ≥1 gene in {gene_name} above {exp_threshold} → {percent_any:.2f}%")


import pandas as pd
import numpy as np
from scipy.stats import ranksums
from statsmodels.stats.multitest import multipletests

def top_deg_adr_rec(adata, gene_name, exp_threshold, exp_treatment, control_treatments, mode="direct"):
    """
    Identifies DEGs between nuclei that either:
    - (mode="direct"): express ≥1 gene in the list above a threshold, OR
    - (mode="indirect"): express <1 gene in the list above a threshold
    comparing exp_treatment vs. control_treatments.

    Parameters:
    - adata (AnnData): The dataset.
    - gene_name (str or list of str): Gene(s) used to define expression mask.
    - exp_threshold (float): Expression threshold.
    - exp_treatment (str): Experimental treatment label.
    - control_treatments (list of str): List of control treatment labels.
    - mode (str): 'direct' or 'indirect'.

    Returns:
    - top_fc (DataFrame): Top 10 up/down by log2FC (all genes)
    - top_pval (DataFrame): Top 20 by lowest adj_pval (all genes)
    - filtered_fc (DataFrame): Top 10 up/down by log2FC (adj_pval < 0.05 only)
    """
    import pandas as pd
    import numpy as np
    from scipy.stats import ranksums
    from statsmodels.stats.multitest import multipletests

    if isinstance(gene_name, str):
        gene_name = [gene_name]

    # Check for missing genes
    missing = [g for g in gene_name if g not in adata.var_names]
    if missing:
        raise ValueError(f"Gene(s) not found in adata.var_names: {missing}")

    # Expression mask
    expr_matrix = adata[:, gene_name].X
    expr_matrix = expr_matrix.toarray() if not isinstance(expr_matrix, np.ndarray) else expr_matrix
    base_mask = np.any(expr_matrix > exp_threshold, axis=1)

    if mode == "direct":
        analysis_mask = base_mask
        comparison_note = f"≥1 gene in {gene_name} above {exp_threshold}"
    elif mode == "indirect":
        analysis_mask = ~base_mask
        comparison_note = f"<1 gene in {gene_name} above {exp_threshold}"
    else:
        raise ValueError("mode must be either 'direct' or 'indirect'")

    # Treatment masks
    treatment = np.array(adata.obs["Treatment"])
    is_exp = treatment == exp_treatment
    is_ctrl = np.isin(treatment, control_treatments)

    group1_mask = analysis_mask & is_exp
    group2_mask = analysis_mask & is_ctrl

    n1 = np.sum(group1_mask)
    n2 = np.sum(group2_mask)
    total = adata.shape[0]
    n_analysis_total = np.sum(analysis_mask)

    print(f"{n_analysis_total} / {total} nuclei express {comparison_note} → {100 * n_analysis_total / total:.2f}%")
    print(f"DE comparison is between:")
    print(f"  Group 1 (exp_treatment='{exp_treatment}'): {n1} nuclei")
    print(f"  Group 2 (control_treatments={control_treatments}): {n2} nuclei")

    if n1 == 0 or n2 == 0:
        raise ValueError("One of the groups has zero nuclei. Check thresholds and treatment labels.")

    # Expression data
    X = adata.X.toarray() if not isinstance(adata.X, np.ndarray) else adata.X
    group1 = X[group1_mask]
    group2 = X[group2_mask]
    gene_names_all = np.array(adata.var_names)

    pvals = []
    log2fc = []

    for i in range(X.shape[1]):
        x1 = group1[:, i]
        x2 = group2[:, i]

        if np.sum(x1) == 0 and np.sum(x2) == 0:
            pvals.append(1.0)
            log2fc.append(0.0)
            continue

        stat, pval = ranksums(x1, x2)
        pvals.append(pval)

        mean1 = np.mean(x1)
        mean2 = np.mean(x2)
        fold = (mean1 + 1e-6) / (mean2 + 1e-6)
        log2fc.append(np.log2(fold))

    adj_pvals = multipletests(pvals, method='fdr_bh')[1]

    result_df = pd.DataFrame({
        "gene": gene_names_all,
        "log2FC": log2fc,
        "pval": pvals,
        "adj_pval": adj_pvals
    })

    result_df = result_df[~result_df["gene"].isin(gene_name)].copy()

    # Top results
    top_up = result_df.sort_values("log2FC", ascending=False).head(10)
    top_down = result_df.sort_values("log2FC").head(10)
    top_fc = pd.concat([top_up, top_down], ignore_index=True)

    top_pval = result_df.sort_values("adj_pval").head(20)

    filtered = result_df[result_df["adj_pval"] < 0.05].copy()
    filtered_up = filtered.sort_values("log2FC", ascending=False).head(10)
    filtered_down = filtered.sort_values("log2FC").head(10)
    filtered_fc = pd.concat([filtered_up, filtered_down], ignore_index=True)

    return top_fc, top_pval, filtered_fc

# ### ----- SUPPLEMENTARY FIGURE 3: ADRENERGIC RECEPTOR SUBTYPE DIFFERENTIAL EXPRESSION (VIOLIN) ----- ###

# import matplotlib.pyplot as plt
# import matplotlib.ticker as ticker
# import seaborn as sns
# import pandas as pd
# import numpy as np
# from scipy.stats import mannwhitneyu

# def individual_gene_expression_region_violin(adata, gene_names, selected_regions, exp_treatment, control_treatments):
#     """
#     Plots gene expression violins for specified genes across brain regions, comparing
#     pooled control treatments vs. an experimental treatment, with statistical bars and stars.

#     Parameters:
#     - adata (AnnData): The single-cell RNA-seq data.
#     - gene_names (list): List of genes to plot.
#     - selected_regions (list): List of brain region acronyms to include.
#     - exp_treatment (str): Experimental treatment name in adata.obs['Treatment'].
#     - control_treatments (list): List of control treatment names.
#     """
#     if not isinstance(gene_names, list):
#         raise ValueError("gene_names must be a list of gene names.")

#     sns.set(style="whitegrid", font_scale=0.8)

#     fig, axes = plt.subplots(len(gene_names), 1,
#                              figsize=(1.8 * len(selected_regions) * 2, 3.2 * len(gene_names)),
#                              sharex=True)

#     max_y = 1.1  # Shared y-axis limit

#     for i, gene_name in enumerate(gene_names):
#         if gene_name not in adata.var_names:
#             raise ValueError(f"Gene '{gene_name}' not found in the dataset.")

#         # Extract gene expression
#         gene_expression = adata[:, gene_name].X
#         gene_expression = gene_expression.toarray().flatten() if not isinstance(gene_expression, np.ndarray) else gene_expression.flatten()

#         df = pd.DataFrame({
#             "Gene_Expression": gene_expression,
#             "Region": adata.obs["region_of_interest_acronym"].values,
#             "Treatment": adata.obs["Treatment"].values
#         })

#         # Keep only selected treatments/regions
#         df = df[df["Region"].isin(selected_regions)]
#         df = df[df["Treatment"].isin([exp_treatment] + control_treatments)]

#         df["Group"] = np.where(df["Treatment"] == exp_treatment, "Experimental", "Control")

#         ax = axes[i] if len(gene_names) > 1 else axes
#         plot_df = []
#         plot_labels = []
#         stats = []

#         for j, region in enumerate(selected_regions):
#             # Get Control & Experimental expression before removing zeros
#             ctrl_expr = df[(df["Region"] == region) & (df["Group"] == "Control")]["Gene_Expression"]
#             exp_expr = df[(df["Region"] == region) & (df["Group"] == "Experimental")]["Gene_Expression"]

#             # Store for plotting (filter zeros after stats)
#             for group in ["Control", "Experimental"]:
#                 subset = df[(df["Region"] == region) & (df["Group"] == group)].copy()
#                 subset = subset[subset["Gene_Expression"] > 0]  # only for plotting
#                 subset["Region_Group"] = f"{region}_{group}"
#                 plot_df.append(subset)
#                 plot_labels.append(f"{region}_{group}")

#             # Run Mann-Whitney U test
#             if len(ctrl_expr) > 0 and len(exp_expr) > 0:
#                 stat, pval = mannwhitneyu(ctrl_expr, exp_expr, alternative='two-sided')
#             else:
#                 pval = np.nan
#             stats.append((j, pval))

#         plot_df = pd.concat(plot_df, axis=0)

#         # Custom color palette
#         palette = {f"{r}_Control": "#a9a9a9" for r in selected_regions}
#         palette.update({f"{r}_Experimental": "#2ca02c" for r in selected_regions})

#         sns.violinplot(
#             x="Region_Group", y="Gene_Expression", data=plot_df,
#             order=plot_labels, inner=None, bw=0.8, scale="width",
#             ax=ax, palette=palette
#         )

#         sns.stripplot(
#             x="Region_Group", y="Gene_Expression", data=plot_df,
#             order=plot_labels, color="black", size=0.5, jitter=False, alpha=0.3, ax=ax
#         )

#         # Region names centered under each pair
#         region_xticks = []
#         region_ticklabels = []
#         for j, region in enumerate(selected_regions):
#             center = j * 2 + 0.5
#             region_xticks.append(center)
#             region_ticklabels.append(region)

#         ax.set_xticks(region_xticks)
#         ax.set_xticklabels(region_ticklabels, fontsize=8, rotation=45, ha='right')
#         ax.set_xlim(-0.5, len(selected_regions) * 2 - 0.5)

#         # Draw p-value stars and bars
#         for j, pval in stats:
#             xpos1, xpos2 = j * 2, j * 2 + 1
#             xbar = [xpos1, xpos1, xpos2, xpos2]
#             ybar = [max_y * 0.97, max_y, max_y, max_y * 0.97]
#             ax.plot(xbar, ybar, lw=0.8, c='black')

#             # Star logic
#             if np.isnan(pval):
#                 text = "n/a"
#             elif pval > 0.05:
#                 text = "n.s."
#             elif pval > 0.01:
#                 text = "*"
#             elif pval > 0.001:
#                 text = "**"
#             else:
#                 text = "***"

#             ax.text((xpos1 + xpos2) / 2, max_y * 1.01, text, ha='center', va='bottom', fontsize=8)

#         ax.set_ylabel(gene_name, fontsize=8)
#         ax.set_ylim(0, max_y)
#         ax.tick_params(axis='y', labelsize=8)
#         ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=3))

#         if i < len(gene_names) - 1:
#             ax.set_xlabel("")
#             ax.set_xticklabels([])

#     plt.tight_layout(rect=[0, 0, 1, 0.96])
#     plt.savefig("manuscript_s3.svg", format="svg")
#     plt.show()






