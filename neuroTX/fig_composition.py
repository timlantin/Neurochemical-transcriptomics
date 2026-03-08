"""
Figure 2: Clustering and composition of recovered nuclei.

Functions for plotting class, region, and neurotransmitter composition
of recovered nuclei as bar charts with per-sample variability.
"""

import matplotlib.pyplot as plt
import numpy as np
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


