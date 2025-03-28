

# FIGURE 1E: COMPOSITION OF RECOVERED NUCLEI BY CLASS, INCLUDING UNMAPPED

def class_composition(
    adata,
    class_col,
    sample_col,
    color_col,
    exclude_class='Unmapped'
):
    """
    Plot composition of recovered nuclei by class, with per-sample variability and optional class exclusion.

    Parameters:
    - adata: AnnData object with .obs containing class, sample, and color information.
    - class_col (str): Column in .obs with class labels to plot.
    - sample_col (str): Column in .obs with sample identifiers.
    - color_col (str): Column in .obs with color values corresponding to classes.
    - exclude_class (str): Class to exclude from the plot (e.g., 'Unmapped').
    """

    obs_df = adata.obs

    # Calculate percentage of each class per sample
    sample_class_counts = obs_df.groupby([sample_col, class_col]).size().unstack(fill_value=0)
    sample_class_percentage = sample_class_counts.div(sample_class_counts.sum(axis=1), axis=0) * 100

    # Compute mean and standard deviation
    avg_class_percentage = sample_class_percentage.mean().sort_values(ascending=False)
    std_class_percentage = sample_class_percentage[avg_class_percentage.index].std()

    # Assign class colors
    class_colors = obs_df.groupby(class_col)[color_col].first().reindex(avg_class_percentage.index)
    class_colors = class_colors.astype(str).fillna('gray')
    class_colors[exclude_class] = 'gray'

    # Filter out excluded class
    filtered_classes = avg_class_percentage.index[avg_class_percentage.index != exclude_class]

    # Plot
    fig, ax = plt.subplots(figsize=(10, 10))
    bars = ax.barh(filtered_classes,
                   avg_class_percentage[filtered_classes],
                   xerr=std_class_percentage[filtered_classes],
                   color=class_colors[filtered_classes], capsize=5)

    for class_name in filtered_classes:
        x_values = sample_class_percentage[class_name]
        ax.scatter(x_values, [class_name] * len(x_values), color='black', s=10, alpha=0.7, zorder=3)

    ax.set_yticks(range(len(filtered_classes)))
    ax.set_yticklabels(filtered_classes)
    ax.set_xlabel('Average Percentage (%)')
    ax.set_ylabel('Class')
    ax.set_title('Percent Abundance by Class')
    ax.invert_yaxis()

    # Add legend
    handles = [plt.Rectangle((0, 0), 1, 1, color=class_colors[class_name]) for class_name in filtered_classes]
    ax.legend(handles, filtered_classes, title='Class', loc='best')

    plt.tight_layout()
    plt.savefig("manuscript_1e.svg")
    plt.show()

# FIGURE 1F-1,2: COMPOSITION OF RECOVERED NUCLEI BY MAJOR BRAIN REGION

def region_composition(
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
    plt.show()

    return nuclei_df

# FIGURE 1F-3: COMPOSITION OF RECOVERED NUCLEI BY BRAIN REGION, WITH MULTI AND NONE BARS

def region_composition_all_labels(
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
    plt.show()

    return nuclei_df

import pandas as pd
import matplotlib.pyplot as plt

# FIGURE 1G: COMPOSTION OF RECOVERED NUCLEI BY NEUROTRANSMITTER

def neurotransmitter_composition(
    adata,
    neurotransmitter_col='neurotransmitter',
    color_col='neurotransmitter_color',
    sample_col='Sample_ID'
):
    """
    Plots the composition of recovered nuclei by neurotransmitter type, with error bars and per-sample dots.
    
    Parameters:
        adata (AnnData): The annotated data object.
        neurotransmitter_col (str): Column in .obs indicating neurotransmitter class.
        color_col (str): Column in .obs with color codes for neurotransmitter classes.
        sample_col (str): Column in .obs with sample IDs.
    
    Returns:
        pd.DataFrame: Dataframe with average and std percentage per neurotransmitter.
    """

    obs_df = adata.obs

    # Group and compute percentages per sample
    sample_class_counts = obs_df.groupby([sample_col, neurotransmitter_col]).size().unstack(fill_value=0)
    sample_class_percentage = sample_class_counts.div(sample_class_counts.sum(axis=1), axis=0) * 100

    avg_class_percentage = sample_class_percentage.mean()
    std_class_percentage = sample_class_percentage.std()

    sorted_indices = avg_class_percentage.sort_values(ascending=False).index
    avg_class_percentage = avg_class_percentage.loc[sorted_indices]
    std_class_percentage = std_class_percentage.loc[sorted_indices]

    # Get class colors
    class_colors = obs_df.groupby(neurotransmitter_col)[color_col].first().reindex(sorted_indices)

    # Plot
    fig, ax = plt.subplots(figsize=(10, 10))
    bars = ax.barh(avg_class_percentage.index, avg_class_percentage, 
                   xerr=std_class_percentage, color=class_colors, capsize=5)

    # Add dots per sample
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
    plt.savefig("manuscript_1g.svg")
    plt.show()

    return pd.DataFrame({
        'Neurotransmitter': avg_class_percentage.index,
        'Average_Percentage': avg_class_percentage.values,
        'Std_Dev': std_class_percentage.values
    })
