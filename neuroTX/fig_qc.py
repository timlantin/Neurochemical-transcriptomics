"""
Figure 3: UMI and unique gene distributions.

Violin plots showing UMI counts and detected gene counts
across cell classes, treatments, and brain regions.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from ._constants import NEURON_CLASSES, GLIA_CLASSES

### ----- FIGURE 3: UMI AND UNIQUE GENE DISTRIBUTION ----- ###

# FIGURE 3A/3D: UMIS AND FEATURES ACROSS CLASSES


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

