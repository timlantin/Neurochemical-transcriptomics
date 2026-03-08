"""
Figures 5 & 6: Differential gene expression summary.

Figure 5: LC hyperactivation DEG analysis.
Figure 6: LC hypoactivation DEG analysis.

Functions for DEG bar plots, volcano plots, region/treatment proportion
stacked bar charts across cell classes and neurotransmitters.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from adjustText import adjust_text
from matplotlib.lines import Line2D
from scipy.stats import ttest_ind

### ----- FIGURE 5 (LC HYPERACTIVATION) & FIGURE 6 (LC HYPOACTIVATION): DIFFERENTIAL GENE EXPRESSION SUMMARY ----- ###
# FIGURE 5A (LC HYPERACTIVATION) & FIGURE 6A (LC HYPOACTIVATION): SUMMARY BY TREATMENT ACROSS CLASSES
# Figure 5A-1 & Figure 6A-1: Number of differentially expressed genes across classes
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


# Figure 3A-3 & Figure 4A-3: Breakdown of nuclei by treatment across classes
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


