"""
Supplementary figures.

S1: Adrenergic receptor expression changes by region and class (heatmaps).
S2: Adrenergic receptor expression across treatments (violins with stats).
Utility: percent_nuclei_summary, top_deg_adr_rec.
"""

import itertools

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu, ranksums
from statsmodels.stats.multitest import multipletests

### ----- SUPPLEMENTARY FIGURE 1: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION CHANGES BY REGION AND CLASS ----- ###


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

