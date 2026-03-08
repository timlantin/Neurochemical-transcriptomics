"""
Figure 7: Gene set enrichment analysis.

7A: Clustered heatmap of GO term activity across cell classes.
7B: Per-class GO term bubble plots.
"""

import os
import re
from collections import defaultdict
from functools import lru_cache

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import scanpy as sc
import seaborn as sns
from goatools.obo_parser import GODag
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import zscore
from sklearn.metrics import pairwise_distances

### ----- FIGURE 7: GENE SET ENRICHMENT ANALYSIS ----- ###

# FIGURE 7A: SUMMARY OF GENE ONTOLOGY BY TREATMENT ACROSS CLASSES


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

