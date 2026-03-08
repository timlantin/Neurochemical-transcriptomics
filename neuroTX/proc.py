"""
Data processing pipeline for Neurochemical-transcriptomics.

Functions for loading, filtering, QC, preprocessing, cell type assignment,
and batch correction of snRNA-seq data.
"""

# ---------------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------------

import anndata
import harmonypy as hm
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import plotnine as p9
import scanpy as sc
import seaborn as sns
from IPython.display import display
from scipy.stats import ttest_ind

from ._constants import GLIA_CLASSES, NEURON_CLASSES

# ---------------------------------------------------------------------------
# Visualization defaults
# ---------------------------------------------------------------------------

plt.rcParams.update({
    "font.size": 14,
    "axes.titlesize": 16,
    "axes.labelsize": 26,
    "xtick.labelsize": 24,
    "ytick.labelsize": 24,
    "legend.fontsize": 12,
    "legend.title_fontsize": 14,
    "svg.fonttype": "none",  # Preserve text as text in SVGs
})
mpl.rc("font", family="Arial")


# ---------------------------------------------------------------------------
# Plotnine theme
# ---------------------------------------------------------------------------

def custom_p9_theme():
    """Custom theme for plotnine plots."""
    return p9.theme(
        figure_size=(6, 4),
        axis_text_x=p9.element_text(rotation=45, hjust=1, size=12),
        axis_text_y=p9.element_text(size=12),
        axis_title_x=p9.element_text(size=14),
        axis_title_y=p9.element_text(size=14),
        plot_title=p9.element_text(size=16),
        panel_background=p9.element_blank(),
        panel_grid=p9.element_blank(),
        axis_line=p9.element_line(color="black"),
    )


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_adata_file(data_file):
    """Load an .h5ad file and return the AnnData object."""
    return sc.read_h5ad(data_file)


# ---------------------------------------------------------------------------
# Quality control
# ---------------------------------------------------------------------------

def compare_UMI_cutoffs(adata, cutoffs):
    """
    Compare UMI cutoffs and generate a bar plot of nuclei remaining.

    Parameters
    ----------
    adata : AnnData
        The AnnData object containing the data.
    cutoffs : list
        A list of UMI cutoff values to compare.

    Returns
    -------
    ggplot
        A bar plot showing the number of nuclei remaining for each cutoff.
    """
    adata.obs["total_UMIs"] = np.array(adata.X.sum(axis=1)).flatten()

    nuc_counts = []
    for cutoff in cutoffs:
        filtered_adata = adata[adata.obs["total_UMIs"] >= cutoff]
        nuc_counts.append(filtered_adata.shape[0])

    nuc_counts_df = pd.DataFrame({"UMI Cutoff": cutoffs, "Nuclei Remaining": nuc_counts})
    nuc_counts_df["UMI Cutoff"] = pd.Categorical(
        nuc_counts_df["UMI Cutoff"], categories=cutoffs, ordered=True
    )

    plot = (
        p9.ggplot(nuc_counts_df, p9.aes(x="UMI Cutoff", y="Nuclei Remaining"))
        + p9.geom_bar(stat="identity", fill="skyblue")
        + p9.labs(x="UMI cutoff", y="Cell count")
        + custom_p9_theme()
    )
    display(plot)
    return plot


def filter_adata(adata, umi_cutoff, umi_max, min_genes, min_cells):
    """
    Filter an AnnData object by UMI bounds, minimum genes, and minimum cells.

    Parameters
    ----------
    adata : AnnData
    umi_cutoff : int
        Minimum total UMIs per cell.
    umi_max : int
        Maximum total UMIs per cell.
    min_genes : int
        Minimum detected genes per cell.
    min_cells : int
        Minimum cells in which a gene must be detected.

    Returns
    -------
    AnnData
        The filtered AnnData object.
    """
    subset = adata[
        (adata.obs["total_UMIs"] >= umi_cutoff) & (adata.obs["total_UMIs"] <= umi_max)
    ].copy()
    sc.pp.filter_cells(subset, min_genes=min_genes)
    sc.pp.filter_genes(subset, min_cells=min_cells)
    subset = subset[~subset.obs["Sample_ID"].isna()].copy()
    return subset


def contam_violin_plots(adata):
    """
    QC violin plots for mitochondrial, ribosomal, and hemoglobin gene expression.

    Returns
    -------
    ggplot
        A plotnine figure with violin plots for each contamination type.
    """
    adata.var["mt"] = adata.var_names.str.startswith("mt-")
    adata.var["ribo"] = adata.var_names.str.startswith(("Rps", "Rpl"))
    adata.var["hb"] = adata.var_names.str.contains("^Hb[^(P)]")

    adata.obs["percent_mt"] = (
        np.sum(adata[:, adata.var["mt"]].X, axis=1).A1
        / np.sum(adata.X, axis=1).A1
        * 100
    )
    adata.obs["percent_ribo"] = (
        np.sum(adata[:, adata.var["ribo"]].X, axis=1).A1
        / np.sum(adata.X, axis=1).A1
        * 100
    )
    adata.obs["percent_hb"] = (
        np.sum(adata[:, adata.var["hb"]].X, axis=1).A1
        / np.sum(adata.X, axis=1).A1
        * 100
    )

    qc_data = pd.melt(
        adata.obs,
        value_vars=["percent_mt", "percent_ribo", "percent_hb"],
        var_name="Gene Type",
        value_name="Percentage Expression",
    )
    qc_data["Gene Type"] = qc_data["Gene Type"].replace({
        "percent_mt": "Mitochondrial",
        "percent_ribo": "Ribosomal",
        "percent_hb": "Hemoglobin",
    })

    plot = (
        p9.ggplot(qc_data, p9.aes(x="Gene Type", y="Percentage Expression"))
        + p9.geom_violin(fill="red", alpha=0.7)
        + p9.labs(y="Percent expression")
        + custom_p9_theme()
        + p9.theme(axis_text_x=p9.element_text(rotation=45, hjust=1))
    )
    display(plot)
    return plot


# ---------------------------------------------------------------------------
# Doublet detection
# ---------------------------------------------------------------------------

def run_scrublet(adata, batch_key="Starting_well", doublet_threshold=0.25):
    """
    Run Scrublet for doublet detection and filter out predicted doublets.

    Parameters
    ----------
    adata : AnnData
    batch_key : str
        obs key for batch correction (default: "Starting_well").
    doublet_threshold : float
        Score threshold for doublet classification (default: 0.25).

    Returns
    -------
    AnnData
        Filtered AnnData with doublets removed.
    """
    n_samples, n_features = adata.shape
    n_prin_comps = min(30, n_samples, n_features)

    sc.pp.scrublet(adata, batch_key=batch_key, n_prin_comps=n_prin_comps)

    num_doublets = adata.obs["predicted_doublet"].sum()
    total_cells = adata.n_obs
    print(
        f"Scrublet detected {num_doublets} doublets out of {total_cells} cells "
        f"({(num_doublets / total_cells) * 100:.2f}%)."
    )

    return adata[adata.obs["predicted_doublet"] == False].copy()


# ---------------------------------------------------------------------------
# Preprocessing
# ---------------------------------------------------------------------------

def preprocess_data(adata, batch_key="Sample_ID", n_top_genes=2000):
    """
    Normalize, log-transform, find HVGs, and run PCA.

    Parameters
    ----------
    adata : AnnData
    batch_key : str
        obs key for batch-aware HVG selection (default: "Sample_ID").
    n_top_genes : int
        Number of highly variable genes (default: 2000).

    Returns
    -------
    AnnData
        Preprocessed AnnData object.
    """
    sc.set_figure_params(frameon=False, fontsize=12)

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)

    if batch_key in adata.obs and not isinstance(
        adata.obs[batch_key].dtype, pd.CategoricalDtype
    ):
        adata.obs[batch_key] = adata.obs[batch_key].astype("category")

    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, batch_key=batch_key)
    sc.pl.highly_variable_genes(adata)

    sc.tl.pca(adata)
    sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)
    sc.pl.pca(
        adata,
        color=["Sample_ID", "Sample_ID", "percent_mt", "percent_mt"],
        dimensions=[(0, 1), (2, 3), (0, 1), (2, 3)],
        ncols=2,
        size=2,
    )
    return adata


# ---------------------------------------------------------------------------
# Cell type assignment
# ---------------------------------------------------------------------------

def assign_confidence_class(adata, confidence_level: float):
    """
    Add a confidence-thresholded class column to adata.obs.

    Cells below the confidence threshold are labeled "Unmapped" and colored gray.

    Parameters
    ----------
    adata : AnnData
    confidence_level : float
        Threshold between 0 and 1.
    """
    if not (0 <= confidence_level <= 1):
        raise ValueError("confidence_level must be between 0 and 1.")

    column_name = f"class_nameHC{confidence_level}"

    adata.obs[column_name] = adata.obs.apply(
        lambda row: (
            row["class_name"]
            if row["class_bootstrapping_probability"] >= confidence_level
            else "Unmapped"
        ),
        axis=1,
    )

    unmapped_mask = adata.obs[column_name] == "Unmapped"

    if "class_color" not in adata.obs.columns:
        adata.obs["class_color"] = None

    if pd.api.types.is_categorical_dtype(adata.obs["class_color"]):
        if "gray" not in adata.obs["class_color"].cat.categories:
            adata.obs["class_color"] = adata.obs["class_color"].cat.add_categories("gray")

    adata.obs.loc[unmapped_mask, "class_color"] = "gray"


def assign_unmapped_roi(adata):
    """
    Replace NaN or empty strings in 'region_of_interest_acronym' with 'Unmapped'.

    Modifies adata.obs in place.
    """
    roi_col = "region_of_interest_acronym"

    if pd.api.types.is_categorical_dtype(adata.obs[roi_col]):
        if "Unmapped" not in adata.obs[roi_col].cat.categories:
            adata.obs[roi_col] = adata.obs[roi_col].cat.add_categories(["Unmapped"])

    adata.obs[roi_col] = adata.obs[roi_col].fillna("Unmapped")

    empty_mask = adata.obs[roi_col].astype(str).str.strip() == ""
    adata.obs.loc[empty_mask, roi_col] = "Unmapped"


def assign_glia_neuron(adata, class_col="class_name", new_col="glia-neuron"):
    """
    Assign each nucleus as 'glia', 'neuron', or 'Unmapped' based on class name.

    Parameters
    ----------
    adata : AnnData
    class_col : str
        Column with class annotations (default: "class_name").
    new_col : str
        New column name for the assignment (default: "glia-neuron").
    """

    def _assign_label(class_name):
        if pd.isna(class_name):
            return "Unmapped"
        elif class_name in NEURON_CLASSES:
            return "neuron"
        elif class_name in GLIA_CLASSES:
            return "glia"
        else:
            return "Unmapped"

    adata.obs[new_col] = adata.obs[class_col].apply(_assign_label)


# ---------------------------------------------------------------------------
# Batch correction
# ---------------------------------------------------------------------------

def batch_correct_harmony(adata1, adata2, output_file=None, return_data=True, n_top_genes=2000):
    """
    Perform Harmony batch correction on two AnnData objects.

    Parameters
    ----------
    adata1, adata2 : AnnData
        Datasets to merge and correct.
    output_file : str or None
        If specified, save corrected AnnData to this path.
    return_data : bool
        Whether to return the corrected AnnData.
    n_top_genes : int
        Number of HVGs for PCA (default: 2000).

    Returns
    -------
    AnnData or None
    """
    adata1.obs["batch"] = "batch1"
    adata2.obs["batch"] = "batch2"

    adata = adata1.concatenate(adata2, batch_key="batch", index_unique=None)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, subset=True)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")

    ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, "batch")
    adata.obsm["X_pca_harmony"] = ho.Z_corr.T

    sc.pp.neighbors(adata, use_rep="X_pca_harmony")
    sc.tl.umap(adata)

    if output_file is not None:
        adata.write(output_file)

    if return_data:
        return adata
