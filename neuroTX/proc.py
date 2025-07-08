# IMPORT PACKAGES

import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns
import gseapy as gs
from matplotlib.pyplot import rc_context
from scipy.stats import ttest_ind
from IPython.display import display
import plotnine as p9

# VISUALIZATION SETTINGS FOR EXPORT

plt.rcParams.update({
    'font.size': 14,          # Base font size
    'axes.titlesize': 16,     # Title font size
    'axes.labelsize': 26,     # Axis label font size
    'xtick.labelsize': 24,    # X-axis tick label font size
    'ytick.labelsize': 24,    # Y-axis tick label font size
    'legend.fontsize': 12,    # Legend font size
    'legend.title_fontsize': 14  # Legend title font size
})

plt.rcParams['svg.fonttype'] = 'none'  # Ensures text is preserved as text, not paths
mpl.rc('font', family='Arial')
csfont = {'fontname':'Arial'}

# CUSTOM PLOTNINE THEME

def custom_p9_theme():
    """
    Custom theme for plotnine plots.
    """
    return p9.theme(
        figure_size=(6, 4),
        axis_text_x=p9.element_text(rotation=45, hjust=1, size=12),
        axis_text_y=p9.element_text(size=12),
        axis_title_x=p9.element_text(size=14),
        axis_title_y=p9.element_text(size=14),
        plot_title=p9.element_text(size=16),
        panel_background=p9.element_blank(),
        panel_grid=p9.element_blank(),
        axis_line=p9.element_line(color='black')
    )

# FUNCTION DEFINITIONS

def load_adata_file(data_file):
    """
    Load an .h5ad file and return the AnnData object.

    Parameters:
    data_file (str): Path to the .h5ad file.

    Returns:
    AnnData: The loaded AnnData object.
    """
    return sc.read_h5ad(data_file)

def compare_UMI_cutoffs(adata, cutoffs):
    """
    Compare UMI cutoffs and generate a bar plot of nuclei remaining for each cutoff.

    Parameters:
    adata (AnnData): The AnnData object containing the data.
    cutoffs (list): A list of UMI cutoff values to compare.

    Returns:
    ggplot: A bar plot showing the number of nuclei remaining for each UMI cutoff.
    """
    # Calculate total UMIs per cell and add to .obs
    adata.obs['total_UMIs'] = np.array(adata.X.sum(axis=1)).flatten()

    # Calculate the number of cells left after applying each UMI cutoff filter
    nuc_counts = []
    for cutoff in cutoffs:
        filtered_adata = adata[adata.obs['total_UMIs'] >= cutoff]
        nuc_counts.append(filtered_adata.shape[0])

    # Create a DataFrame for visualization
    nuc_counts_df = pd.DataFrame({"UMI Cutoff": cutoffs, "Nuclei Remaining": nuc_counts})
    nuc_counts_df["UMI Cutoff"] = pd.Categorical(nuc_counts_df["UMI Cutoff"], categories=cutoffs, ordered=True)

    # Generate a bar plot using plotnine
    plot = (
        p9.ggplot(nuc_counts_df, p9.aes(x="UMI Cutoff", y="Nuclei Remaining")) +
        p9.geom_bar(stat="identity", fill="skyblue") +
        p9.labs(
            x="UMI cutoff",
            y="Cell count"
        ) +
        custom_p9_theme()  # Apply the custom theme
    )

    display(plot)

    return plot

def filter_adata(adata, umi_cutoff, umi_max, min_genes, min_cells):
    """
    Filter an AnnData object based on UMI cutoff, UMI maximum, minimum genes, and minimum cells.

    Parameters:
    adata (AnnData): The AnnData object to filter.
    umi_cutoff (int): Minimum total UMIs per cell.
    umi_max (int): Maximum total UMIs per cell.
    min_genes (int): Minimum number of detected genes per cell.
    min_cells (int): Minimum number of cells in which a gene must be detected.

    Returns:
    AnnData: The filtered AnnData object.
    """
    # Filter data for the UMI cutoff and UMI maximum
    subset = adata[(adata.obs['total_UMIs'] >= umi_cutoff) & (adata.obs['total_UMIs'] <= umi_max)].copy()
    
    # Filter cells with fewer than `min_genes` detected genes
    sc.pp.filter_cells(subset, min_genes=min_genes)
    
    # Filter genes detected in fewer than `min_cells` cells
    sc.pp.filter_genes(subset, min_cells=min_cells)
    
    # Remove cells with missing Sample_ID
    subset = subset[~subset.obs["Sample_ID"].isna()].copy()
    
    return subset

def contam_violin_plots(adata):
    """
    Perform QC calculations and plot violin plots for mitochondrial, ribosomal, and hemoglobin gene expression.

    Parameters:
    adata (AnnData): The AnnData object containing the data.

    Returns:
    ggplot: A single plotnine figure with violin plots for each gene type.
    """
    # Assign labels to gene types
    adata.var["mt"] = adata.var_names.str.startswith("mt-")
    adata.var["ribo"] = adata.var_names.str.startswith(("Rps", "Rpl"))
    adata.var["hb"] = adata.var_names.str.contains("^Hb[^(P)]")

    # Calculate QC metrics
    adata.obs["percent_mt"] = np.sum(adata[:, adata.var["mt"]].X, axis=1).A1 / np.sum(adata.X, axis=1).A1 * 100
    adata.obs["percent_ribo"] = np.sum(adata[:, adata.var["ribo"]].X, axis=1).A1 / np.sum(adata.X, axis=1).A1 * 100
    adata.obs["percent_hb"] = np.sum(adata[:, adata.var["hb"]].X, axis=1).A1 / np.sum(adata.X, axis=1).A1 * 100

    # Create a long-form DataFrame for plotting
    qc_data = pd.melt(
        adata.obs,
        value_vars=["percent_mt", "percent_ribo", "percent_hb"],
        var_name="Gene Type",
        value_name="Percentage Expression"
    )

    # Map gene type labels for better readability
    qc_data["Gene Type"] = qc_data["Gene Type"].replace({
        "percent_mt": "Mitochondrial",
        "percent_ribo": "Ribosomal",
        "percent_hb": "Hemoglobin"
    })

    # Generate a single violin plot with facets
    plot = (
        p9.ggplot(qc_data, p9.aes(x="Gene Type", y="Percentage Expression")) +
        p9.geom_violin(fill="red", alpha=0.7) +
        p9.labs(
            y="Percent expression"
        ) +
        custom_p9_theme() +
        p9.theme(
            axis_text_x=p9.element_text(rotation=45, hjust=1)
        )
    )

    display(plot)
    
    return plot

def run_scrublet(adata, batch_key="Starting_well", doublet_threshold=0.25):
    """
    Run Scrublet analysis for doublet detection and filter out doublets.

    Parameters:
    adata (AnnData): The AnnData object to process.
    batch_key (str): The key in `adata.obs` to use for batch correction (default: "Sample_ID").
    doublet_threshold (float): The threshold for doublet scores to classify cells as doublets (default: 0.25).

    Returns:
    AnnData: The filtered AnnData object with doublets removed.
    """
    # Dynamically set n_prin_comps to avoid exceeding the limits
    n_samples, n_features = adata.shape
    n_prin_comps = min(30, n_samples, n_features)  # Ensure n_prin_comps <= min(n_samples, n_features)

    # Apply Scrublet for doublet detection
    sc.pp.scrublet(adata, batch_key=batch_key, n_prin_comps=n_prin_comps)
    
    # Apply Scrublet for doublet detection
    sc.pp.scrublet(adata, batch_key=batch_key)
    
    # Count the number of predicted doublets
    num_doublets = adata.obs["predicted_doublet"].sum()
    total_cells = adata.n_obs
    
    # Print the number of cells removed
    print(f"Scrublet detected {num_doublets} doublets out of {total_cells} cells ({(num_doublets / total_cells) * 100:.2f}%).")
    
    # Filter out doublets
    filtered_adata = adata[adata.obs["predicted_doublet"] == False].copy()
    
    return filtered_adata

def preprocess_data(adata, batch_key="Sample_ID", n_top_genes=2000):
    """
    Preprocess an AnnData object by normalizing, logarithmizing, identifying highly variable genes,
    and performing PCA.

    Parameters:
    adata (AnnData): The AnnData object to preprocess.
    batch_key (str): The key in `adata.obs` to use for batch correction (default: "Sample_ID").
    n_top_genes (int): Number of highly variable genes to select (default: 2000).

    Returns:
    AnnData: The preprocessed AnnData object.
    """

    # Set plot parameters
    sc.set_figure_params(frameon=False, fontsize=12)

    # Save raw count data
    adata.layers["counts"] = adata.X.copy()

    # Normalize to median total counts
    sc.pp.normalize_total(adata)

    # Logarithmize the data
    sc.pp.log1p(adata)

    # Ensure the batch_key column is categorical
    if batch_key in adata.obs and not isinstance(adata.obs[batch_key].dtype, pd.CategoricalDtype):
        adata.obs[batch_key] = adata.obs[batch_key].astype("category")

    # Identify highly variable genes
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, batch_key=batch_key)

    # Plot highly variable genes without displaying it
    sc.pl.highly_variable_genes(adata, )
    
    # Perform PCA
    sc.tl.pca(adata)

    # Plot PCA variance ratio
    sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)

    # Plot PCA with specific dimensions and colors
    sc.pl.pca(
        adata,
        color=["Sample_ID", "Sample_ID", "percent_mt", "percent_mt"],
        dimensions=[(0, 1), (2, 3), (0, 1), (2, 3)],
        ncols=2,
        size=2,
    )

    return adata

def assign_confidence_class(
    adata,
    confidence_level: float
):
    """
    Adds a new class assignment column to adata.obs based on a confidence threshold,
    and sets 'class_color' to 'gray' only for cells labeled as 'Unmapped',
    preserving all other existing 'class_color' values.

    Parameters:
        adata (AnnData): The annotated data object with 'class_name' and 'class_bootstrapping_probability' columns.
        confidence_level (float): Confidence threshold between 0 and 1.

    Returns:
        None: The function modifies adata.obs in place.
    """
    if not (0 <= confidence_level <= 1):
        raise ValueError("confidence_level must be between 0 and 1.")

    column_name = f"class_nameHC{confidence_level}"

    # Assign class name or "Unmapped" based on confidence
    adata.obs[column_name] = adata.obs.apply(
        lambda row: row["class_name"] if row["class_bootstrapping_probability"] >= confidence_level else "Unmapped",
        axis=1
    )

    # Set class_color to "gray" for Unmapped, preserving others
    unmapped_mask = adata.obs[column_name] == "Unmapped"

    # Ensure "class_color" exists
    if "class_color" not in adata.obs.columns:
        adata.obs["class_color"] = None

    # If it's a categorical column, add "gray" as a valid category
    if pd.api.types.is_categorical_dtype(adata.obs["class_color"]):
        if "gray" not in adata.obs["class_color"].cat.categories:
            adata.obs["class_color"] = adata.obs["class_color"].cat.add_categories("gray")

    # Assign "gray" to Unmapped rows
    adata.obs.loc[unmapped_mask, "class_color"] = "gray"

def assign_unmapped_roi(
    adata,
    confidence_level: float
):
    """
    Adds a new class assignment column to adata.obs based on a confidence threshold,
    and sets 'class_color' to 'gray' only for cells labeled as 'Unmapped',
    preserving all other existing 'class_color' values.

    Parameters:
        adata (AnnData): The annotated data object with 'class_name' and 'class_bootstrapping_probability' columns.
        confidence_level (float): Confidence threshold between 0 and 1.

    Returns:
        None: The function modifies adata.obs in place.
    """
    if not (0 <= confidence_level <= 1):
        raise ValueError("confidence_level must be between 0 and 1.")

    column_name = f"class_nameHC{confidence_level}"

    # Assign class name or "Unmapped" based on confidence
    adata.obs[column_name] = adata.obs.apply(
        lambda row: row["class_name"] if row["class_bootstrapping_probability"] >= confidence_level else "Unmapped",
        axis=1
    )

    # Set class_color to "gray" for Unmapped, preserving others
    unmapped_mask = adata.obs[column_name] == "Unmapped"

    # Ensure "class_color" exists
    if "class_color" not in adata.obs.columns:
        adata.obs["class_color"] = None

    # If it's a categorical column, add "gray" as a valid category
    if pd.api.types.is_categorical_dtype(adata.obs["class_color"]):
        if "gray" not in adata.obs["class_color"].cat.categories:
            adata.obs["class_color"] = adata.obs["class_color"].cat.add_categories("gray")

    # Assign "gray" to Unmapped rows
    adata.obs.loc[unmapped_mask, "class_color"] = "gray"

def assign_unmapped_roi(adata):
    """
    Replaces NaN or empty strings in 'region_of_interest_acronym' with 'Unmapped',
    adding the category first if it's a categorical column.

    Parameters:
        adata (AnnData): Annotated data object.

    Returns:
        None: Modifies adata.obs in place.
    """
    roi_col = "region_of_interest_acronym"
    
    # Add 'Unmapped' category if needed
    if pd.api.types.is_categorical_dtype(adata.obs[roi_col]):
        if "Unmapped" not in adata.obs[roi_col].cat.categories:
            adata.obs[roi_col] = adata.obs[roi_col].cat.add_categories(["Unmapped"])
    
    # Replace NaN values
    adata.obs[roi_col] = adata.obs[roi_col].fillna("Unmapped")
    
    # Replace empty strings or whitespace-only strings
    empty_mask = adata.obs[roi_col].astype(str).str.strip() == ""
    adata.obs.loc[empty_mask, roi_col] = "Unmapped"

def assign_glia_neuron(adata, class_col='class_name', new_col='glia-neuron'):
    """
    Assigns each nucleus as 'glia', 'neuron', or 'Unmapped' based on its class_name.
    Adds the results to a new column in adata.obs.

    Parameters:
    - adata: AnnData object
    - class_col: column name in .obs with class annotations (default 'class_name')
    - new_col: new column name to store glia/neuron/unmapped assignment
    """

    neuron_classes = set([
        "01 IT-ET Glut", "02 NP-CT-L6b Glut", "03 OB-CR Glut", "04 DG-IMN Glut",
        "05 OB-IMN GABA", "06 CTX-CGE GABA", "07 CTX-MGE GABA", "08 CNU-MGE GABA",
        "09 CNU-LGE GABA", "10 LSX GABA", "11 CNU-HYa GABA", "12 HY GABA",
        "13 CNU-HYa Glut", "14 HY Glut", "15 HY Gnrh1 Glut", "16 HY MM Glut",
        "17 MH-LH Glut", "18 TH Glut", "19 MB Glut", "20 MB GABA", "21 MB Dopa",
        "22 MB-HB Sero", "23 P Glut", "24 MY Glut", "25 Pineal Glut", "26 P GABA",
        "27 MY GABA", "28 CB GABA", "29 CB Glut"
    ])

    glia_classes = set([
        "30 Astro-Epen", "31 OPC-Oligo", "32 OEC", "33 Vascular", "34 Immune"
    ])

    def assign_label(class_name):
        if pd.isna(class_name):
            return "Unmapped"
        elif class_name in neuron_classes:
            return "neuron"
        elif class_name in glia_classes:
            return "glia"
        else:
            return "Unmapped"

    adata.obs[new_col] = adata.obs[class_col].apply(assign_label)
    
# BATCH CORRECTION VIA HARMONY

import scanpy as sc
import harmonypy as hm
import anndata

def batch_correct_harmony(adata1, adata2, output_file=None, return_data=True, n_top_genes=2000):
    """
    Perform Harmony batch correction on two AnnData objects.

    Parameters
    ----------
    adata1 : AnnData
        First dataset.
        adata1 = sc.read_h5ad('dataset1.h5ad')
    adata2 : AnnData
        Second dataset.
        adata2 = sc.read_h5ad('dataset2.h5ad')
    output_file : str or None
        If specified, saves the corrected AnnData to this file.
    return_data : bool
        Whether to return the corrected AnnData object.
    n_top_genes : int
        Number of highly variable genes to keep for PCA.

    Returns
    -------
    AnnData (optional)
        Batch-corrected combined dataset.
    """

    # Annotate batches
    adata1.obs['batch'] = 'batch1'
    adata2.obs['batch'] = 'batch2'

    # Concatenate
    adata = adata1.concatenate(adata2, batch_key='batch', index_unique=None)

    # Preprocessing
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, subset=True)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver='arpack')

    # Run Harmony
    ho = hm.run_harmony(adata.obsm['X_pca'], adata.obs, 'batch')
    adata.obsm['X_pca_harmony'] = ho.Z_corr.T

    # Neighborhood graph and UMAP using corrected PCA
    sc.pp.neighbors(adata, use_rep='X_pca_harmony')
    sc.tl.umap(adata)

    # Save if requested
    if output_file is not None:
        adata.write(output_file)

    if return_data:
        return adata


