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
