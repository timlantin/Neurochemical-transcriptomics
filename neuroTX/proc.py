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