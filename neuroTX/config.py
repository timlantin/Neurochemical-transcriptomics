"""
Data file configuration and loading.

Add your machine's hostname and data path as an elif clause below.
"""

import os
import scanpy as sc

_hostname = os.uname().nodename

if _hostname == "BetaDroid":
    DATA_FILE = "/mnt/a/local_seq_data/20241006_AV100007_CSQW002_CSQW003_combined/processed_neurochemical_transcriptomics/out/preproc_adata.h5ad"
elif "notinventedhere" in _hostname:
    DATA_FILE = "/Users/timothylantin/Desktop/scripts/lc_stim_full/preproc_adata_200.h5ad"
else:
    DATA_FILE = "FILEPATH"


def load_adata():
    """Load the preprocessed AnnData object."""
    return sc.read_h5ad(DATA_FILE)
