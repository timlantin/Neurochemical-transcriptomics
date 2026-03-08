"""
Figure generation for Neurochemical-transcriptomics.

This module re-exports all figure functions from their respective submodules
so that existing notebook imports (``from neuroTX import fig``) continue to
work without modification.

Submodules
----------
fig_composition : Figure 2 — class, region, and neurotransmitter composition
fig_qc          : Figure 3 — UMI and gene count distributions
fig_receptors   : Figure 4 — adrenergic receptor expression
fig_deg         : Figures 5/6 — differential gene expression
fig_gsea        : Figure 7 — gene set enrichment analysis
fig_supplementary : Supplementary figures
config          : Data file paths and loading
"""

# Data loading (backwards-compatible)
from .config import load_adata  # noqa: F401

# Figure 2: Composition
from .fig_composition import (  # noqa: F401
    class_composition,
    class_composition_percentage,
    neurotransmitter_composition,
    neurotransmitter_composition_percentage,
    region_composition,
    region_composition_all_labels,
    region_composition_all_labels_percentage,
    region_composition_percentage,
)

# Figure 3: QC distributions
from .fig_qc import (  # noqa: F401
    umi_feature_class,
    umi_feature_region,
    umi_feature_treatment,
)

# Figure 4: Receptor expression
from .fig_receptors import gene_expression_class  # noqa: F401

# Figures 5/6: DEG
from .fig_deg import (  # noqa: F401
    calculate_figsize,
    deg_class_summary,
    deg_neurotransmitter_summary,
    region_proportion_class,
    region_proportion_neurotransmitter,
    treatment_proportion_class,
    treatment_proportion_neurotransmitter,
)

# Figure 7: GSEA
from .fig_gsea import (  # noqa: F401
    go_class,
    go_heatmap_clustered,
)

# Supplementary
from .fig_supplementary import (  # noqa: F401
    combined_gene_expression_plots,
    gene_expression_treatment,
    percent_nuclei_summary,
    top_deg_adr_rec,
)
