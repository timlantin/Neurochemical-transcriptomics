"""
Figure 4: Adrenergic receptor subtype expression across classes.

Violin plots of gene expression for specified genes across cell classes.
"""

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import seaborn as sns

### ----- FIGURE 4: ADRENERGIC RECEPTOR SUBTYPE EXPRESSION ACROSS CLASSES ----- ###


def gene_expression_class(adata, gene_names, excluded_classes=None):
    fig, axes = plt.subplots(len(gene_names), 1, figsize=(24, 2 * len(gene_names)), sharex=True)
    plt.subplots_adjust(hspace=0.3)  # <-- Add vertical space between subplots

    if not isinstance(gene_names, list):
        raise ValueError("gene_names must be a list of gene names.")
    if 'class_color' not in adata.obs.columns:
        raise ValueError("adata.obs must contain a 'class_color' column.")
    if isinstance(excluded_classes, str):
        excluded_classes = [excluded_classes]

    all_expression_data = []
    class_order_all = []

    for i, gene_name in enumerate(gene_names):
        if gene_name not in adata.var_names:
            raise ValueError(f"Gene '{gene_name}' not found in the dataset.")
        
        gene_expression = adata[:, gene_name].X
        if not isinstance(gene_expression, np.ndarray):
            gene_expression = gene_expression.toarray().flatten()
        else:
            gene_expression = gene_expression.flatten()
        
        plot_data = pd.DataFrame({
            "Gene_Expression": gene_expression,
            "Class_Name": adata.obs["class_name"].values,
            "Class_Color": adata.obs["class_color"].values
        })

        if excluded_classes is not None:
            plot_data = plot_data[~plot_data["Class_Name"].isin(excluded_classes)]

        plot_data = plot_data[plot_data["Gene_Expression"] > 0]
        plot_data["Gene_Name"] = gene_name
        all_expression_data.append(plot_data[["Gene_Name", "Class_Name", "Gene_Expression"]])

        if i == 0:
            class_order_all = plot_data["Class_Name"].value_counts().index.tolist()

        class_color_df = plot_data[["Class_Name", "Class_Color"]].drop_duplicates()
        class_to_color = dict(zip(class_color_df['Class_Name'], class_color_df['Class_Color']))
        palette = {cls: class_to_color.get(cls, '#333333') for cls in class_order_all}

        ax = axes[i] if len(gene_names) > 1 else axes
        sns.violinplot(
            x="Class_Name", y="Gene_Expression", data=plot_data,
            order=class_order_all, inner=None, common_norm=True,
            density_norm="width", bw_adjust=1, palette=palette, ax=ax
        )
        sns.stripplot(
            x="Class_Name", y="Gene_Expression", data=plot_data,
            order=class_order_all, color="black", size=0,
            jitter=True, alpha=0.6, ax=ax
        )

        ax.set_ylabel(f"{gene_name}")
        #ax.set_ylabel("")
        ax.set_xlabel("")
        ax.tick_params(axis='x', labelbottom=(i == len(gene_names) - 1))
        ax.set_ylim(0, 3)
        ax.set_yticks([0, 3])  # <-- Only show "0" and "10"

        # Remove top and right spines
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # Remove bottom spine for all but last subplot
        if i != len(gene_names) - 1:
            ax.spines['bottom'].set_visible(False)
            ax.tick_params(axis='x', bottom=False)

    plt.xticks(rotation=45, ha='right')
    #plt.tick_params(axis='x', labelbottom=False)
    plt.savefig("manuscript_4.svg", format="svg")
    plt.show()

    combined_df = pd.concat(all_expression_data, ignore_index=True)
    pivoted = combined_df.groupby(["Class_Name", "Gene_Name"])["Gene_Expression"].mean().unstack()
    pivoted = pivoted.loc[class_order_all]
    return pivoted.transpose()

