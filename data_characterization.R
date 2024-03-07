# Written CS 2024
# edited by GG 2024

# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info["nodename"]

###### Begin by setting appropriate paths ####################################
work_dir = "G:\\.shortcut-targets-by-id\\1EjmsLGo9MNBa0W1wG2IrXxZlq4EymjG_\\genes"
if(computer_name == "BETADROID") {
  work_dir <- "G:\\My Drive\\#Projects\\Project_Neurodynamic-Control\\Processed-Sequencing-Data\\2024-01-17_CSQW001\\outs_3323_paired_end_gencode\\report\\out\\genes"}
setwd(work_dir)
exp_data_dir <- getwd()
ref_data_dir <- getwd()
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  theme_set(theme_cowplot())
})

# Load the data
data <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "merged_mapped_annotated_reference_CSQW001easySci_data_500umi.rds"))
data <- RunUMAP(data, dims = 1:30, reduction = "pca", return.model = TRUE)

# Violin plot to sanity check data
VlnPlot(data, c("Sst"), group.by = "predicted.subclass")
VlnPlot(data, c("Pvalb"), group.by = "predicted.subclass")
VlnPlot(data, c("Slc32a1"), group.by = "predicted.subclass")
VlnPlot(data, c("Gfap"), group.by = "predicted.subclass")
VlnPlot(data, c("Slc17a7"), group.by = "predicted.subclass")
# Noradrenergic receptors
VlnPlot(data, c("Adrb1"), group.by = "predicted.subclass")
VlnPlot(data, c("Adrb2"), group.by = "predicted.subclass")
VlnPlot(data, c("Adrb3"), group.by = "predicted.subclass")
VlnPlot(data, c("Adra1a"), group.by = "predicted.subclass")
VlnPlot(data, c("Adra1b"), group.by = "predicted.subclass")
VlnPlot(data, c("Adra2a"), group.by = "predicted.subclass")

VlnPlot(data, c("Fos"), group.by = "predicted.subclass")
VlnPlot(data, c("Jun"), group.by = "predicted.subclass")


FeaturePlot(data, features = c("Slc17a7"), split.by = "dataset", max.cutoff = 3, cols = c("grey",
                                                                                                    "red"), reduction = "umap")




