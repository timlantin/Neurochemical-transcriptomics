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
merged_data <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "merged_mapped_annotated_reference_CSQW001easySci_data_200umi.rds"))

merged_data <- NormalizeData(merged_data)
merged_data <- FindVariableFeatures(merged_data)
merged_data <- ScaleData(merged_data)
merged_data <- RunPCA(merged_data)
merged_data <- FindNeighbors(merged_data, dims = 1:30, reduction = "pca")
merged_data <- FindClusters(merged_data, resolution = 2, cluster.name = "unintegrated_clusters")

merged_data <- RunUMAP(merged_data, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(merged_data, reduction = "umap.unintegrated", group.by = c("dataset", "predicted.subclass"))


merged_data <- IntegrateLayers(object = merged_data, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",
                        verbose = TRUE)

# re-join layers after integration
merged_data[["RNA"]] <- JoinLayers(merged_data[["RNA"]])

merged_data <- FindNeighbors(merged_data, reduction = "integrated.cca", dims = 1:30)
merged_data <- FindClusters(merged_data, resolution = 1)

DimPlot(ifnb, reduction = "umap", group.by = c("dataset", "subcluster"))







aggregate <- AggregateExpression(merged_data, group.by = c("predicted.subclass", "dataset"), return.seurat = TRUE)

p1 <- CellScatter(aggregate, "allen cortex reference", "EasySci LC stim")
p2 <- LabelPoints(plot = p1, points = genes.to.label, repel = TRUE)

p3 <- CellScatter(aggregate_ifnb, "CD4 Naive T_CTRL", "CD4 Naive T_STIM", highlight = genes.to.label)
p4 <- LabelPoints(plot = p3, points = genes.to.label, repel = TRUE)

p2 + p4
