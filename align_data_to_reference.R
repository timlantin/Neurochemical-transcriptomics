# Written CS 2023
# edited by GG 2024

# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info["nodename"]

###### Begin by setting appropriate paths ####################################
work_dir = "G:\\.shortcut-targets-by-id\\1EjmsLGo9MNBa0W1wG2IrXxZlq4EymjG_\\genes"
if(computer_name == "BETADROID") {
  work_dir <- "G:\\My Drive\\#Projects\\Project_Neurodynamic-Control\\Processed-Sequencing-Data\\2024-01-17_CSQW001\\outs_3323_paired_end_gencode\\report\\out\\genes"}
setwd(work_dir)
exp_data_dir <- work_dir
ref_data_dir <- getwd()
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(methods)
  library(Seurat)
  library(patchwork)
})



# Load the data
orig_data <- readRDS(file.path(exp_data_dir, "genes_seurat_object_mapped.RDS"))
allen_reference <- readRDS(file.path(ref_data_dir, "allen_cortex.rds"))


# Clean up the Seurat object
orig_data[["percent.mt"]] <- PercentageFeatureSet(orig_data, pattern = "^mt-")
data <- subset(orig_data, subset = nFeature_RNA > 200 & nFeature_RNA < 10000 & percent.mt < 10 & Sample_ID != "NA")

# Visualize QC metrics as a violin plot
VlnPlot(data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Normalize the data, perform PCA, and cluster the cells (standard analysis)
data <- NormalizeData(data, normalization.method = "LogNormalize", scale.factor = 10000)
data <- FindVariableFeatures(data, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(data), 10) # Identify the 10 most highly variable genes
plot1 <- VariableFeaturePlot(data)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2
all.genes <- rownames(data)
data <- ScaleData(data, features = all.genes)
data <- RunPCA(data, features = VariableFeatures(object = data), npcs = 100)
print(data[["pca"]], dims = 1:5, nfeatures = 5) # Examine and visualize PCA results a few different ways
VizDimLoadings(data, dims = 1:2, reduction = "pca")
DimPlot(data, reduction = "pca") + NoLegend()
DimHeatmap(data, dims = 1, cells = 500, balanced = TRUE)
DimHeatmap(data, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(data, ndims = 100)

# Cluster the cells
data <- FindNeighbors(data, dims = 1:30)
data <- FindClusters(data, resolution = 0.5)
data <- RunUMAP(data, dims = 1:30)

DimPlot(data, reduction = "umap", label = TRUE)
DimPlot(data, reduction = "umap", label = TRUE, group.by = "Fixation")

# Plot common markers to begin to infer cell types and cluster identities
FeaturePlot(data, features = c("Slc17a7")) 
FeaturePlot(data, features = c("Slc32a1"))
FeaturePlot(data, features = c("Gfap"))
FeaturePlot(data, features = c("Sox2"))
FeaturePlot(data, features = c("Cd68"))
FeaturePlot(data, features = c("Olig2"))
FeaturePlot(data, features = c("Dbh"))
FeaturePlot(data, features = c("Pvalb"))
FeaturePlot(data, features = c("Sst"))
FeaturePlot(data, features = c("Vip"))
FeaturePlot(data, features = c("Pcp4"))
FeaturePlot(data, features = c("Th"))



# Working with the Allen reference data

allen_reference <- SCTransform(allen_reference, ncells = 3000, verbose = FALSE) %>%
  RunPCA(verbose = FALSE, npcs = 100) %>%
  RunUMAP(dims = 1:30)

# the annotation is stored in the 'subclass' column of object metadata
DimPlot(allen_reference, group.by = "subclass", label = TRUE)

anchors <- FindTransferAnchors(reference = allen_reference, query = data, normalization.method = "SCT")
predictions.assay <- TransferData(anchorset = anchors, refdata = allen_reference$subclass, prediction.assay = TRUE,
                                  weight.reduction = data[["pca"]], dims = 1:30)

# Assuming the maximum score represents the prediction
# Find the index of the maximum value in each column (cell)
max_index <- apply(predictions.assay@data, 2, which.max)

# Map these indices to the feature names (cell type names)
predicted_classes <- rownames(predictions.assay@data)[max_index]

# Add this vector as a new column to the meta.data of your Seurat object
data$predictions <- predicted_classes

DimPlot(data, reduction = "umap", label = TRUE, group.by = "predictions")

