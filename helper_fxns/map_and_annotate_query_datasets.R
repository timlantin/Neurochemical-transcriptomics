# Written CS 2023
# edited by GG 2024

# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info["nodename"]

###### Begin by setting appropriate paths ####################################
work_dir = "G:\\.shortcut-targets-by-id\\1EjmsLGo9MNBa0W1wG2IrXxZlq4EymjG_\\genes"
if(computer_name == "BETADROID") {
  work_dir <- "G:\\My Drive\\Projects\\Project_Neurodynamic-Control\\Processed-Sequencing-Data\\2024-01-17_CSQW001\\outs_3323_paired_end_gencode\\report\\out\\genes"}
setwd(work_dir)
exp_data_dir <- getwd()
ref_data_dir <- getwd()
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

# Load the data
merged_data <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "merged_reference_CSQW001easySci_data_200umi_unproc.rds"))
DefaultAssay(merged_data) <- "RNA"

# Use the allen brain atlas reference data
data.ref <- subset(merged_data, dataset %in% c("allen_reference"))

# pre-process dataset (without integration)
data.ref <- NormalizeData(data.ref)
data.ref <- FindVariableFeatures(data.ref)
data.ref <- ScaleData(data.ref)
data.ref <- RunPCA(data.ref)
data.ref <- FindNeighbors(data.ref, dims = 1:30)
data.ref <- FindClusters(data.ref)

data.ref <- RunUMAP(data.ref, dims = 1:30)
DimPlot(data.ref, group.by = c("subclass", "dataset"))


# select the easysci data for the query dataset
data.query <- subset(merged_data, dataset %in% c("experiment_data_CSQW001"))
data.query <- NormalizeData(data.query)
data.anchors <- FindTransferAnchors(reference = data.ref, query = data.query, dims = 1:30,
                                        reference.reduction = "pca")
predictions <- TransferData(anchorset = data.anchors, refdata = data.ref$subclass, dims = 1:30)
data.query <- AddMetaData(data.query, metadata = predictions)

table(data.query$predicted.id)

#VlnPlot(data.query, c('Slc17a7','Slc32a1'), group.by = "predicted.id")


# Unimodal UMAP projections
data.ref <- RunUMAP(data.ref, dims = 1:30, reduction = "pca", return.model = TRUE)
data.query <- MapQuery(anchorset = data.anchors, reference = data.ref, query = data.query,
                           refdata = list(subclass = "subclass"), reference.reduction = "pca", reduction.model = "umap")
data.query_cutoff <- subset(data.query, !is.na(predicted.subclass.score) & predicted.subclass.score > 0.50)

p1 <- DimPlot(data.ref, reduction = "umap", group.by = "subclass", label = TRUE, label.size = 3,
              repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(data.query_cutoff, reduction = "ref.umap", group.by = "predicted.subclass", label = TRUE,
              label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
p1 + p2

data.ref$predicted.subclass <- data.ref$subclass
combined_seurat <- merge(x = data.ref, y = data.query, project = "MergedMappedAnnotatedData")

if(TRUE) {
  saveRDS(data.ref, file.path("intermediate_outputs",file = "mapped_annotated_reference_CSQW001easySci_data_200umi_ref.rds"))
  saveRDS(data.query, file.path("intermediate_outputs",file = "mapped_annotated_reference_CSQW001easySci_data_200umi_query.rds"))
  saveRDS(combined_seurat, file.path("intermediate_outputs",file = "merged_mapped_annotated_reference_CSQW001easySci_data_200umi.rds"))}
