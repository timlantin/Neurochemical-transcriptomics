# Written CS 2024
# edited by GG 2024

# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info["nodename"]

###### Begin by setting appropriate paths ####################################
#work_dir = "B://local_seq_data//CSQW003_2//processed_neurochemical_transcriptomics//out"
if(computer_name == "BETADROID") {
  work_dir <- "B://local_seq_data//CSQW003_2//processed_neurochemical_transcriptomics//out"}
#work_dir <- "B://local_seq_data//CSQW001//processed_LCStim_pilot//out"}
setwd(work_dir)
exp_data_dir <- getwd()
ref_data_dir <- "B://local_seq_data//reference_data"
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  theme_set(theme_cowplot())
})

# Load the data
merged_data <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "merged_mapped_annotated_reference_CSQW003_2_easySci_data_200umi.rds"))
DefaultAssay(merged_data) <- "RNA"


merged_data <- NormalizeData(merged_data)
merged_data <- FindVariableFeatures(merged_data)
merged_data <- ScaleData(merged_data)
merged_data <- RunPCA(merged_data)
#-----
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
merged_data <- RunUMAP(merged_data, dims = 1:30, reduction = "integrated.cca")

DimPlot(merged_data, reduction = "umap", split.by = "dataset")

if(TRUE) {
  saveRDS(merged_data, file.path("intermediate_outputs", file = "integrated_annotated_reference_CSQW001easySci_data_200umi.rds"))
}














# Use the allen brain atlas reference data
data.ref <- subset(merged_data, dataset %in% c("allen_reference"))
data.ref <- RunUMAP(data.ref, dims = 1:30)
DimPlot(data.ref, group.by = c("subclass", "dataset"))


# select the easysci data for the query dataset
data.query <- subset(merged_data, dataset %in% c("experiment_data_CSQW001"))
data.anchors <- FindTransferAnchors(reference = data.ref, query = data.query, dims = 1:30,
                                    reference.reduction = "pca")
predictions <- TransferData(anchorset = data.anchors, refdata = data.ref$subclass, dims = 1:30)
data.query <- AddMetaData(data.query, metadata = predictions)

table(data.query$predicted.id)

VlnPlot(data.query, c('Slc17a7','Slc32a1'), group.by = "predicted.id")
#VlnPlot(data, c("Sst"), group.by = "predicted.subclass")

# Unimodal UMAP projections
data.ref <- RunUMAP(data.ref, dims = 1:30, reduction = "pca", return.model = TRUE)
data.query <- MapQuery(anchorset = data.anchors, reference = data.ref, query = data.query,
                       refdata = list(subclass = "subclass"), reference.reduction = "pca", reduction.model = "umap")
data.query_cutoff <- subset(data.query, !is.na(predicted.subclass.score) & predicted.subclass.score > 0.50)

p1 <- DimPlot(data.ref, reduction = "umap", group.by = "subclass", label = TRUE, label.size = 3,
              repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(data.query, reduction = "ref.umap", group.by = "predicted.subclass", label = TRUE,
              label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
p1 + p2

data.ref$predicted.subclass <- data.ref$subclass
combined_seurat <- merge(x = data.ref, y = data.query, project = "IntegratedData")

#DimPlot(combined_seurat, reduction = "umap", group.by = "dataset", label = TRUE, label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Reference annotations")


if(TRUE) {
  saveRDS(data.ref, file.path("intermediate_outputs",file = "mapped_annotated_reference_CSQW001easySci_data_100umi_ref.rds"))
  saveRDS(data.query, file.path("intermediate_outputs",file = "mapped_annotated_reference_CSQW001easySci_data_100umi_query.rds"))
  saveRDS(combined_seurat, file.path("intermediate_outputs",file = "merged_mapped_annotated_reference_CSQW001easySci_data_100umi.rds"))
  }
