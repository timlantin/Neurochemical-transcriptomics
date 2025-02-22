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
})

umi_cutoff = 200;

# Load the data
data.query <- readRDS(file.path(exp_data_dir, "genes.RDS"))
data.query[["percent.mt"]] <- PercentageFeatureSet(data.query, pattern = "^mt-")
data.query <- subset(data.query, subset = nFeature_RNA > umi_cutoff & nFeature_RNA < 100000 & percent.mt < 5 & Sample_ID != "NA")


data.ref <- readRDS(file.path(ref_data_dir, "allen_cortex.rds"))

data.ref <- NormalizeData(data.ref, verbose = TRUE)
data.ref <- FindVariableFeatures(data.ref, verbose = TRUE)
data.ref <- ScaleData(data.ref)
data.ref <- RunPCA(data.ref)
data.ref <- FindNeighbors(data.ref, dims = 1:30)
data.ref <- FindClusters(data.ref)

data.ref <- RunUMAP(data.ref, dims = 1:30)
DimPlot(data.ref, group.by = c("subclass"))

#data.ref <- IntegrateLayers(object = data.ref, method = CCAIntegration, orig.reduction = "pca",
#                                new.reduction = "integrated.cca", verbose = FALSE)
#data.ref <- FindNeighbors(data.ref, reduction = "integrated.cca", dims = 1:30)
#data.ref <- FindClusters(data.ref)

data.ref <- RunUMAP(data.ref, dims = 1:30)
DimPlot(data.ref, group.by = c("subclass"))

# select the easysci data for the query dataset
data.query <- NormalizeData(data.query)
options(future.globals.maxSize = 1000 * 1024^2) 
data.anchors <- FindTransferAnchors(reference = data.ref, query = data.query, dims = 1:30, normalization.method = "SCT",
                                    reference.reduction = "pca")
predictions <- TransferData(anchorset = data.anchors, refdata = data.ref$subclass, dims = 1:30)
data.query <- AddMetaData(data.query, metadata = predictions)

table(data.query$predicted.id)



# Unimodal UMAP projections
data.ref <- RunUMAP(data.ref, dims = 1:30, reduction = "pca", return.model = TRUE)
data.query <- MapQuery(anchorset = data.anchors, reference = data.ref, query = data.query,
                       refdata = list(subclass = "subclass"), reference.reduction = "pca", reduction.model = "umap")

data.query_cutoff <- subset(data.query, !is.na(predicted.subclass.score) & predicted.subclass.score > 0.80)

p1 <- DimPlot(data.ref, reduction = "umap", group.by = "subclass", label = TRUE, label.size = 6,
              repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(data.query_cutoff, reduction = "ref.umap", group.by = "predicted.subclass", label = TRUE,
              label.size = 6, pt.size = 1.5, repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
#p1 + p2
p2


groups_to_show <- c("L2/3 IT", "L4", "L5 PT", "L6 CT", "Pvalb", "Sst", "Vip", "Astro")  # Replace with your actual group names
subset_data <- subset(data.query_cutoff, predicted.id %in% groups_to_show)
VlnPlot(subset_data, features = c('Aldh1l1'), group.by = "predicted.id", pt.size = 0) + NoLegend()

data.ref$dataset <- 'allen_cortex'
data.query$dataset <- 'experiment_data_CSQW003_2'

data.ref$predicted.subclass <- data.ref$subclass
combined_seurat <- merge(x = data.ref, y = data.query, add.cell.ids = c("allen", "CSQW003_2"), project = "MergedMappedAnnotatedData")

if(TRUE) {
  saveRDS(data.ref, file.path("intermediate_outputs",file = "mapped_annotated_reference_CSQW003_2_easySci_data_200umi_ref.rds"))
  saveRDS(data.query, file.path("intermediate_outputs",file = "mapped_annotated_reference_CSQW003_2_easySci_data_200umi_query.rds"))
  saveRDS(combined_seurat, file.path("intermediate_outputs",file = "merged_mapped_annotated_reference_CSQW003_2_easySci_data_200umi.rds"))}