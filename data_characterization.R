# Written CS 2024
# edited by GG 2024

# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info["nodename"]

###### Begin by setting appropriate paths ####################################
#work_dir = "B://local_seq_data//CSQW003_2//processed_neurochemical_transcriptomics//out"
if(computer_name == "BETADROID") {
  work_dir <- "B://local_seq_data//CSQW003_2//processed_neurochemical_transcriptomics//out"}
setwd(work_dir)
exp_data_dir <- getwd()
ref_data_dir <- getwd()
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  library(patchwork)
  library(multtest)
  library(metap)
  theme_set(theme_cowplot())
})

# Load the data
data.query <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "mapped_annotated_reference_CSQW003_2_easySci_data_200umi_query.rds"))
data.query.filtered <- subset(data.query, !is.na(predicted.subclass) & predicted.subclass != "NA")
data.query.filtered <- subset(data.query, !is.na(predicted.subclass.score) & predicted.subclass.score > 0.75)

data.ref <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "mapped_annotated_reference_CSQW003_2_easySci_data_200umi_ref.rds"))

data.integrated <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "integrated_annotated_reference_CSQW001easySci_data_200umi.rds"))
#data.integrated <- subset(data.integrated, !is.na(predicted.subclass) & predicted.subclass != "NA")
#data.query.filtered <- subset(data.query, !is.na(predicted.subclass.score) & predicted.subclass.score > 0.50)


p1 <- DimPlot(data.ref, reduction = "umap", group.by = "subclass", label = TRUE, label.size = 3,
              repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(data.query.filtered, reduction = "ref.umap", group.by = "predicted.subclass", label = TRUE,
              label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
p1 + p2


DimPlot(data.integrated, reduction = "umap", group.by = c("dataset", "seurat_clusters"))
DimPlot(data.integrated, reduction = "umap", group.by = c("subclass"))
DimPlot(data.integrated, reduction = "umap", group.by = c("subclass","seurat_clusters"), label = TRUE)


DimPlot(data.integrated, reduction = "umap", split.by = "dataset")

#Idents(data.integrated) <- "seurat_annotations"
Idents(data.integrated)

#cluster_labels <- c("0","L6 IT 1", "2", "L2/3 IT", "L4", "Pvalb", "Vip 1", "L6 CT", "Sst 1", "Meis2", "L6 IT 2", "11", "Astro", "Lamp5 1", "14", "L5 PT", "Peri", "Vip 2", "L6b", "NP", "Lamp5 2", "Sst 2", "Oligo", "Macrophage 1", "24", "25", "Vip 3", "Macrophage 2", "28", "29", "30", "31", "SMC")

default_labels <- as.character(0:32)
cluster_labels <- setNames(default_labels, default_labels)
new_labels <- c(
  "0" = "0", "1" = "L6 IT 1", "2" = "2", "3" = "L2/3 IT",
  "4" = "L4", "5" = "Pvalb", "6" = "Vip 1", "7" = "L6 CT",
  "8" = "Sst 1", "9" = "Meis2", "10" = "L6 IT 2", "11" = "11",
  "12" = "Astro", "13" = "Lamp5 1", "14" = "14", "15" = "L5 PT",
  "16" = "Peri", "17" = "Vip 2", "18" = "L6b", "19" = "NP",
  "20" = "Lamp5 2", "21" = "Sst 2", "22" = "Oligo", "23" = "Macrophage 1",
  "24" = "24", "25" = "25", "26" = "Vip 3", "27" = "Macrophage 2",
  "28" = "28", "29" = "29", "30" = "30", "31" = "31", "32" = "SMC"
)

cluster_labels[names(new_labels)] <- new_labels
data.integrated <- RenameIdents(data.integrated, cluster_labels)


#Idents(data.integrated) <- factor(Idents(data.integrated), levels =cluster_labels)

markers.to.plot <- c(
  # L6 IT (Layer 6 Intratelencephalic)
  "Slc17a7", "Ctgf",
  # L2/3 (Layer 2/3)
  "Cux2", 
  # L4 (Layer 4)
  "Rorb", "Scnn1a",
  # Pvalb (Parvalbumin Interneurons)
  "Pvalb",
  # Vip 1 (Vasoactive Intestinal Peptide Interneurons, Type 1)
  "Vip", "Chat",
  # L6 CT (Layer 6 Corticothalamic)
  "Foxp2",
  # Sst 1 (Somatostatin Interneurons, Type 1)
  "Sst"
)

DotPlot(data.integrated, features = markers.to.plot, cols = c("blue", "red"), dot.scale = 8, split.by = "dataset") +
  RotatedAxis()


AR.markers.to.plot <- c(
  # Alpha-1 adrenergic receptors
  "Adra1a", "Adra1b", "Adra1d",
  
  # Alpha-2 adrenergic receptors
  "Adra2a", "Adra2b", "Adra2c",
  
  # Beta adrenergic receptors
  "Adrb1", "Adrb2", "Adrb3"
)

DotPlot(data.integrated, features = AR.markers.to.plot, cols = c("blue", "red"), dot.scale = 8, split.by = "dataset") +
  RotatedAxis()

ChR.markers.to.plot <- c(
  # Muscarinic cholinergic receptors
  "Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5",
  
  # Nicotinic cholinergic receptor subunits (major)
  "Chrna1", "Chrna2", "Chrna3", "Chrna4", "Chrna5", "Chrna6", "Chrna7", "Chrna9", "Chrna10",
  "Chrnb1", "Chrnb2", "Chrnb3", "Chrnb4"
)

DotPlot(data.integrated, features = ChR.markers.to.plot, cols = c("blue", "red"), dot.scale = 8, split.by = "dataset") +
  RotatedAxis()


DR.markers.to.plot <- c(
  # Dopamine receptors
  "Drd1", "Drd2", "Drd3", "Drd4", "Drd5"
)

DotPlot(data.integrated, features = DR.markers.to.plot, cols = c("blue", "red"), dot.scale = 8, split.by = "dataset") +
  RotatedAxis()


HTR.markers.to.plot <- c(
  # Serotonin (5-HT) receptors
  "Htr1a", "Htr1b", "Htr1d", "Htr1e", "Htr1f",
  "Htr2a", "Htr2b", "Htr2c",
  "Htr3a", "Htr3b",
  "Htr4", "Htr5a", "Htr5b", "Htr6", "Htr7"
)

DotPlot(data.integrated, features = HTR.markers.to.plot, cols = c("blue", "red"), dot.scale = 8, split.by = "dataset") +
  RotatedAxis()

BrainCell.markers.to.plot <- c(
  # Neurons (general neuronal markers)
  "Rbfox3", "Syp",
  
  # Excitatory Neurons (e.g., glutamatergic)
  "Slc17a7", "Slc17a6",
  
  # Inhibitory Neurons (e.g., GABAergic)
  "Gad1", "Gad2",
  
  # Astrocytes
  "Aldh1l1", "Gfap",
  
  # Oligodendrocytes
  "Mog", "Mbp",
  
  # Microglia
  "Cx3cr1", "P2ry12",
  
  # Endothelial Cells (Blood-brain barrier)
  "Cldn5", "Pecam1",
  
  # Pericytes
  "Pdgfrb", "Anpep"
)

DotPlot(data.integrated, features = BrainCell.markers.to.plot, cols = c("blue", "red"), dot.scale = 4, split.by = "dataset") +
  RotatedAxis() + NoLegend()











#_____________________________________________________________________________________________________________________________________________________________

# Function to analyze and visualize gene expression by subclass on a single plot
analyzeGeneExpression <- function(data, gene_name, threshold) {
  # Define the specific subclasses of interest
  subclasses <- c("L2/3 IT", "L4", "L5b", "L6IT", "L6CT", "Pvalb")
  high_expression_cells <- FetchData(data, gene_name) > threshold
  data_filtered <- subset(data, cells = which(high_expression_cells), drop=FALSE)
  data_filtered <- subset(data_filtered, subset = predicted.subclass %in% subclasses, drop=FALSE)
  p1 <- VlnPlot(data_filtered, features = gene_name, group.by = "predicted.subclass", pt.size = 0) + NoLegend() + ggtitle("EasySci Data")
  data_ref_filtered <- subset(data.ref, subset = predicted.subclass %in% subclasses, drop=FALSE)
  p2 <- VlnPlot(data_ref_filtered, features = gene_name, group.by = "predicted.subclass", pt.size = 0) + NoLegend() + ggtitle("Allen Cell Atlas Data")
  combined_plot <- p1 + p2 + plot_layout(guides = 'collect')
  print(combined_plot)
}

data <- data.query.filtered
analyzeGeneExpression(data, "Slc17a7", 0.0001)
analyzeGeneExpression(data, "Grin1", 0.0001)

analyzeGeneExpression(data, "Adrb1", 0.0001)
analyzeGeneExpression(data, "Adra1b", 0.0001)


# Violin plot to sanity check data
VlnPlot(data, c("Sst"), group.by = "predicted.subclass")
VlnPlot(data, c("Pvalb"), group.by = "predicted.subclass")
VlnPlot(data, c("Slc32a1"), group.by = "predicted.subclass")
VlnPlot(data, c("Gfap"), group.by = "predicted.subclass")
VlnPlot(data, c("Slc17a7"), group.by = "predicted.subclass")
# Noradrenergic receptors
threshold <- 0.001
high_expression_cells <- FetchData(data, "Vip") > threshold
data_filtered <- subset(data, cells = which(high_expression_cells))
VlnPlot(data, c("Vip"), group.by = "predicted.subclass")
VlnPlot(data.ref, c("Vip"), group.by = "predicted.subclass")


VlnPlot(data, c("Adrb2"), group.by = "predicted.subclass")
VlnPlot(data, c("Adrb3"), group.by = "predicted.subclass")
VlnPlot(data, c("Adra1a"), group.by = "predicted.subclass", pt.size = 0.0)
VlnPlot(data, c("Adra1b"), group.by = "predicted.subclass", pt.size = 0.0)
VlnPlot(data, c("Adrb1"), group.by = "predicted.subclass", pt.size = 0.0)


high_expression_cells <- FetchData(data, "Adra2a") > threshold
data_filtered <- subset(data, cells = which(high_expression_cells))
VlnPlot(data_filtered, c("Adra2a"), group.by = "predicted.subclass")



VlnPlot(data.ref, c("Adra2a"), group.by = "predicted.subclass")



VlnPlot(data, c("Fos"), group.by = "predicted.subclass")
VlnPlot(data, c("Jun"), group.by = "predicted.subclass")


FeaturePlot(combined_seurat, features = c("Slc17a7"), split.by = "dataset", max.cutoff = 3, cols = c("grey","red"), reduction = "umap")



data <- data@meta.data$prediction.score >= 0.8 &
                                   !is.na(data@meta.data$predicted.subclass), ]





data$celltype.stim <- paste(data$predicted.subclass, data$Treatment, sep = "_")


Lamp5.de <- FindMarkers(data, ident.1 = "Lamp5_RL-LC-Gi-DREADD+CNO", ident.2 = "Lamp5_RL-LC-Gq-DREADD+CNO", ident.3 = "Lamp5_RL-LC-PBS+Saline", min.pct = 0.25)



pseudo_data <- AggregateExpression(data, assays = "RNA", return.seurat = T, group.by = c("Treatment", "Sample_ID", "predicted.subclass"))


tail(Cells(pseudo_data))

pseudo_data$celltype.stim <- paste(pseudo_data$predicted.subclass, pseudo_data$Treatment, sep = "_")


Idents(pseudo_data) <- "celltype.stim"

bulk.Lamp5.de <- FindMarkers(object = pseudo_data, 
                            ident.1 = "L6 IT_RL-LC-Gq-DREADD+CNO", 
                            ident.2 = "L6 IT_RL-LC-Gi-DREADD+CNO",
                            test.use = "DESeq2")
head(bulk.Lamp5.de, n = 15)


DimPlot(data.query, reduction = "ref.umap", group.by = "Sample_ID") +
  ggtitle("UMAP colored by Sample ID and Treatment")


library(dplyr)

Idents(pseudo_data) <- "celltype.stim"

data.markers <- FindAllMarkers(pseudo_data, only.pos = TRUE)

data.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)

data.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 1) %>%
  ungroup() -> top2

DoHeatmap(pseudo_data, features = top2$gene) + NoLegend()
