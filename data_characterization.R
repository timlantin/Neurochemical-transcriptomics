# Written CS 2024
# edited by GG 2024
# edited by TL 2024

# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info[["nodename"]]

###### Begin by setting appropriate paths ####################################
work_dir = "G:\\.shortcut-targets-by-id\\1EjmsLGo9MNBa0W1wG2IrXxZlq4EymjG_\\genes"
if(computer_name == "BETADROID") {
  work_dir <- "G:\\My Drive\\Projects\\Project_Neurodynamic-Control\\Processed-Sequencing-Data\\2024-01-17_CSQW001\\outs_3323_paired_end_gencode\\report\\out\\genes"
} else if(computer_name == "veldt") {
  work_dir <- "C:\\Users\\stephen\\Desktop\\wd"
} else { 
  print("Computer not recognized.")
}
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
  theme_set(theme_cowplot())
})

# Load the data
data.query <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "mapped_annotated_reference_CSQW001easySci_data_200umi_query.rds"))
#data <- subset(data, !is.na(predicted.subclass) & predicted.subclass != "NA")
#data <- subset(data, !is.na(predicted.subclass.score) & predicted.subclass.score > 0.50)

data.ref <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "mapped_annotated_reference_CSQW001easySci_data_200umi_ref.rds"))


p1 <- DimPlot(data.ref, reduction = "umap", group.by = "subclass", label = TRUE, label.size = 3,
              repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(data.query, reduction = "ref.umap", group.by = "predicted.subclass", label = TRUE,
              label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
p1 + p2

####DGE Analysis (WORK IN PROGRESS)####

# Install and load DESeq2 package if not already installed
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  install.packages("DESeq2")
}
library(DESeq2)

# Create DESeq2 datasets
dds.query <- DESeqDataSetFromMatrix(countData = data.query,
                                    colData = NULL,
                                    design = ~ 1)

dds.ref <- DESeqDataSetFromMatrix(countData = data.ref,
                                  colData = NULL,
                                  design = ~ 1)

# Check sample names and order
all(rownames(data.query) == colnames(data.query))  # Should return TRUE
all(rownames(data.ref) == colnames(data.ref))      # Should return TRUE

# Set sample condition
colData(dds.query)$condition <- "query"
colData(dds.ref)$condition <- "ref"

# Combine datasets
dds <- DESeqDataSet(merge(dds.query, dds.ref), design = ~ condition)

# Run differential expression analysis
dds <- DESeq(dds)

# Get differential expression results
res <- results(dds)

# Summarize the results (adjust p-values and log2 fold changes)
summary(res)

# Visualize results, for example, plot MA plot
plotMA(res)


























# #_____________________________________________________________________________________________________________________________________________________________

# # Function to analyze and visualize gene expression by subclass on a single plot
# analyzeGeneExpression <- function(data, gene_name, threshold) {
#   # Define the specific subclasses of interest
#   subclasses <- c("L2/3 IT", "L4", "L5b", "L6IT", "L6CT", "Pvalb")
#   high_expression_cells <- FetchData(data, gene_name) > threshold
#   data_filtered <- subset(data, cells = which(high_expression_cells), drop=FALSE)
#   data_filtered <- subset(data_filtered, subset = predicted.subclass %in% subclasses, drop=FALSE)
#   p1 <- VlnPlot(data_filtered, features = gene_name, group.by = "predicted.subclass", pt.size = 0) + NoLegend() + ggtitle("EasySci Data")
#   data_ref_filtered <- subset(data.ref, subset = predicted.subclass %in% subclasses, drop=FALSE)
#   p2 <- VlnPlot(data_ref_filtered, features = gene_name, group.by = "predicted.subclass", pt.size = 0) + NoLegend() + ggtitle("Allen Cell Atlas Data")
#   combined_plot <- p1 + p2 + plot_layout(guides = 'collect')
#   print(combined_plot)
# }

# analyzeGeneExpression(data, "Slc17a7", 0.0001)
# analyzeGeneExpression(data, "Grin1", 0.0001)
# analyzeGeneExpression(data, "Adrb1", 0.0001)

# # Violin plot to sanity check data
# VlnPlot(data, c("Sst"), group.by = "predicted.subclass")
# VlnPlot(data, c("Pvalb"), group.by = "predicted.subclass")
# VlnPlot(data, c("Slc32a1"), group.by = "predicted.subclass")
# VlnPlot(data, c("Gfap"), group.by = "predicted.subclass")
# VlnPlot(data, c("Slc17a7"), group.by = "predicted.subclass")
# # Noradrenergic receptors
# threshold <- 0.001
# high_expression_cells <- FetchData(data, "Vip") > threshold
# data_filtered <- subset(data, cells = which(high_expression_cells))
# VlnPlot(data, c("Vip"), group.by = "predicted.subclass")
# VlnPlot(data.ref, c("Vip"), group.by = "predicted.subclass")


# VlnPlot(data, c("Adrb2"), group.by = "predicted.subclass")
# VlnPlot(data, c("Adrb3"), group.by = "predicted.subclass")
# VlnPlot(data, c("Adra1a"), group.by = "predicted.subclass")
# VlnPlot(data, c("Adra1b"), group.by = "predicted.subclass")

# high_expression_cells <- FetchData(data, "Adra2a") > threshold
# data_filtered <- subset(data, cells = which(high_expression_cells))
# VlnPlot(data_filtered, c("Adra2a"), group.by = "predicted.subclass")
# VlnPlot(data.ref, c("Adra2a"), group.by = "predicted.subclass")



# VlnPlot(data, c("Fos"), group.by = "predicted.subclass")
# VlnPlot(data, c("Jun"), group.by = "predicted.subclass")


# FeaturePlot(combined_seurat, features = c("Slc17a7"), split.by = "dataset", max.cutoff = 3, cols = c("grey","red"), reduction = "umap")



# data <- data@meta.data$prediction.score >= 0.8 &
#                                    !is.na(data@meta.data$predicted.subclass), ]

