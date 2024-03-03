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
exp_data_dir <- getwd()
ref_data_dir <- getwd()
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
})

umi_cutoff = 200;

# Load the data
exp_data <- readRDS(file.path(exp_data_dir, "genes_seurat_object_mapped.RDS"))
allen_reference <- readRDS(file.path(ref_data_dir, "allen_cortex.rds"))


# Clean up the EasySci experimental dataset
exp_data[["percent.mt"]] <- PercentageFeatureSet(exp_data, pattern = "^mt-")
data <- subset(exp_data, subset = nFeature_RNA > umi_cutoff & nFeature_RNA < 10000 & percent.mt < 10 & Sample_ID != "NA")

allen_reference$dataset <- 'allen_reference'
data$dataset <- 'experiment_data_CSQW001'

combined_seurat <- merge(x = allen_reference, y = data, add.cell.ids = c("allen", "CSQW001"), project = "CombinedData")
saveRDS(combined_seurat, file.path("intermediate_outputs",file = "merged_reference_CSQW001easySci_data_200umi_unproc.rds"))

