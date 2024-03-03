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

# Load the data
merged_data <- readRDS(file.path(exp_data_dir, "intermediate_outputs", "merged_reference_CSQW001easySci_data_200umi_unproc.rds"))

# Use the allen brain atlas reference data
data.ref <- subset(merged_data, dataset %in% c("allen_reference"))

