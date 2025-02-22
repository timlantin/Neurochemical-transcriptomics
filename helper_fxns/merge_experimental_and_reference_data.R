# Written CS 2023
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
ref_data_dir <- "B://local_seq_data//reference_data"
##############################################################################

# Load necessary libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

umi_cutoff = 200;

# Load the data
exp_data <- readRDS(file.path(exp_data_dir, "genes.RDS"))
allen_cortex <- readRDS(file.path(ref_data_dir, "allen_cortex.rds"))


# Clean up the EasySci experimental dataset
exp_data[["percent.mt"]] <- PercentageFeatureSet(exp_data, pattern = "^mt-")
data <- subset(exp_data, subset = nFeature_RNA > umi_cutoff & nFeature_RNA < 100000 & percent.mt < 10 & Sample_ID != "NA")

allen_cortex$dataset <- 'allen_cortex'
data$dataset <- 'experiment_data_CSQW003_2'

combined_seurat <- merge(x = allen_cortex, y = data, add.cell.ids = c("allen", "CSQW003_2"), project = "CombinedData")
saveRDS(combined_seurat, file.path("intermediate_outputs",file = "merged_reference_CSQW003_2_easySci_data_200umi_unproc.rds"))

