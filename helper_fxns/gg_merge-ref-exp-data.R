# Get the system information
sys_info <- Sys.info()
computer_name <- sys_info["nodename"]

###### Begin by setting appropriate paths ####################################
work_dir = "G:\\.shortcut-targets-by-id\\1EjmsLGo9MNBa0W1wG2IrXxZlq4EymjG_\\genes\\intermediate_outputs"
if(computer_name == "BETADROID") {
  work_dir <- "G:\\My Drive\\#Projects\\Project_Neurodynamic-Control\\Processed-Sequencing-Data\\2024-01-17_CSQW001\\outs_3323_paired_end_gencode\\report\\out\\genes\\intermediate_outputs"}
setwd(work_dir)
exp_data_dir <- work_dir
ref_data_dir <- getwd()
##############################################################################

# Load the data
data <- readRDS(file.path(exp_data_dir, "gg_easySci_data.rds"))
allen_reference <- readRDS(file.path(ref_data_dir, "gg_allen_reference.rds"))

allen_reference$dataset <- 'allen_reference'
data$dataset <- 'data'

combined_seurat <- merge(x = allen_reference, y = data, add.cell.ids = c("allen", "CSQW001"), project = "CombinedData")
saveRDS(combined_seurat, file = "gg_reference_CSQW001easySci_data.rds")