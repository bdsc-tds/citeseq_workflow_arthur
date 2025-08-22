library(Seurat)
library(Azimuth)
library(SeuratDisk)
library(scCustomize)

run_azimuth_on_dataset <- function(dataset_name, reference = "pbmcref") {
  input_file  <- file.path("results", dataset_name, "RNA", "filtered", "RNA_filtered.rds")
  out_dir     <- file.path("results", dataset_name, "RNA", "azimuth")
  rds_out     <- file.path(out_dir, "RNA_azimuth.rds")
  h5seurat_out <- file.path(out_dir, "RNA_azimuth.h5Seurat")
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  obj <- readRDS(input_file)
  obj <- RunAzimuth(obj, reference = reference)
  
  obj <- DietSeurat(obj, assays = "RNA", dimreducs = "integrated_dr")
  saveRDS(obj, file = rds_out)
  
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  
  obj <- scCustomize::Convert_Assay(obj, convert_to = "V3")
  obj[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
  obj[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)
  
  SeuratDisk::SaveH5Seurat(obj, filename = h5seurat_out, overwrite = TRUE)
  SeuratDisk::Convert(source = h5seurat_out, dest = "h5ad", overwrite = TRUE)
}

datasets <- list("Gildea_2024", "Scott_2021", "Virazels_2025") # Cannot run azimuth on `all3` because it gets an Out of Memory error
for (dataset in datasets) {
  run_azimuth_on_dataset(dataset)
}
