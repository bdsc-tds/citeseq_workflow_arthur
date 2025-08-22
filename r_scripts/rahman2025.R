args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
results_dir <- args[2]

source("r_scripts/utils.R")

library(Seurat)
library(stringr)



# NOT FINISHED


rna_counts <- NULL
adt_counts <- NULL
metadata <- data.frame()
for (file in list.files(file.path(data_dir, 'counts'), full.names = TRUE)) {
  filename <- basename(file)
  batch <- str_extract(filename, "(?<=_)IOF+[0-9]+(?=_)")
  sample <- str_extract(filename, "(?<=_)[0-9]+(?=_filtered)")
  
  data <- Read10X_h5(file)
  rna <- data$`Gene Expression`
  adt <- data$`Custom`
  
  new_barcodes <- paste0(batch, "_", sample, "_", colnames(rna))
  colnames(rna) <- new_barcodes
  colnames(adt) <- new_barcodes
  
  rna_counts <- cbind(rna_counts, rna)
  adt_counts <- cbind(adt_counts, adt)
  
  temp_metadata <- data.frame(
    barcode = new_barcodes,
    batch = batch,
    sample = sample
  )
  
  metadata <- rbind(metadata, temp_metadata)
}

rna <- CreateSeuratObject(counts=rna_counts, assay = "RNA")
adt <- CreateSeuratObject(counts=adt_counts, assay = "ADT")

# Make sure both objects contain the same cells
common_cells <- intersect(colnames(rna), colnames(adt))

# Subset both objects to the common cells and enforce the same order
rna <- subset(rna, cells = common_cells)
adt <- subset(adt, cells = common_cells)
adt <- adt[, common_cells]  # just to be extra sure on order
metadata <- metadata[common_cells,]

rna_metadata <- cbind(rna@meta.data, metadata)
rna@meta.data <- rna_metadata
adt_metadata <- cbind(adt@meta.data, metadata)
adt@meta.data <- adt_metadata

rna <- PercentageFeatureSet(rna, pattern = "^MT-", col.name = "percent.mt")
rna <- PercentageFeatureSet(rna, pattern = "^RP[SL]", col.name = "percent.ribo")
rna <- PercentageFeatureSet(rna, pattern = "^HB[AG]", col.name = "percent.globin")

save_seurat_and_h5(rna, results_dir, "RNA", "raw", "counts")
save_seurat_and_h5(adt, results_dir, "ADT", "raw", "counts")

rna <- subset(rna, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & nCount_RNA < 20000 & percent.mt < 10 & percent.ribo < 40)
adt <- subset(adt, cells = colnames(rna))

save_seurat_and_h5(rna, results_dir, "RNA", "filtered", "counts")
save_seurat_and_h5(adt, results_dir, "ADT", "filtered", "counts")

rna <- NormalizeData(rna)
rna <- DietSeurat(rna, counts = FALSE)

save_seurat_and_h5(rna, results_dir, "RNA", "filtered_normalized", "data")
