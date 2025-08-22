args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
results_dir <- args[2]

source("r_scripts/utils.R")

set.seed(42)

library(Seurat)
library(dplyr)
library(Matrix)
library(harmony)


# THIS DATASET WAS NOT USED


process_sample <- function(base_dir, sample_dir) {
  sample_name <- basename(sample_dir)
  demux_sample_name <- sub("_rerun", "", sample_name)
  
  h5_path <- file.path(sample_dir, "outs", "multi", "count", "raw_feature_bc_matrix.h5")
  demux_path <- file.path(base_dir, "demuxlet", demux_sample_name, "demuxed.best")
  matrix_data <- Read10X_h5(h5_path)
  demux <- read.delim(demux_path, sep = '\t', row.names = 2)
  
  matrix_data$`Antibody Capture` <- matrix_data$`Antibody Capture`[-grep("^HTO", rownames(matrix_data$`Antibody Capture`)), ]
  
  singlets <- demux %>%
    filter(DROPLET.TYPE == "SNG")
  
  common_cells <- intersect(colnames(matrix_data$`Gene Expression`), rownames(singlets))
  matrix_data$`Gene Expression` <- matrix_data$`Gene Expression`[, common_cells]
  matrix_data$`Antibody Capture` <- matrix_data$`Antibody Capture`[, common_cells]
  
  rna_counts <- matrix_data$`Gene Expression`
  adt_counts <- matrix_data$`Antibody Capture`
  
  run <- sub("RAG_CITE_rerun_multi5P", "run", sample_name)
  
  metadata <- data.frame(row.names = colnames(matrix_data$`Gene Expression`), patient = singlets$BEST.GUESS, run = run)
  
  return(list(rna_counts = rna_counts, adt_counts = adt_counts, metadata = metadata))
}

sample_dirs <- list.dirs(file.path(data_dir, "counts"), recursive = FALSE)

rna_counts <- NULL
adt_counts <- NULL
metadata <- NULL
for (sample_dir in sample_dirs) {
  result <- process_sample(data_dir, sample_dir)
  if (is.null(rna_counts)) {
    rna_counts <- result$rna_counts 
    adt_counts <- result$adt_counts
    metadata <- result$metadata
  }
  else {
    rna_counts <- cbind(rna_counts, result$rna_counts)
    adt_counts <- cbind(adt_counts, result$adt_counts)
    metadata <- rbind(metadata, result$metadata)
  }
}

# Make sure the cell order is the same for all
common_colnames <- intersect(colnames(rna_counts), colnames(adt_counts))
rna_counts <- rna_counts[, common_colnames]
adt_counts <- adt_counts[, common_colnames]
metadata <- metadata[common_colnames, ]
colnames(rna_counts) <- make.unique(colnames(rna_counts))
colnames(adt_counts) <- colnames(rna_counts)
rownames(metadata) <- colnames(rna_counts)

rownames(adt_counts) <- sub("\\.1$", "", rownames(adt_counts))
metadata$patient <- sub(",.*","", metadata$patient)

metadata_bosticardo <- data.frame(
  patient = c("P01", "P02", "P03", "P04", "P05", "P06", "P07", "P08", "P09", "P10", "P11", "P12", "P13", "P14", "P15", "P16", "P17", "P18", "P19"),
  age = c(1.25, 13, 0.3, NA, 0.7, 8, 23, 1.2, NA, 0.75, 43, 8, 5, 6, 2, 0.01, 45, 19, 23),
  condition = c("Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "Rag", "ctrl", "ctrl", "ctrl", "ctrl", "ctrl", "ctrl", "ctrl"),
  gene = c("RAG1", "RAG2", "RAG1", "RAG1", "RAG1", "RAG1", "RAG1", "RAG2", "RAG1", "RAG1", "RAG1", "RAG2", NA, NA, NA, NA, NA, NA, NA),
  phenotype = c("AS", "AS", "OS", "OS", "SCID", "AS", "CID-G/AI", "SCID", "OS", "SCID", "CID-G/AI", "CID-G/AI", NA, NA, NA, NA, NA, NA, NA),
  stringsAsFactors = FALSE
)
matched_metadata <- metadata_bosticardo %>% filter(patient %in% metadata$patient)
metadata2 <- metadata %>% left_join(matched_metadata, by="patient")
metadata2$sample <- paste0(metadata2$run, '_', metadata2$patient)
rownames(metadata2) <- rownames(metadata)
new_names <- paste0(metadata2$sample,'_',rownames(metadata2))
rownames(metadata2) <- new_names
colnames(adt_counts) <- new_names
colnames(rna_counts) <- new_names

rna <- CreateSeuratObject(counts = rna_counts, assay = 'RNA')
adt <- CreateSeuratObject(counts = adt_counts, assay = 'ADT')

rna@meta.data <- cbind(rna@meta.data, metadata2)
adt@meta.data <- cbind(adt@meta.data, metadata2)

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
rna <- FindVariableFeatures(rna)
rna <- ScaleData(rna)
rna <- RunPCA(rna)

save_seurat_and_h5(rna, results_dir, "RNA", "filtered_normalized", "data")
