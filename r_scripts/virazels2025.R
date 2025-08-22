args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
results_dir <- args[2]

source("r_scripts/utils.R")

set.seed(42)

library(Seurat)
library(stringr)
library(data.table)
library(harmony)

barcodes_adt <- fread(file.path(data_dir,'adt','barcodes.tsv'), sep='\t', header = FALSE)
features_adt <- fread(file.path(data_dir,'adt','features.tsv'), sep='\t', header = FALSE)
adt_counts <- fread(file.path(data_dir,'adt','matrix.tsv'), sep='\t')
rownames(adt_counts) <- adt_counts$V1
adt_counts$V1 <- NULL

batch_adt <- str_extract(barcodes_adt$V1, "^M[0-9]+")
sample_adt <- str_extract(barcodes_adt$V1, "S[0-9]+")
metadata_adt <- data.frame(
  row.names = barcodes_adt$V1,
  batch = batch_adt,
  week = sample_adt
)
metadata_adt$sample <- paste0(metadata_adt$batch, '_', metadata_adt$week)

barcodes_rna <- fread(file.path(data_dir,'rna','barcodes.tsv'), sep='\t', header = FALSE)
features_rna <- fread(file.path(data_dir,'rna','features.tsv'), sep='\t', header = FALSE)
rna_counts <- fread(file.path(data_dir,'rna','matrix.tsv'), sep='\t')
rownames(rna_counts) <- rna_counts$V1
rna_counts$V1 <- NULL

batch_rna <- str_extract(barcodes_rna$V1, "^M[0-9]+")
sample_rna <- str_extract(barcodes_rna$V1, "S[0-9]+")
metadata_rna <- data.frame(
  row.names = barcodes_rna$V1,
  batch = batch_rna,
  week = sample_rna
)
metadata_rna$sample <- paste0(metadata_rna$batch, '_', metadata_rna$week)

# Make sure the cell order is the same for all
common_colnames <- intersect(colnames(rna_counts), colnames(adt_counts))
ori_rna <- rownames(rna_counts)
ori_adt <- rownames(adt_counts)
rna_counts <- rna_counts[, ..common_colnames] # Rownames are removed
adt_counts <- adt_counts[, ..common_colnames] # Same here
rownames(rna_counts) <- ori_rna
rownames(adt_counts) <- ori_adt
metadata_adt <- metadata_adt[common_colnames, ]
metadata_rna <- metadata_rna[common_colnames, ]

adt <- CreateSeuratObject(counts = adt_counts, assay = "ADT")
metadata2_adt <- cbind(adt@meta.data, metadata_adt)
adt@meta.data <- metadata2_adt

rna <- CreateSeuratObject(counts = rna_counts, assay = "RNA")
metadata2_rna <- cbind(rna@meta.data, metadata_rna)
rna@meta.data <- metadata2_rna

rm(rna_counts)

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
