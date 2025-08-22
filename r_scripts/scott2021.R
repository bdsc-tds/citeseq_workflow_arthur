args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
results_dir <- args[2]

source("r_scripts/utils.R")

set.seed(42)

library(Seurat)
library(harmony)

data <- ReadMtx(
  mtx = file.path(data_dir, "matrix.mtx"),
  cells = file.path(data_dir, "barcodes.tsv"),
  features = file.path(data_dir, "features.tsv"),
  feature.column = 1,
  skip.cell = 1,
  skip.feature = 1
)
colnames(data) <- sub("^\\d+\\s+", "", colnames(data))
rownames(data) <- sub("^\\d+\\s+", "", rownames(data))

rna_counts <- data[1:20057,]
adt_counts <- data[20058:nrow(data),]
rm(data)

rownames(adt_counts) <- gsub("_ADT$","",rownames(adt_counts))

metadata <- read.csv(file = file.path(data_dir, "pheno.csv"), header = TRUE, row.names = 1)
metadata <- metadata[colnames(adt_counts), ]
metadata$sample <- metadata$sample_id
metadata$sample_id <- NULL

new_names <- paste0(metadata$sample, '_', rownames(metadata))
rownames(metadata) <- new_names
colnames(adt_counts) <- new_names
colnames(rna_counts) <- new_names

rna <- CreateSeuratObject(counts=rna_counts, assay="RNA")
adt <- CreateSeuratObject(counts=adt_counts, assay="ADT")

rm(rna_counts, adt_counts)

rna@meta.data <- cbind(rna@meta.data, metadata)
adt@meta.data <- cbind(adt@meta.data, metadata)

rna <- subset(rna, subset = pt_id != '2055')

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
