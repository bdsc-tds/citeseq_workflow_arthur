#.libPaths(c("/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/renv/library/linux-ubuntu-noble/R-4.4/x86_64-pc-linux-gnu", "/users/avincens/.cache/R/renv/sandbox/linux-ubuntu-noble/R-4.4/x86_64-pc-linux-gnu/25ebdc09"))

args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
results_dir <- args[2]

source("r_scripts/utils.R")

set.seed(42)

library(Seurat)

gildea2024_4h_data  <- Read10X(data.dir = file.path(data_dir, "4h"))

hash_counts <- gildea2024_4h_data$`Antibody Capture`[grep(row.names(gildea2024_4h_data$`Antibody Capture`), pattern = 'CMO'),]
gildea2024_4h_data$`Antibody Capture` <- gildea2024_4h_data$`Antibody Capture`[-grep(row.names(gildea2024_4h_data$`Antibody Capture`), pattern = 'CMO'),]
gildea2024_4h_data[["HTO"]] <- hash_counts

gildea2024_4h <- CreateSeuratObject(counts = gildea2024_4h_data$HTO, assay="HTO")
gildea2024_4h[["RNA"]] <- CreateAssayObject(counts = gildea2024_4h_data$`Gene Expression`)
gildea2024_4h[["ADT"]] <- CreateAssayObject(counts = gildea2024_4h_data$`Antibody Capture`)

gildea2024_4h <- NormalizeData(gildea2024_4h, assay = "HTO", normalization.method = "CLR")
gildea2024_4h <- HTODemux(gildea2024_4h, assay = "HTO", positive.quantile = 0.99)

Idents(gildea2024_4h) <- 'HTO_classification.global'
gildea2024_4h_singlets <- subset(gildea2024_4h, idents="Singlet")

condition <- as.vector(gildea2024_4h_singlets$orig.ident)
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO309')] <- "CTLA4-4h" 
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO308')] <- "condition_1"
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO305')] <- "condition_2" 
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO302')] <- "PD1-4h"
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO303')] <- "condition_3"
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO306')] <- "condition_4"
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO307')] <- "condition_5"
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO310')] <- "condition_6"
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO301')] <- "condition_7" 
condition[which(gildea2024_4h_singlets$hash.ID == 'CMO304')] <- "PBMC-1-4h" 
gildea2024_4h_singlets$condition <- condition

rna_counts_4h <- GetAssayData(gildea2024_4h_singlets, assay='RNA', slot='counts')
adt_counts_4h <- GetAssayData(gildea2024_4h_singlets, assay='ADT', slot='counts')
rownames(adt_counts_4h) <- sub("^Hu\\.", "", rownames(adt_counts_4h))
metadata_4h <- gildea2024_4h_singlets@meta.data
metadata_4h$batch <- '4h'

############################

gildea2024_24h_data <- Read10X(data.dir = file.path(data_dir, "24h"))

hash_counts <- gildea2024_24h_data$`Antibody Capture`[grep(row.names(gildea2024_24h_data$`Antibody Capture`), pattern = 'CMO'),]
gildea2024_24h_data$`Antibody Capture` <- gildea2024_24h_data$`Antibody Capture`[-grep(row.names(gildea2024_24h_data$`Antibody Capture`), pattern = 'CMO'),]
gildea2024_24h_data[["HTO"]] <- hash_counts

gildea2024_24h <- CreateSeuratObject(counts = gildea2024_24h_data$HTO, assay="HTO")
gildea2024_24h[["RNA"]] <- CreateAssayObject(counts = gildea2024_24h_data$`Gene Expression`)
gildea2024_24h[["ADT"]] <- CreateAssayObject(counts = gildea2024_24h_data$`Antibody Capture`)

gildea2024_24h <- NormalizeData(gildea2024_24h, assay = "HTO", normalization.method = "CLR")
gildea2024_24h <- HTODemux(gildea2024_24h, assay = "HTO", positive.quantile = 0.99)

Idents(gildea2024_24h) <- 'HTO_classification.global'
gildea2024_24h_singlets <- subset(gildea2024_24h, idents="Singlet")

condition <- as.vector(gildea2024_24h_singlets$orig.ident)
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO303')] <- "condition_1" 
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO304')] <- "PD1-24h"
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO305')] <- "condition_2" 
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO306')] <- "PBMC-1-24h"
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO307')] <- "condition_3"
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO308')] <- "condition_4"
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO309')] <- "condition_5"
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO310')] <- "condition_6"
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO311')] <- "CTLA4-24h" 
condition[which(gildea2024_24h_singlets$hash.ID == 'CMO312')] <- "condition_7" 
gildea2024_24h_singlets$condition <- condition

rna_counts_24h <- GetAssayData(gildea2024_24h_singlets, assay='RNA', slot='counts')
adt_counts_24h <- GetAssayData(gildea2024_24h_singlets, assay='ADT', slot='counts')
rownames(adt_counts_24h) <- sub("^Hu\\.", "", rownames(adt_counts_24h))
metadata_24h <- gildea2024_24h_singlets@meta.data
metadata_24h$batch <- '24h'

############################

rna_counts <- cbind(rna_counts_4h, rna_counts_24h)
adt_counts <- cbind(adt_counts_4h, adt_counts_24h)
metadata <- rbind(metadata_4h, metadata_24h)

# Make sure the cell order is the same for all
common_colnames <- intersect(colnames(rna_counts), colnames(adt_counts))
rna_counts <- rna_counts[, common_colnames]
adt_counts <- adt_counts[, common_colnames]
metadata <- metadata[common_colnames, ]
colnames(rna_counts) <- make.unique(colnames(rna_counts))
colnames(adt_counts) <- colnames(rna_counts)
rownames(metadata) <- colnames(rna_counts)

rownames(adt_counts) <- ifelse(grepl("^CD", rownames(adt_counts)), sub("-.*$", "", rownames(adt_counts)), rownames(adt_counts))

metadata$sample <- paste0(metadata$batch, '_', metadata$condition)
new_names <- paste0(metadata$sample, '_', rownames(metadata))
rownames(metadata) <- new_names
colnames(adt_counts) <- new_names
colnames(rna_counts) <- new_names

rna <- CreateSeuratObject(counts = rna_counts, assay="RNA")
adt <- CreateSeuratObject(counts = adt_counts, assay="ADT")
rna@meta.data <- metadata
adt@meta.data <- metadata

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
