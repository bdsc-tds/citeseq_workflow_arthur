args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
results_dir <- args[2]

source("r_scripts/utils.R")

set.seed(42)

library(Seurat)
library(Matrix)
library(dplyr)
library(harmony)


# THIS DATASET WAS NOT USED


process_unterman <- function(tenx_path, raw_files, batch_number) {
  tenx_data <- Read10X(tenx_path)
  
  combined_counts <- NULL
  for (file in raw_files) {
    counts <- read.csv(file, row.names = 1)
    if (is.null(combined_counts)) {
      combined_counts <- counts
    } else {
      combined_counts <- cbind(combined_counts, counts)
    }
  }
  
  seurat_obj <- CreateSeuratObject(counts = tenx_data[["Gene Expression"]])
  seurat_obj[["ADT"]] <- CreateAssayObject(counts = tenx_data[["Antibody Capture"]])
  
  cell_ids <- sub(".*_([A-Z0-9]+)$", "\\1", colnames(combined_counts))
  adt_cell_ids <- colnames(seurat_obj)
  adt_cell_ids <- sub("-1$", "", adt_cell_ids)
  common_cell_ids <- intersect(cell_ids, adt_cell_ids)
  
  adt_counts_common <- GetAssayData(seurat_obj, assay = 'ADT', slot = 'counts')
  adt_counts_common <- as.matrix(adt_counts_common)
  colnames(adt_counts_common) <- sub("-1$", "", colnames(adt_counts_common))
  adt_counts_common <- adt_counts_common[, common_cell_ids]
  
  sample_names <- sub("_(.+)$", "", colnames(combined_counts))
  sample_metadata <- data.frame(sample = sample_names[match(common_cell_ids, cell_ids)])
  rownames(sample_metadata) <- colnames(adt_counts_common)
  sample_metadata$batch <- batch_number
  
  colnames(combined_counts) <- sub(".*_([A-Z0-9]+)$", "\\1", colnames(combined_counts))
  
  return(list(rna_counts = combined_counts, adt_counts = adt_counts_common, metadata = sample_metadata))
}

# Datasets to process (10X path, list of raw files, batch number)
datasets <- list(
  list(
    tenx_path = file.path(data_dir, "GSM4697605_CITE1_cite/CITE1_cite/filtered_feature_bc_matrix"),
    raw_files = list(
      file.path(data_dir, "GSM4697605_CITE1_cite/NS1A_CITE1_raw_data.csv"),
      file.path(data_dir, "GSM4697605_CITE1_cite/NS1B_CITE1_raw_data.csv"),
      file.path(data_dir, "GSM4697605_CITE1_cite/TP7A_CITE1_raw_data.csv"),
      file.path(data_dir, "GSM4697605_CITE1_cite/TP7B_CITE1_raw_data.csv"),
      file.path(data_dir, "GSM4697605_CITE1_cite/TS5A_CITE1_raw_data.csv"),
      file.path(data_dir, "GSM4697605_CITE1_cite/TS5B_CITE1_raw_data.csv")
    ),
    batch_number = "1"
  ),
  list(
    tenx_path = file.path(data_dir, "GSM4697606_CITE2_cite/CITE2_cite/filtered_feature_bc_matrix"),
    raw_files = list(
      file.path(data_dir, "GSM4697606_CITE2_cite/NS1A_CITE2_raw_data.csv"),
      file.path(data_dir, "GSM4697606_CITE2_cite/NS1B_CITE2_raw_data.csv"),
      file.path(data_dir, "GSM4697606_CITE2_cite/TP7A_CITE2_raw_data.csv"),
      file.path(data_dir, "GSM4697606_CITE2_cite/TP7B_CITE2_raw_data.csv"),
      file.path(data_dir, "GSM4697606_CITE2_cite/TS5A_CITE2_raw_data.csv"),
      file.path(data_dir, "GSM4697606_CITE2_cite/TS5B_CITE2_raw_data.csv")
    ),
    batch_number = "2"
  ),
  list(
    tenx_path = file.path(data_dir, "GSM4697607_CITE3_cite/CITE3_cite/filtered_feature_bc_matrix"),
    raw_files = list(
      file.path(data_dir, "GSM4697607_CITE3_cite/NS0A_CITE3_raw_data.csv"),
      file.path(data_dir, "GSM4697607_CITE3_cite/NS0B_CITE3_raw_data.csv"),
      file.path(data_dir, "GSM4697607_CITE3_cite/TP6A_CITE3_raw_data.csv"),
      file.path(data_dir, "GSM4697607_CITE3_cite/TS2A_CITE3_raw_data.csv"),
      file.path(data_dir, "GSM4697607_CITE3_cite/TS2B_CITE3_raw_data.csv")
    ),
    batch_number = "3"
  ),
  list(
    tenx_path = file.path(data_dir, "GSM4697608_CITE4_cite/CITE4_cite/filtered_feature_bc_matrix"),
    raw_files = list(
      file.path(data_dir, "GSM4697608_CITE4_cite/NS0A_CITE4_raw_data.csv"),
      file.path(data_dir, "GSM4697608_CITE4_cite/NS0B_CITE4_raw_data.csv"),
      file.path(data_dir, "GSM4697608_CITE4_cite/TP6A_CITE4_raw_data.csv"),
      file.path(data_dir, "GSM4697608_CITE4_cite/TP6B_CITE4_raw_data.csv"),
      file.path(data_dir, "GSM4697608_CITE4_cite/TS2A_CITE4_raw_data.csv"),
      file.path(data_dir, "GSM4697608_CITE4_cite/TS2B_CITE4_raw_data.csv")
    ),
    batch_number = "4"
  ),
  list(
    tenx_path = file.path(data_dir, "GSM4697609_CITE5_cite/CITE5_cite/filtered_feature_bc_matrix"),
    raw_files = list(
      file.path(data_dir, "GSM4697609_CITE5_cite/TP9B_CITE5_raw_data.csv"),
      file.path(data_dir, "GSM4697609_CITE5_cite/TS3A_CITE5_raw_data.csv"),
      file.path(data_dir, "GSM4697609_CITE5_cite/TS3B_CITE5_raw_data.csv"),
      file.path(data_dir, "GSM4697609_CITE5_cite/TS4A_CITE5_raw_data.csv"),
      file.path(data_dir, "GSM4697609_CITE5_cite/TS4B_CITE5_raw_data.csv")
    ),
    batch_number = "5"
  ),
  list(
    tenx_path = file.path(data_dir, "GSM4697610_CITE6_cite/CITE6_cite/filtered_feature_bc_matrix"),
    raw_files = list(
      file.path(data_dir, "GSM4697610_CITE6_cite/TP9B_CITE6_raw_data.csv"),
      file.path(data_dir, "GSM4697610_CITE6_cite/TS3A_CITE6_raw_data.csv"),
      file.path(data_dir, "GSM4697610_CITE6_cite/TS3B_CITE6_raw_data.csv"),
      file.path(data_dir, "GSM4697610_CITE6_cite/TS4A_CITE6_raw_data.csv"),
      file.path(data_dir, "GSM4697610_CITE6_cite/TS4B_CITE6_raw_data.csv")
    ),
    batch_number = "6"
  )
)

rna_list <- list()
adt_list <- list()
metadata_list <- list()
for (i in seq_along(datasets)) {
  result <- process_unterman(datasets[[i]]$tenx_path, datasets[[i]]$raw_files, datasets[[i]]$batch_number)
  rna_list[[i]] <- result$rna_counts
  adt_list[[i]] <- result$adt_counts
  metadata_list[[i]] <- result$metadata
}

rna_counts <- NULL
adt_counts <- NULL
metadata <- NULL
for (i in seq_along(rna_list)) {
  rna_assay <- rna_list[[i]]
  adt_assay <- adt_list[[i]]
  metadata_obj <- metadata_list[[i]]
  if (is.null(rna_counts)) {
    rna_counts <- rna_assay
    adt_counts <- adt_assay
    metadata <- metadata_obj
  }
  else {
    rna_counts <- cbind(rna_counts, rna_assay)
    adt_counts <- cbind(adt_counts, adt_assay)
    metadata <- rbind(metadata, metadata_obj)
  }
}

rownames(metadata) <- make.unique(rownames(metadata))

final_obj <- function(counts, assay) {
  colnames(counts) <- make.unique(colnames(counts))
  obj <- CreateSeuratObject(counts=counts, assay=assay)
  obj@meta.data$sample <- metadata[rownames(obj@meta.data), "sample"]
  obj@meta.data$batch <- metadata[rownames(obj@meta.data), "batch"]
  
  metadata_csv <- read.csv(text = "batch,sample,Filtering,Preparation,Instrument,Genome,source name,disease severity,tocilizumab treatment,age,sex,race,BMI,wt-kg,ht-m,treatment,Blood Draw Number,chronic HTN,HTN,lung disease,A1C,Hospital Admission,ICU Admission,Outcome,Tocilizumab Dose (mg/kg),time difference between samples A and B (d)
1,NS1A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS1 at timepoint A,Stable,No,53,F,white,27.1,93,1.854,No Tocilizumab,1,No,No,No,NA,Yes,No,Discharged,NA,3
1,NS1B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS1 at timepoint B,Stable,No,53,F,white,27.1,93,1.854,No Tocilizumab,2,No,No,No,NA,Yes,No,Discharged,NA,3
1,TP7A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TP7 at timepoint A,Progressive,Yes,91,F,white,40.9,94,1.524,Tocilizumab,1,Yes,Yes,Yes,6.8,Yes,Yes,Expired,780,4
1,TP7B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TP7 at timepoint B,Progressive,Yes,91,F,white,40.9,94,1.524,Tocilizumab,2,Yes,Yes,Yes,6.8,Yes,Yes,Expired,780,4
1,TS5A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS5 at timepoint A,Stable,Yes,82,M,white,35.58,106.1,1.727,Tocilizumab,1,Yes,Yes,No,NA,Yes,No,Discharged,800,4
1,TS5B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS5 at timepoint B,Stable,Yes,82,M,white,35.58,106.1,1.727,Tocilizumab,2,Yes,Yes,No,NA,Yes,No,Discharged,800,4
2,NS1A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS1 at timepoint A,Stable,No,53,F,white,27.1,93,1.854,No Tocilizumab,1,No,No,No,NA,Yes,No,Discharged,NA,3
2,NS1B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS1 at timepoint B,Stable,No,53,F,white,27.1,93,1.854,No Tocilizumab,2,No,No,No,NA,Yes,No,Discharged,NA,3
2,TP7A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TP7 at timepoint A,Progressive,Yes,91,F,white,40.9,94,1.524,Tocilizumab,1,Yes,Yes,Yes,6.8,Yes,Yes,Expired,780,4
2,TP7B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TP7 at timepoint B,Progressive,Yes,91,F,white,40.9,94,1.524,Tocilizumab,2,Yes,Yes,Yes,6.8,Yes,Yes,Expired,780,4
2,TS5A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS5 at timepoint A,Stable,Yes,82,M,white,35.58,106.1,1.727,Tocilizumab,1,Yes,Yes,No,NA,Yes,No,Discharged,800,4
2,TS5B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS5 at timepoint B,Stable,Yes,82,M,white,35.58,106.1,1.727,Tocilizumab,2,Yes,Yes,No,NA,Yes,No,Discharged,800,4
3,NS0A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS0 at timepoint A,Stable,No,70,M,white,28.8,96.4,1.83,No Tocilizumab,1,No,Yes,No,6,Yes,No,Discharged,NA,4
3,NS0B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS0 at timepoint B,Stable,No,70,M,white,28.8,96.4,1.83,No Tocilizumab,2,No,Yes,No,6,Yes,No,Discharged,NA,4
3,TP6A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS6 at timepoint A,Progressive,Yes,82,M,black,35.16,98.8,1.676,Tocilizumab,1,Yes,Yes,No,5.16,Yes,Yes,Expired,800,7
3,TS2A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS2 at timepoint A,Stable,Yes,62,M,black,30.9,103.9,1.829,Tocilizumab,1,Yes,Yes,No,5.5,Yes,No,Discharged,800,12
3,TS2B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS2 at timepoint B,Stable,Yes,62,M,black,30.9,103.9,1.829,Tocilizumab,2,Yes,Yes,No,5.5,Yes,No,Discharged,800,12
4,NS0B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject NS0 at timepoint B,Stable,No,70,M,white,28.8,96.4,1.83,No Tocilizumab,2,No,Yes,No,6,Yes,No,Discharged,NA,4
4,TP6A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS6 at timepoint A,Progressive,Yes,82,M,black,35.16,98.8,1.676,Tocilizumab,1,Yes,Yes,No,5.16,Yes,Yes,Expired,800,7
4,TP6B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS6 at timepoint B,Progressive,Yes,82,M,black,35.16,98.8,1.676,Tocilizumab,2,Yes,Yes,No,5.16,Yes,Yes,Expired,800,7
4,TS2A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS2 at timepoint A,Stable,Yes,62,M,black,30.9,103.9,1.829,Tocilizumab,1,Yes,Yes,No,5.5,Yes,No,Discharged,800,12
4,TS2B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS2 at timepoint B,Stable,Yes,62,M,black,30.9,103.9,1.829,Tocilizumab,2,Yes,Yes,No,5.5,Yes,No,Discharged,800,12
4,TS3A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS3 at timepoint A,Stable,Yes,56,F,black,33.57,75.4,1.499,Tocilizumab,1,No,Yes,No,11.9,Yes,No,Discharged,600,4
5,TP9B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TP9 at timepoint B,Progressive,Yes,61,M,hispanic,25.59,74.1,1.702,Tocilizumab,1,No,Yes,No,9.2,Yes,Yes,Expired,570,NA
5,TS3A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS3 at timepoint A,Stable,Yes,56,F,black,33.57,75.4,1.499,Tocilizumab,1,No,Yes,No,11.9,Yes,No,Discharged,600,4
5,TS3B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS3 at timepoint B,Stable,Yes,56,F,black,33.57,75.4,1.499,Tocilizumab,2,No,Yes,No,11.9,Yes,No,Discharged,600,4
5,TS4A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS4 at timepoint A,Stable,Yes,92,M,white,29.8,86.2,1.702,Tocilizumab,1,Yes,Yes,No,7.1,Yes,No,Discharged,690,12
5,TS4B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS4 at timepoint B,Stable,Yes,92,M,white,29.8,86.2,1.702,Tocilizumab,2,Yes,Yes,No,7.1,Yes,No,Discharged,690,12
6,TP9B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TP9 at timepoint B,Progressive,Yes,61,M,hispanic,25.59,74.1,1.702,Tocilizumab,1,No,Yes,No,9.2,Yes,Yes,Expired,570,NA
6,TS4A,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS4 at timepoint A,Stable,Yes,92,M,white,29.8,86.2,1.702,Tocilizumab,1,Yes,Yes,No,7.1,Yes,No,Discharged,690,12
6,TS4B,mt genes < 12 % & > 200 genes,10x Genomics Chromium Next GEM Chip G,Illumina NovaSeq 6000,GRCh38,Subject TS4 at timepoint B,Stable,Yes,92,M,white,29.8,86.2,1.702,Tocilizumab,2,Yes,Yes,No,7.1,Yes,No,Discharged,690,12")
  metadata_csv$sample <- as.character(metadata_csv$sample)
  metadata_csv$batch <- as.character(metadata_csv$batch)
  
  existing_metadata <- obj@meta.data
  existing_metadata$sample <- as.character(existing_metadata$sample)
  existing_metadata$batch <- as.character(existing_metadata$batch)
  
  combined_metadata <- existing_metadata %>%
    left_join(metadata_csv, by = c("sample", "batch"))
  
  rownames(combined_metadata) <- rownames(existing_metadata)
  obj@meta.data <- combined_metadata
  
  return(obj)
}

rna <- final_obj(rna_counts, "RNA")
adt <- final_obj(adt_counts, "ADT")

rna <- PercentageFeatureSet(rna, pattern = "^MT-", col.name = "percent.mt")
rna <- PercentageFeatureSet(rna, pattern = "^RP[SL]", col.name = "percent.ribo")
rna <- PercentageFeatureSet(rna, pattern = "^HB[AG]", col.name = "percent.globin")

save_seurat_and_h5(rna, results_dir, "RNA", "raw", "counts")
save_seurat_and_h5(adt, results_dir, "ADT", "raw", "counts")

rna <- subset(rna, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & nCount_RNA < 20000 & percent.mt < 10 & percent.ribo < 40)
adt <- subset(adt, cells = colnames(rna))

save_seurat_and_h5(rna, results_dir, "RNA", "filtered", "counts")
save_seurat_and_h5(adt, results_dir, "ADT", "filtered", "counts")

rna_list <- SplitObject(rna, split.by = "sample")
rna_list <- lapply(rna_list, function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
  return(x)
})
integration_features <- SelectIntegrationFeatures(object.list = rna_list)
anchors <- FindIntegrationAnchors(object.list = rna_list, anchor.features = integration_features)
rna_integrated <- IntegrateData(anchorset = anchors)
rna_integrated <- DietSeurat(rna_integrated, assays = 'integrated', layers='data')
rna_integrated[['RNA']] <- rna_integrated[['integrated']]
DefaultAssay(rna_integrated) <- 'RNA'
rna_integrated[['integrated']] <- NULL

save_seurat_and_h5(rna_integrated, results_dir, "RNA", "integrated", "data")

rm(rna_integrated, rna_list, integration_features, anchors)

rna <- NormalizeData(rna)
rna_norm <- DietSeurat(rna, layers = 'data')

save_seurat_and_h5(rna_norm, results_dir, "RNA", "filtered_normalized", "data")
rm(rna_norm)

rna <- FindVariableFeatures(rna)
rna <- ScaleData(rna)
rna <- RunPCA(rna)
rna <- RunHarmony(rna, group.by.vars = "sample")

save_seurat_and_h5(rna, results_dir, "RNA", "harmony_integrated", "data")
