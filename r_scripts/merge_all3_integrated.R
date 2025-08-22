library(Seurat)

gildea <- readRDS('results/Gildea_2024/RNA/filtered/RNA_filtered.rds')
#bosticardo <- readRDS('results/Bosticardo_2024/RNA/filtered/RNA_filtered.rds')
scott <- readRDS('results/Scott_2021/RNA/filtered/RNA_filtered.rds')
virazels <- readRDS('results/Virazels_2025/RNA/filtered/RNA_filtered.rds')

common_genes <- Reduce(intersect, list(rownames(virazels), rownames(gildea), rownames(scott)))

common <- function(obj, common_genes) {
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
  genes <- VariableFeatures(obj)
  genes <- intersect(genes, common_genes)  # keep only those in common_genes
  return(genes)
}

gildea_genes     <- common(gildea, common_genes)
#bosticardo_genes <- common(bosticardo, common_genes)
scott_genes      <- common(scott, common_genes)
virazels_genes   <- common(virazels, common_genes)

all_var_genes <- unique(c(gildea_genes,scott_genes,virazels_genes))

gildea <- gildea[common_genes, ]
#bosticardo <- bosticardo[common_genes, ]
scott <- scott[common_genes, ]
virazels <- virazels[common_genes, ]

gildea_metadata <- gildea@meta.data
gildea_metadata$dataset <- "Gildea"
gildea_metadata$sample.ind <- gildea_metadata$condition
gildea_metadata <- gildea_metadata[, c('nCount_RNA','nFeature_RNA','percent.mt', 'percent.ribo', 'percent.ribo','dataset','batch','sample.ind','sample')]

#bosticardo_metadata <- bosticardo@meta.data
#bosticardo_metadata$dataset <- "Bosticardo"
#bosticardo_metadata$batch <- bosticardo_metadata$run
#bosticardo_metadata$sample.ind <- bosticardo_metadata$patient
#bosticardo_metadata <- bosticardo_metadata[, c('nCount_RNA','nFeature_RNA','percent.mt', 'percent.ribo', 'percent.ribo','dataset','batch','sample.ind','sample')]

scott_metadata <- scott@meta.data
scott_metadata$dataset <- "Scott"
scott_metadata$batch <- scott_metadata$pt_id
scott_metadata$sample.ind <- scott_metadata$day
scott_metadata <- scott_metadata[, c('nCount_RNA','nFeature_RNA','percent.mt', 'percent.ribo', 'percent.ribo','dataset','batch','sample.ind','sample')]

virazels_metadata <- virazels@meta.data
virazels_metadata$dataset <- "Virazels"
virazels_metadata$sample.ind <- virazels_metadata$week
virazels_metadata <- virazels_metadata[, c('nCount_RNA','nFeature_RNA','percent.mt', 'percent.ribo', 'percent.ribo','dataset','batch','sample.ind','sample')]

metadata <- rbind(gildea_metadata, scott_metadata, virazels_metadata)

###
# INTEGRATION USING THE MOST VARIABLE FEATURES BEFORE MERGING
###

dataset_list <- list(gildea = gildea, scott = scott, virazels = virazels)
dataset_list <- lapply(dataset_list, function(x) {
  x <- NormalizeData(x)
  return(x)
})

anchors <- FindIntegrationAnchors(object.list = dataset_list, anchor.features = all_var_genes)

merged_obj <- IntegrateData(anchorset = anchors, features.to.integrate = all_var_genes)
rm(dataset_list, anchors)
merged_obj <- DietSeurat(merged_obj, assays = 'integrated')
#merged_obj[['RNA']] <- merged_obj[['integrated']]
#DefaultAssay(merged_obj) <- 'RNA'
#merged_obj[['integrated']] <- NULL
#merged_obj@meta.data <- metadata
#
#merged_obj <- ScaleData(merged_obj)
#merged_obj <- RunPCA(merged_obj)
#merged_obj <- FindNeighbors(merged_obj, dims = 1:20)
#merged_obj <- RunUMAP(merged_obj, dims=1:20)
#
#merged_obj[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
#merged_obj[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)

SeuratDisk::SaveH5Seurat(merged_obj, filename = "results/all3/RNA/RNA_all3_integrated_featuresbefore.h5Seurat", overwrite = TRUE)
SeuratDisk::Convert(source ="results/all3/RNA/RNA_all3_integrated_featuresbefore.h5Seurat",  dest = 'h5ad', overwrite = TRUE)

rm(merged_obj)

###
# INTEGRATION USING THE MOST VARIABLE FEATURES AFTER MERGING
###

#gildea_m <- GetAssayData(gildea)
#bosticardo_m <- GetAssayData(bosticardo)
#scott_m <- GetAssayData(scott)
#virazels_m <- GetAssayData(virazels)
#
#rm(gildea, bosticardo, scott, virazels)
#
#matrix <- cbind(gildea_m, bosticardo_m, scott_m, virazels_m)
#
#rm(gildea_m, bosticardo_m, scott_m, virazels_m)
#
#merged_obj <- CreateSeuratObject(counts = matrix, assay = 'RNA', meta.data = metadata)
#rm(matrix)
#
#obj_list <- SplitObject(merged_obj, split.by = 'dataset')
#obj_list <- lapply(rna_list, function(x) {
#  x <- NormalizeData(x)
#  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
#  return(x)
#})
#
#integration_features <- SelectIntegrationFeatures(object.list = rna_list)
#anchors <- FindIntegrationAnchors(object.list = rna_list, anchor.features = integration_features)
#merged_obj <- IntegrateData(anchorset = anchors)
#rm(obj_list, integration_features, anchors)
#merged_obj <- DietSeurat(merged_obj, assays = 'integrated', layers='data')
#merged_obj[['RNA']] <- merged_obj[['integrated']]
#DefaultAssay(merged_obj) <- 'RNA'
#merged_obj[['integrated']] <- NULL
#merged_obj@meta.data <- metadata
#
#merged_obj <- ScaleData(merged_obj)
#merged_obj <- RunPCA(merged_obj)
#merged_obj <- FindNeighbors(merged_obj, dims = 1:20)
#merged_obj <- RunUMAP(merged_obj, dims=1:20)
#
#merged_obj[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
#merged_obj[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)
#
#SeuratDisk::SaveH5Seurat(merged_obj, filename = "results/all3/RNA/RNA_all3_featuresafter.h5Seurat", overwrite = TRUE)
#SeuratDisk::Convert(source ="results/all3/RNA/RNA_all3_featuresafter.h5Seurat",  dest = 'h5ad', overwrite = TRUE)
#saveRDS(merged_obj, file = 'results/all3/RNA/RNA_all3_featuresafter.rds')
