library(Seurat)

gildea <- readRDS('results/Gildea_2024/RNA/filtered/RNA_filtered.rds')
scott <- readRDS('results/Scott_2021/RNA/filtered/RNA_filtered.rds')
virazels <- readRDS('results/Virazels_2025/RNA/filtered/RNA_filtered.rds')

common_genes <- Reduce(intersect, list(rownames(virazels), rownames(gildea), rownames(scott)))

gildea <- gildea[common_genes, ]
scott <- scott[common_genes, ]
virazels <- virazels[common_genes, ]

gildea_metadata <- gildea@meta.data
gildea_metadata$dataset <- "Gildea"
gildea_metadata$sample.ind <- gildea_metadata$condition
gildea_metadata <- gildea_metadata[, c('nCount_RNA','nFeature_RNA','percent.mt', 'percent.ribo', 'percent.ribo','dataset','batch','sample.ind','sample')]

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

gildea_m <- GetAssayData(gildea)
scott_m <- GetAssayData(scott)
virazels_m <- GetAssayData(virazels)

rm(gildea, scott, virazels)

matrix <- cbind(gildea_m, scott_m, virazels_m)

rm(gildea_m, scott_m, virazels_m)

merged_obj <- CreateSeuratObject(counts = matrix, assay = 'RNA', meta.data = metadata)
rm(matrix)

saveRDS(merged_obj, file = 'results/all3/RNA/filtered/all3.rds')