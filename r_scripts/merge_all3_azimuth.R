library(Seurat)
library(SeuratDisk)
library(scCustomize)

gildea <- readRDS('results/Gildea_2024/RNA/azimuth/RNA_azimuth.rds')
scott <- readRDS('results/Scott_2021/RNA/azimuth/RNA_azimuth.rds')
virazels <- readRDS('results/Virazels_2025/RNA/azimuth/RNA_azimuth.rds')

gildea_az <- gildea@reductions$integrated_dr@cell.embeddings
scott_az <- scott@reductions$integrated_dr@cell.embeddings
virazels_az <- virazels@reductions$integrated_dr@cell.embeddings

az <- rbind(gildea_az, scott_az, virazels_az)

merged_obj <- readRDS('results/all3/RNA/filtered/RNA_filtered.rds')

merged_obj[['integrated_dr']] <- CreateDimReducObject(embeddings = az, key = 'integrateddr_', assay = DefaultAssay(merged_obj))

metadata <- merged_obj@meta.data
metadata$predicted.celltype.l1 <- c(gildea$predicted.celltype.l1, scott$predicted.celltype.l1, virazels$predicted.celltype.l1)
metadata$predicted.celltype.l2 <- c(gildea$predicted.celltype.l2, scott$predicted.celltype.l2, virazels$predicted.celltype.l2)
merged_obj@meta.data <- metadata
saveRDS(merged_obj, file = 'results/all3/RNA/azimuth/RNA_azimuth.rds')

merged_obj <- NormalizeData(merged_obj)
merged_obj <- FindVariableFeatures(merged_obj)
merged_obj <- ScaleData(merged_obj)

merged_obj <- scCustomize::Convert_Assay(merged_obj, convert_to = 'V3')
merged_obj[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
merged_obj[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)
SeuratDisk::SaveH5Seurat(merged_obj, filename = "results/all3/RNA/azimuth/RNA_azimuth.h5Seurat", overwrite = TRUE)
SeuratDisk::Convert(source = "results/all3/RNA/azimuth/RNA_azimuth.h5Seurat",  dest = 'h5ad', overwrite = TRUE)
