library(Seurat)
library(SeuratDisk)
library(scCustomize)

all <- readRDS('results/all3/RNA/filtered/RNA_filtered.rds')

all <- NormalizeData(all)
all <- FindVariableFeatures(all)
all <- ScaleData(all)
all <- RunPCA(all)
all <- FindNeighbors(all, dims = 1:20)
all <- RunUMAP(all, dims = 1:20)

all <- scCustomize::Convert_Assay(all, convert_to = "V3")
all[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
all[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)

SeuratDisk::SaveH5Seurat(all, filename = 'results/all3/RNA/filtered_normalized/RNA_filtered_normalized.h5Seurat', overwrite = TRUE)
SeuratDisk::Convert(source = 'results/all3/RNA/filtered_normalized/RNA_filtered_normalized.h5Seurat', dest = "h5ad", overwrite = TRUE)
