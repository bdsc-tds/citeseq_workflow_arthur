library(Seurat)
library(harmony)
library(SeuratDisk)
library(scCustomize)

set.seed(42)

all <- readRDS('results/all3/RNA/filtered/all3.rds')

all <- NormalizeData(all)
all <- FindVariableFeatures(all)
all <- ScaleData(all)
all <- RunPCA(all)
all <- harmony::RunHarmony(all, group.by.vars = 'dataset')

all <- scCustomize::Convert_Assay(all, convert_to = 'V3')
all[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
all[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)
SeuratDisk::SaveH5Seurat(all, filename = "results/all3/RNA/harmony_integrated/RNA_harmony_integrated.h5Seurat", overwrite = TRUE)
SeuratDisk::Convert(source = "results/all3/RNA/harmony_integrated/RNA_harmony_integrated.h5Seurat",  dest = 'h5ad', overwrite = TRUE)
