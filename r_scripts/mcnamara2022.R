library(Seurat)


# THIS DATASET WAS NOT USED


genes <- read.csv("data/McNamara_2022/genes.csv", row.names=1)
antibodies <- read.csv("data/McNamara_2022/antibodies.csv", row.names=1)
metadata <- read.csv("data/McNamara_2022/metadata.csv", row.names=1)

common_cells <- intersect(rownames(metadata), rownames(antibodies))
genes <- genes[common_cells,]
antibodies <- antibodies[common_cells,]

genes <- as.matrix(t(genes))
antibodies <- as.matrix(t(antibodies))

cleaned_rownames <- sub("\\..*", "", rownames(antibodies))
rownames(antibodies) <- cleaned_rownames

rna <- CreateSeuratObject(genes, assay="RNA")
combined_metadata <- cbind(rna@meta.data, metadata)
rna@meta.data <- combined_metadata

rna <- PercentageFeatureSet(rna, pattern = "^MT-", col.name = "percent.mt")
# No cells are filtered -> "#" otherwise error
# rna <- subset(rna, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)

adt <- CreateSeuratObject(antibodies, assay="ADT")
combined_metadata <- cbind(adt@meta.data, metadata)
adt@meta.data <- combined_metadata
adt <- subset(adt, cells=colnames(rna))

rna <- NormalizeData(rna)

rna_sc <- as.SingleCellExperiment(rna)
adt_sc <- as.SingleCellExperiment(adt)

saveRDS(rna, 'data/McNamara_2022/rna/rna.rds')
saveRDS(rna_sc, 'data/McNamara_2022/rna/rna_sc.rds')

saveRDS(adt, 'data/McNamara_2022/protein/adt.rds')
saveRDS(adt_sc, 'data/McNamara_2022/protein/adt_sc.rds')