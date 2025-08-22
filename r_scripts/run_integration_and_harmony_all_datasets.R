source("r_scripts/utils.R")

set.seed(42)

library(Seurat)
library(harmony)

integrate_data <- function(rna, group_var, dataset_name){
  
  rna_list <- SplitObject(rna, split.by = group_var)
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
  
  save_seurat_and_h5(rna_integrated, paste0('results/',dataset_name), "RNA", "integrated", "data")
  
  rm(rna_integrated, rna_list, integration_features, anchors)
  
  rna <- NormalizeData(rna)
  rna <- FindVariableFeatures(rna)
  rna <- ScaleData(rna)
  rna <- RunPCA(rna)
  rna <- RunHarmony(rna, group.by.vars = group_var)
  
  save_seurat_and_h5(rna, paste0('results/',dataset_name), "RNA", "harmony_integrated", "data")
}

bosticardo <- readRDS('results/Bosticardo_2024/RNA/filtered/RNA_filtered.rds') # This dataset was not used
integrate_data(bosticardo, 'patient', 'Bosticardo_2024')
rm(bosticardo)

scott <- readRDS('results/Scott_2021/RNA/filtered/RNA_filtered.rds')
scott <- subset(scott, subset = pt_id != '2055')
integrate_data(scott, 'pt_id', 'Scott_2021')
rm(scott)

virazels <- readRDS('results/Virazels_2025/RNA/filtered/RNA_filtered.rds')
integrate_data(virazels, 'batch', 'Virazels_2025')

