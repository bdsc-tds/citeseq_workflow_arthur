library(ggplot2)
library(Seurat)
library(patchwork)

plot_umap <- function(dataset_name) {
  obj <- suppressWarnings(
    tryCatch(
      {
        readRDS(file.path('results', dataset_name, 'RNA', 'integrated', 'RNA_integrated.rds')) # `Gildea_2024` and `all3` don't have an integrated .rds
      },
      error = function(e) {
        obj <- readRDS(file.path('results', dataset_name, 'RNA', 'filtered', 'RNA_filtered.rds'))
        obj <- NormalizeData(obj)
        obj <- FindVariableFeatures(obj)
        return(obj)
      }
    )
  )
  obj_ann <- read.table(file.path('results', dataset_name, 'ADT', 'norm', paste0(dataset_name,'_ann.tsv')), header = TRUE, row.names = 1, sep = '\t')
  obj_azimuth <- readRDS(file.path('results', dataset_name, 'RNA', 'azimuth', 'RNA_azimuth.rds'))
  
  phenotypes <- obj_ann$KNN_phenotype_1
  cell_types_azimuth.l1 <- obj_azimuth$predicted.celltype.l1
  cell_types_azimuth.l2 <- obj_azimuth$predicted.celltype.l2
  obj@meta.data <- cbind(obj@meta.data, phenotypes, cell_types_azimuth.l1, cell_types_azimuth.l2)
  
  obj <- ScaleData(obj)
  obj <- RunPCA(obj)
  obj <- FindNeighbors(obj, dims = 1:20)
  obj <- RunUMAP(obj, dims = 1:20)
  
  if (dataset_name == 'Scott_2021') {
    p1 <- DimPlot(obj, reduction = 'umap', group.by = 'clustnm')
    p2 <- DimPlot(obj, reduction = 'umap', group.by = 'phenotypes')
    p3 <- DimPlot(obj, reduction = 'umap', group.by = 'cell_types_azimuth.l1')
    plot <- (p1 + p2 + p3) + plot_layout(guides = 'collect') + plot_annotation(theme = theme(legend.position = "bottom"))
  } else {
    p1 <- DimPlot(obj, reduction = 'umap', group.by = 'phenotypes') + plot_annotation(theme = theme(legend.position = "bottom"))
    p2 <- DimPlot(obj, reduction = 'umap', group.by = 'cell_types_azimuth.l1') + plot_annotation(theme = theme(legend.position = "bottom"))
    plot <- (p1 + p2) + plot_layout(guides = 'collect') + plot_annotation(theme = theme(legend.position = "bottom"))
  }
  
  ggsave(file.path('plots','umap_plots', paste0(dataset_name, '_umap_cellxhaustive.png')), plot = plot, width = 40, height = 20, dpi = 300)
}

datasets <- list("Gildea_2024", "Scott_2021", "Virazels_2025", "all3")
for (dataset in datasets) {
  plot_umap(dataset)
}
