args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
output_dir <- args[2]

library(Seurat)
library(ggplot2)
library(patchwork)

generate_umaps <- function(obj_filtered, obj_integrated, obj_harmony_integrated, group_var, dataset_name) {
  obj_filtered <- NormalizeData(obj_filtered)
  obj_filtered <- FindVariableFeatures(obj_filtered, selection.method = "vst", nfeatures = 2000)
  obj_filtered <- ScaleData(obj_filtered)
  obj_filtered <- RunPCA(obj_filtered)
  obj_filtered <- FindNeighbors(obj_filtered, dims = 1:20)
  obj_filtered <- RunUMAP(obj_filtered, dims = 1:20)
  p1 <- DimPlot(obj_filtered, reduction = "umap", group.by = group_var) + labs(title = "Filtered")
  
  obj_integrated <- ScaleData(obj_integrated)
  obj_integrated <- RunPCA(obj_integrated)
  obj_integrated <- FindNeighbors(obj_integrated, dims = 1:20)
  obj_integrated <- RunUMAP(obj_integrated, dims = 1:20)
  p2 <- DimPlot(obj_integrated, reduction = "umap", group.by = group_var) + labs(title = "Integrated")
  
  obj_harmony_integrated <- FindNeighbors(obj_harmony_integrated, reduction = 'harmony', dims = 1:20)
  obj_harmony_integrated <- RunUMAP(obj_harmony_integrated, reduction = 'harmony', dims = 1:20)
  p3 <- DimPlot(obj_harmony_integrated, reduction = "umap", group.by = group_var) + labs(title = "Harmony Integrated")
  
  umap_plots <- (p1 + p2 + p3) + plot_layout(guides = 'collect')
  ggsave(file.path(output_dir, paste0(dataset_name, '_umaps.png')), plot = umap_plots, width = 30, height = 10)
}

dataset_info <- data.frame(
  name = c("Bosticardo_2024", "Scott_2021", "Virazels_2025"),
  group_var = c("sample", "pt_id", "batch"),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(dataset_info))) {
  ds <- dataset_info$name[i]
  gv <- dataset_info$group_var[i]

  obj_filtered <- readRDS(file.path(data_dir, ds, "RNA", "filtered", "RNA_filtered.rds"))
  obj_integrated <- readRDS(file.path(data_dir, ds, "RNA", "integrated", "RNA_integrated.rds"))
  obj_harmony_integrated <- readRDS(file.path(data_dir, ds, "RNA", "harmony_integrated", "RNA_harmony_integrated.rds"))
  
  generate_umaps(obj_filtered, obj_integrated, obj_harmony_integrated, group_var = gv, dataset_name = ds)
}
