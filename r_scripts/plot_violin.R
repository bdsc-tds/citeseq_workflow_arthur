args <- commandArgs(trailingOnly = TRUE)
rds_path <- args[1]
output_dir <- args[2]
dataset_name <- args[3]

library(Seurat)
library(ggplot2)

seurat_obj <- readRDS(rds_path)

violin_plot <- VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo", "percent.globin"), pt.size = 0, ncol = 5)
ggsave(file.path(output_dir, paste0(dataset_name, ".png")), plot = violin_plot, width = 20, height = 10, dpi = 300)