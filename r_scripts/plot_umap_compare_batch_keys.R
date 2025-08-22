library(Seurat)
library(ggplot2)
library(patchwork)

gildea <- readRDS('results/Gildea_2024/RNA/filtered/RNA_filtered.rds')
bosticardo <- readRDS('results/Bosticardo_2024/RNA/filtered/RNA_filtered.rds')
scott <- readRDS('results/Scott_2021/RNA/filtered/RNA_filtered.rds')
virazels <- readRDS('results/Virazels_2025/RNA/filtered/RNA_filtered.rds')

common_genes <- Reduce(intersect, list(rownames(virazels), rownames(gildea), rownames(bosticardo), rownames(scott)))

comp_umaps <- function(obj, vars, dataset_name) {
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj)
  obj <- FindNeighbors(obj, dims = 1:20)
  obj <- RunUMAP(obj, dims = 1:20)
  plots <- list()
  for (var in seq_along(vars)) {
    plot <- DimPlot(obj, reduction = "umap", group.by = vars[[var]]) + labs(title = vars[[var]])
    plots[[paste0("plot_", var)]] <- plot
  }
  umap_plots <- plots[[1]]
  for (i in 2:length(plots)) {
    umap_plots <- (umap_plots + plots[[i]]) + plot_layout(guides = 'collect') + plot_annotation(theme = theme(legend.position = "bottom"))
  }
  
  ggsave(path = 'plots/umap_plots/', paste0(dataset_name, '_umap_comp.png'), plot = umap_plots, width = 30, height = 15, dpi = 300)
}

comp_umaps(gildea, vars= c('batch','condition','sample'), 'Gildea_2024')
comp_umaps(bosticardo, vars= c('patient','run','sample'), 'Bosticardo_2024')
comp_umaps(scott, vars= c('pt_id','day','sample', 'clustnm'), 'Scott_2021')
comp_umaps(virazels, vars= c('batch','week','sample'), 'Virazels_2025')

scott2 <- subset(scott, subset = sample != '2055_Day2')
comp_umaps(scott2, vars= c('pt_id','day','sample', 'clustnm'), 'Scott_2021_2')

scott3 <- subset(scott, subset = pt_id != '2055')
comp_umaps(scott3, vars= c('pt_id','day','sample', 'clustnm'), 'Scott_2021_3')
