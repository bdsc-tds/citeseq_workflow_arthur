library(ADTnorm)
library(Seurat)

gildea2024 <- readRDS('results/Gildea_2024/ADT/filtered/ADT_filtered.rds')
bosticardo2024 <- readRDS('results/Bosticardo_2024/ADT/filtered/ADT_filtered.rds')
scott2021 <- readRDS('results/Scott_2021/ADT/filtered/ADT_filtered.rds')
virazels2025 <- readRDS('results/Virazels_2025/ADT/filtered/ADT_filtered.rds')

common_adt <- Reduce(intersect, list(rownames(virazels2025), rownames(gildea2024), rownames(bosticardo2024), rownames(scott2021)))

gildea_matrix <- GetAssayData(gildea2024)
gildea_metadata <- gildea2024@meta.data
gildea_matrix <- gildea_matrix[common_adt,]
gildea_matrix <- t(gildea_matrix)

scott_matrix <- GetAssayData(scott2021)
scott_metadata <- scott2021@meta.data
scott_matrix <- scott_matrix[common_adt,]
scott_matrix <- t(scott_matrix)

bosticardo_matrix <- GetAssayData(bosticardo2024)
bosticardo_metadata <- bosticardo2024@meta.data
bosticardo_matrix <- bosticardo_matrix[common_adt,]
bosticardo_matrix <- t(bosticardo_matrix)

virazels_matrix <- GetAssayData(virazels2025)
virazels_metadata <- virazels2025@meta.data
virazels_matrix <- virazels_matrix[common_adt,]
virazels_matrix <- t(virazels_matrix)

gildea_norm = ADTnorm(
  cell_x_adt = gildea_matrix, 
  cell_x_feature = gildea_metadata, 
  save_outpath = 'plots/adtnorm/Gildea_2024/', 
  study_name = 'gildea',
  marker_to_process = NULL,
  bimodal_marker = NULL,
  brewer_palettes = "Dark2",
  target_landmark_location = 'fixed',
  save_fig = TRUE
)
gildea_norm$sample <- gildea_metadata$sample
gildea_norm$batch <- gildea_metadata$batch
write.table(gildea_norm, file = 'results/norm/gildea_norm2.tsv', sep='\t')
test <- read.table('results/ann/gildea_ann.tsv', sep='\t', header = TRUE, row.names = 1)

# The following dataset was not used
bosticardo_metadata$batch <- bosticardo_metadata$run
bosticardo_norm = ADTnorm(
  cell_x_adt = bosticardo_matrix, 
  cell_x_feature = bosticardo_metadata, 
  save_outpath = 'plots/adtnorm/Bosticardo_2024/', 
  study_name = 'bosticardo',
  marker_to_process = NULL,
  bimodal_marker = NULL,
  brewer_palettes = "Dark2",
  save_fig = TRUE,
  valley_density_adjust = 5
)
bosticardo_norm$sample <- bosticardo_metadata$sample
bosticardo_norm$batch <- bosticardo_metadata$batch
write.table(bosticardo_norm, file = 'results/norm/bosticardo_norm.tsv', sep='\t')

scott_metadata$batch <- scott_metadata$pt_id
scott_norm = ADTnorm(
  cell_x_adt = scott_matrix, 
  cell_x_feature = scott_metadata, 
  save_outpath = 'plots/adtnorm/Scott_2021/', 
  study_name = 'scott',
  marker_to_process = NULL,
  bimodal_marker = NULL,
  trimodal_marker = 'CD4',
  brewer_palettes = "Dark2",
  target_landmark_location = 'fixed',
  save_fig = TRUE
)
scott_norm$sample <- scott_metadata$sample
scott_norm$batch <- scott_metadata$pt_id
write.table(scott_norm, file = 'results/norm/scott_norm2.tsv', sep='\t')

virazels_norm = ADTnorm(
  cell_x_adt = virazels_matrix, 
  cell_x_feature = virazels_metadata, 
  save_outpath = 'plots/adtnorm/Virazels_2025/', 
  study_name = 'virazels',
  marker_to_process = NULL,
  bimodal_marker = NULL,
  trimodal_marker = 'CD4',
  brewer_palettes = "Dark2",
  target_landmark_location = 'fixed',
  save_fig = TRUE
)
virazels_norm$sample <- virazels_metadata$sample
virazels_norm$batch <- virazels_metadata$batch
write.table(virazels_norm, file = 'results/norm/virazels_norm2.tsv', sep='\t')


# THE FOLLOWING PART WAS NOT USED
# WE DECIDED TO GO MERGE DATASETS AFTER INDIVIDUAL PROTEIN NORMALIZATION

gildea_metadata$temp <- gildea_metadata$sample
bosticardo_metadata$temp <- bosticardo_metadata$sample
scott_metadata$temp <- scott_metadata$sample
virazels_metadata$temp <- virazels_metadata$sample

gildea_metadata$sample <- gildea_metadata$batch
bosticardo_metadata$sample <- bosticardo_metadata$run
scott_metadata$sample <- scott_metadata$pt_id
virazels_metadata$sample <- virazels_metadata$batch

gildea_metadata$batch <- 'gildea'
bosticardo_metadata$batch <- 'bosticardo'
scott_metadata$batch <- 'scott'
virazels_metadata$batch <- 'virazels'

gildea_metadata <- gildea_metadata[, c('sample','batch')]
bosticardo_metadata <- bosticardo_metadata[, c('sample','batch')]
scott_metadata <- scott_metadata[, c('sample','batch')]
virazels_metadata <- virazels_metadata[, c('sample','batch')]

matrix <- rbind(gildea_matrix, scott_matrix, virazels_matrix)
metadata <- rbind(gildea_metadata, scott_metadata, virazels_metadata)

norm = ADTnorm(
  cell_x_adt = matrix, 
  cell_x_feature = metadata, 
  save_outpath = 'plots/adtnorm/all3/', 
  study_name = 'all3',
  marker_to_process = NULL,
  bimodal_marker = NULL,
  trimodal_marker = 'CD4',
  brewer_palettes = "Dark2",
  target_landmark_location = 'fixed',
  save_fig = TRUE
)
norm$sample <- metadata$sample
norm$batch <- metadata$batch
write.table(norm, file = 'results/all3/ADT/all3_norm2.tsv', sep='\t')
