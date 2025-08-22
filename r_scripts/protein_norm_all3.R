library(Seurat)

gildea <- read.table('results/Gildea_2024/ADT/norm/Gildea_2024_norm2.tsv', sep = '\t', row.names = 1, header = TRUE)
scott <- read.table('results/Scott_2021/ADT/norm/Scott_2021_norm2.tsv', sep = '\t', row.names = 1, header = TRUE)
virazels <- read.table('results/Virazels_2025/ADT/norm/Virazels_2025_norm2.tsv', sep = '\t', row.names = 1, header = TRUE)

# Here we decided to remove batch. If we don't the cellxhaustive output gives a combination of only 3 markers.
gildea$batch <- NULL
scott$batch <- NULL
virazels$batch <- NULL

all <- rbind(gildea, scott, virazels)

write.table(all, file = 'results/all3/ADT/norm/all3_norm_ind.tsv', sep = '\t')
