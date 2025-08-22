library(Seurat)
library(rhdf5)
library(Matrix)
library(R.utils)
library(dplyr)
library(scCustomize)
library(SeuratDisk)
### taken from DropletUtils library
write10xCounts <- function(path, x, barcodes=colnames(x), gene.id=rownames(x), gene.symbol=gene.id, gene.type="Gene Expression",
                           overwrite=FALSE, type=c("auto", "sparse", "HDF5"), genome="unknown", version=c("2", "3"),
                           chemistry="Single Cell 3' v3", original.gem.groups=1L, library.ids="custom"){
  # Doing all the work on a temporary location next to 'path', as we have permissions there.
  # This avoids problems with 'path' already existing.
  temp.path <- tempfile(tmpdir=dirname(path)) 
  on.exit({ 
    if (file.exists(temp.path)) { unlink(temp.path, recursive=TRUE) } 
  })
  # Checking the values.
  if (length(gene.id)!=length(gene.symbol) || length(gene.id)!=nrow(x)) {
    stop("lengths of 'gene.id' and 'gene.symbol' must be equal to 'nrow(x)'")
  }
  if (ncol(x)!=length(barcodes)) { 
    stop("'barcodes' must of of the same length as 'ncol(x)'")
  }
  # Determining what format to save in.
  version <- match.arg(version)
  type <- .type_chooser(path, match.arg(type))
  if (type=="sparse") {
    .write_sparse(temp.path, x, barcodes, gene.id, gene.symbol, gene.type, version=version)
  } else {
    .write_hdf5(temp.path, genome, x, barcodes, gene.id, gene.symbol, gene.type, version=version)
  }
  # We don't put this at the top as the write functions might fail; 
  # in which case, we would have deleted the existing 'path' for nothing.
  if (overwrite) {
    unlink(path, recursive=TRUE)
  } else if (file.exists(path)) { 
    stop("specified 'path' already exists")
  }
  file.rename(temp.path, path)
  return(invisible(TRUE))
}
#' @importFrom utils write.table
#' @importFrom Matrix writeMM
#' @importFrom R.utils gzip
.write_sparse <- function(path, x, barcodes, gene.id, gene.symbol, gene.type, version="2") {
  dir.create(path, showWarnings=FALSE)
  gene.info <- data.frame(gene.id, gene.symbol, stringsAsFactors=FALSE)
  if (version=="3") {
    gene.info$gene.type <- rep(gene.type, length.out=nrow(gene.info))
    mhandle <- file.path(path, "matrix.mtx")
    bhandle <- gzfile(file.path(path, "barcodes.tsv.gz"), open="wb")
    fhandle <- gzfile(file.path(path, "features.tsv.gz"), open="wb")
    on.exit({
      close(bhandle)
      close(fhandle)
    })
  } else {
    mhandle <- file.path(path, "matrix.mtx")
    bhandle <- file.path(path, "barcodes.tsv")
    fhandle <- file.path(path, "genes.tsv")
  }
  writeMM(x, file=mhandle)
  write(barcodes, file=bhandle)
  write.table(gene.info, file=fhandle, row.names=FALSE, col.names=FALSE, quote=FALSE, sep="\t")
  if (version=="3") {
    # Annoyingly, writeMM doesn't take connection objects.
    gzip(mhandle)
  }
  return(NULL)
}
.write_hdf5 <- function(path, genome, x, barcodes, gene.id, gene.symbol, gene.type, version="3",
                        chemistry="Single Cell 3' v3", original.gem.groups=1L, library.ids="custom"){
  path <- path.expand(path) # protect against tilde's.
  h5createFile(path)
  if (version=="3") {
    group <- "matrix"
  } else {
    group <- genome
  }
  h5createGroup(path, group)
  h5write(barcodes, file=path, name=paste0(group, "/barcodes"))
  # Saving feature information.
  if (version=="3") {
    h5createGroup(path, file.path(group, "features"))
    h5write(gene.id, file=path, name=paste0(group, "/features/id"))
    h5write(gene.symbol, file=path, name=paste0(group, "/features/name"))
    h5write(rep(gene.type, length.out=length(gene.id)),
            file=path, name=paste0(group, "/features/feature_type"))
    h5write("genome", file=path, name=paste0(group, "/features/_all_tag_keys"))
    h5write(rep(genome, length.out=length(gene.id)),
            file=path, name=paste0(group, "/features/genome"))
    # Writing attributes.
    h5f <- H5Fopen(path)
    h5g <- H5Gopen(h5f, "/")
    h5writeAttribute(chemistry, h5obj=h5g, name="chemistry_description", variableLengthString=TRUE, asScalar=TRUE, encoding="UTF-8")
    h5writeAttribute("matrix", h5obj=h5g, name="filetype", variableLengthString=TRUE, asScalar=TRUE, encoding="UTF-8")
    h5writeAttribute(library.ids, h5obj=h5g, name="library_ids", variableLengthString=TRUE, asScalar=TRUE, encoding="UTF-8")
    h5writeAttribute(original.gem.groups, h5obj=h5g, name="original_gem_groups")
    h5writeAttribute(as.integer(version) - 1L, h5obj=h5g, name="version") # this is probably correct.
    H5Gclose(h5g)
    H5Fclose(h5f)
  } else {
    h5write(gene.id, file=path, name=paste0(group, "/genes"))
    h5write(gene.symbol, file=path, name=paste0(group, "/gene_names"))
  }
  # Saving matrix information.
  x <- as(x, "CsparseMatrix")
  h5write(x@x, file=path, name=paste0(group, "/data"))
  h5write(dim(x), file=path, name=paste0(group, "/shape"))
  h5write(x@i, file=path, name=paste0(group, "/indices")) # already zero-indexed.
  h5write(x@p, file=path, name=paste0(group, "/indptr"))
  return(NULL)
}
.type_chooser <- function(path, type) {
  if (type=="auto") {
    type <- if (grepl("\\.h5", path)) "HDF5" else "sparse"
  }
  type
}

save_seurat_and_h5 <- function(seurat_obj, results_dir, assay_name, stage_label, layer) {
  stage_dir <- file.path(results_dir, assay_name, stage_label)
  dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
  
  sce_obj <- as.SingleCellExperiment(seurat_obj)
  saveRDS(seurat_obj, file.path(stage_dir, paste0(assay_name, "_", stage_label, ".rds")))
  saveRDS(sce_obj,   file.path(stage_dir, paste0(assay_name, "_", stage_label, "_sce.rds")))
  
  counts_mat <- GetAssayData(seurat_obj, slot = layer, assay = assay_name)
  
  write10xCounts(
    path = file.path(stage_dir, paste0(assay_name, "_", stage_label, "_10x")),
    x = counts_mat,
    gene.id = rownames(counts_mat),
    gene.symbol = rownames(counts_mat),
    gene.type = ifelse(assay_name == "RNA", "Gene Expression", "Antibody Capture"),
    overwrite = TRUE,
    version = "3"
  )
  
  meta <- seurat_obj@meta.data
  meta$barcode <- rownames(meta)
  write.csv(
    meta,
    file = file.path(stage_dir, paste0(assay_name, "_", stage_label, "_10x_metadata.csv")),
    row.names = FALSE
  )
  
  # We save only a .h5ad file for the normalized (and filtered) counts
  # AnnData.X will contain normalized count matrix
  # PCA embeddings will be saved in AnnData.obsm
  if (stage_label == 'filtered_normalized') {
    seurat_obj <- scCustomize::Convert_Assay(seurat_obj, convert_to = 'V3')
    seurat_obj[["RNA"]]@counts <- matrix(nrow = 0, ncol = 0)
    seurat_obj[["RNA"]]@scale.data <- matrix(nrow = 0, ncol = 0)
    SeuratDisk::SaveH5Seurat(seurat_obj, filename = file.path(stage_dir, paste0(assay_name, "_", stage_label, ".h5Seurat")), overwrite = TRUE)
    SeuratDisk::Convert(source = file.path(stage_dir, paste0(assay_name, "_", stage_label, ".h5Seurat")),  dest = 'h5ad', overwrite = TRUE)
  }
}