#!/bin/bash

#SBATCH --chdir=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/
#SBATCH --account rgottar1_citeseq
#SBATCH --time 00-8:00:00
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 128gb
#SBATCH -o /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-output_%j.out
#SBATCH -e /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-errors_%j.err


mkdir -p data


# === Gildea_2024 ===


DATA_DIR="data/Gildea_2024"
RESULTS_DIR="results/Gildea_2024"

mkdir -p "$DATA_DIR"
mkdir -p "$RESULTS_DIR"

if [ ! -f "data/Gildea_2024.tar" ]; then
  wget -O data/Gildea_2024.tar "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE246317&format=file"

  tar -xf data/Gildea_2024.tar -C "$DATA_DIR"

  mkdir -p "$DATA_DIR/4h" "$DATA_DIR/24h"

  mv "$DATA_DIR"/GSM7866650_4h_* "$DATA_DIR/4h/"
  mv "$DATA_DIR"/GSM7866653_24h_* "$DATA_DIR/24h/"

  mv "$DATA_DIR/4h/"*barcodes.tsv.gz "$DATA_DIR/4h/barcodes.tsv.gz"
  mv "$DATA_DIR/4h/"*features.tsv.gz "$DATA_DIR/4h/features.tsv.gz"
  mv "$DATA_DIR/4h/"*matrix.mtx.gz "$DATA_DIR/4h/matrix.mtx.gz"

  mv "$DATA_DIR/24h/"*barcodes.tsv.gz "$DATA_DIR/24h/barcodes.tsv.gz"
  mv "$DATA_DIR/24h/"*features.tsv.gz "$DATA_DIR/24h/features.tsv.gz"
  mv "$DATA_DIR/24h/"*matrix.mtx.gz "$DATA_DIR/24h/matrix.mtx.gz"

fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/gildea2024.R "$DATA_DIR" "$RESULTS_DIR"


# === Bosticardo_2024 ===
# THIS DATASET WAS NOT USED


DATA_DIR="data/Bosticardo_2024"
RESULTS_DIR="results/Bosticardo_2024"

mkdir -p "$DATA_DIR"
mkdir -p "$RESULTS_DIR"

if [ ! -d "$DATA_DIR/counts" ]; then
  wget -O "$DATA_DIR/counts.tar.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274284/suppl/GSE274284%5FCountsH5mat.tar.gz
  mkdir -p "$DATA_DIR/counts"
  tar -xf "$DATA_DIR/counts.tar.gz" -C "$DATA_DIR/counts"
fi

if [ ! -d "$DATA_DIR/demuxlet" ]; then
  wget -O "$DATA_DIR/demuxlet.tar.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274284/suppl/GSE274284%5FdemuxletResults.tar.gz
  tar -xf "$DATA_DIR/demuxlet.tar.gz" -C "$DATA_DIR"
fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/bosticardo2024.R "$DATA_DIR" "$RESULTS_DIR"


# === Scott_2021 ===


DATA_DIR="data/Scott_2021"
RESULTS_DIR="results/Scott_2021"

mkdir -p "$DATA_DIR"
mkdir -p "$RESULTS_DIR"

if [ ! -f "$DATA_DIR/barcodes.tsv" ]; then
  wget -O "$DATA_DIR/barcodes.tsv.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Fbarcodes%5Fv2.tsv.gz
  gunzip "$DATA_DIR/barcodes.tsv.gz"
fi

if [ ! -f "$DATA_DIR/matrix.mtx" ]; then
  wget -O "$DATA_DIR/matrix.mtx.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Fcountsmatrix%5Fv2.mtx.gz
  gunzip "$DATA_DIR/matrix.mtx.gz"
fi

if [ ! -f "$DATA_DIR/features.tsv" ]; then
  wget -O "$DATA_DIR/features.tsv.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Ffeats%5Fv2.tsv.gz
  gunzip "$DATA_DIR/features.tsv.gz"
fi

if [ ! -f "$DATA_DIR/pheno.csv" ]; then
  wget -O "$DATA_DIR/pheno.csv.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Fgeo%5Fpheno%5Fv2.csv.gz
  gunzip "$DATA_DIR/pheno.csv.gz"
fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/scott2021.R "$DATA_DIR" "$RESULTS_DIR"


# === Virazels_2025 ===


DATA_DIR="data/Virazels_2025"
RESULTS_DIR="results/Virazels_2025"

mkdir -p "$DATA_DIR/rna"
mkdir -p "$DATA_DIR/adt"
mkdir -p "$RESULTS_DIR"

if [ ! -f "$DATA_DIR/adt/matrix.tsv" ]; then
  wget -O "$DATA_DIR/rna/barcodes.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Fbarcodes.tsv.gz"
  gunzip "$DATA_DIR/rna/barcodes.tsv.gz"
  cp "$DATA_DIR/rna/barcodes.tsv" "$DATA_DIR/adt/barcodes.tsv"

  wget -O "$DATA_DIR/rna/features.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Ffeatures.tsv.gz"
  gunzip "$DATA_DIR/rna/features.tsv.gz"

  wget -O "$DATA_DIR/adt/features.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Ffeatures%5Fadt.tsv.gz"
  gunzip "$DATA_DIR/adt/features.tsv.gz"

  wget -O "$DATA_DIR/rna/matrix.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Fmatrix.tsv.gz"
  gunzip "$DATA_DIR/rna/matrix.tsv.gz"

  wget -O "$DATA_DIR/adt/matrix.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Fmatrix%5Fadt.tsv.gz"
  gunzip "$DATA_DIR/adt/matrix.tsv.gz"
fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/virazels2025.R "$DATA_DIR" "$RESULTS_DIR"
