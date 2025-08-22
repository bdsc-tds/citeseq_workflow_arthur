#!/bin/bash

#SBATCH --chdir=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/
#SBATCH --account rgottar1_citeseq
#SBATCH --time 00-6:00:00
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 64gb
#SBATCH -o /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-output_%j.out
#SBATCH -e /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-errors_%j.err


# === Bosticardo_2024 ===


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

#wget -O "$DATA_DIR/bosticardo.rds.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274284/suppl/GSE274284%5FcelltypeObjects.S.Rds.gz
#gunzip "$DATA_DIR/bosticardo.rds.gz"

wget -O "$DATA_DIR/bosticardo2.rds.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274284/suppl/GSE274284%5FcelltypeObjects.US.Rds.gz
gunzip "$DATA_DIR/bosticardo2.rds.gz"

### module load singularityce

#### singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/bosticardo2024.R "$DATA_DIR" "$RESULTS_DIR"
