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

module load singularityce

singularity exec cite.sif Rscript r_scripts/integration.R
