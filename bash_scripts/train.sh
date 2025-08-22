#!/bin/bash --login

#SBATCH --chdir=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/
##SBATCH --partition gpu
##SBATCH --gres gpu:1
##SBATCH --gres-flags enforce-binding

#SBATCH --output /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/model-output_%j.out
#SBATCH --error /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/model-errors_%j.err

#SBATCH --time=00-04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=64gb

dcsrsoft use 20241118
module load miniforge3/24.11.3-2
conda_init
conda activate citeseq-fm

python citeseq-fm/scripts/train_prediction.py --config citeseq-fm/config/all3_phenotype_pca.json
