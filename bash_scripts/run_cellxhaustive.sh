#!/bin/bash --login

#SBATCH --chdir=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/
#SBATCH --account rgottar1_citeseq
#SBATCH --time 00-8:00:00
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 128gb
#SBATCH -o /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-output_%j.out
#SBATCH -e /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-errors_%j.err

dcsrsoft use 20241118
module load miniforge3/24.11.3-2
conda_init
conda activate citeseq-fm

python cellxhaustive/src/cellxhaustive/cellxhaustive.py -c cellxhaustive/src/data/config/major_cell_types.yaml -i results/all3/ADT/norm/all3_norm_ind.tsv -m markers.txt -o results/all3/ADT/norm/all3_ann.tsv --log cellxhaustive_logs/results.log -a 8 -e CD4 -q 0.9 -r 10 -t 4

#python cellxhaustive/src/cellxhaustive/cellxhaustive.py -c cellxhaustive/src/data/config/major_cell_types.yaml -i results/norm/gildea_norm2.tsv -m markers.txt -o results/Gildea_2024/ADT/Gildea_2024_ann.tsv --log results/results.log -a 8 -q 0.9 -r 10 -t 4

#python cellxhaustive/src/cellxhaustive/cellxhaustive.py -c cellxhaustive/src/data/config/major_cell_types.yaml -i results/norm/scott_norm2.tsv -m markers.txt -o results/Scott_2021/ADT/Scott_2021_ann.tsv --log results/results.log -a 8 -e CD4 -q 0.9 -r 10 -t 4

#python cellxhaustive/src/cellxhaustive/cellxhaustive.py -c cellxhaustive/src/data/config/major_cell_types.yaml -i results/norm/virazels_norm2.tsv -m markers.txt -o results/Virazels_2025/ADT/Virazels_2025_ann.tsv --log results/results.log -a 8 -e CD4 -q 0.9 -r 10 -t 4
