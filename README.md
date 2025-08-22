# Single-cell Multiomics Integration and Phenotype Prediction

This repository contains the processing pipeline, dataset curation, and machine learning models used to integrate and analyze **CITE-seq datasets** with clinical endpoints, across multiple studies.  

We processed **over 210,000 single cells** across diverse experimental conditions, linking **RNA transcriptomic profiles** with **surface protein (ADT) counts**, and applied machine learning to predict immune cell phenotypes.

---

## 🔬 Project Overview

- **Data curation**: Collected raw CITE-seq datasets from published studies with clinical/experimental endpoints.  
- **Data processing**:
  - Ensuring consistent metadata across datasets
  - Removing batch effects in the single cell RNA data (CCA Seurat integration, Harmony integration and Azimuth integration)
  - Merging RNA data from datasets
  - Normalizing protein counts (ADT) with ADTnorm
  - Merging normalized protein counts from datasets and running cellxhaustive on it
    - Output : 11 cell phenotypes (5 markers combination)
- **Modeling** (`citeseq-fm`):
  - Models: Logistic Regression, XGBoost, and a custom PyTorch MLP.  
  - Task: Prediction of **11 cell phenotypes** directly from single-cell **RNA data only**.  
  - Achieved **70% accuracy** and **60% recall (avg)**.  

---

## 📂 Repository Structure

Raw data downloaded from the internet are stored in `data/`.

Processed results are stored under `results/` by dataset:

```text
results/
├── Bosticardo_2024 (not finished)
├── Gildea_2024
├── Park_2025 (not finished)
├── Rahman_2025 (not finished)
├── Scott_2021
├── Unterman_2021 (not finished)
├── Virazels_2025
└── all3 (combined dataset)
```


Each dataset folder follows a common structure:

- **RNA/**
  - `raw/`: Raw counts + metadata.  
  - `filtered/`: Post-QC RNA counts.  
  - `filtered_normalized/`: Normalized RNA counts.  
  - `integrated/` or `harmony_integrated/`: RNA after batch correction.  
  - `azimuth/`: Reference-based RNA embeddings and annotations.  

- **ADT/**
  - `raw/`: Raw protein counts.  
  - `filtered/`: Post-QC ADT counts.  
  - `norm/`: Normalized protein counts using `ADTnorm` as well as annotations output from `cellxhaustive`.  

R scripts are stored in `r_scripts/`.

Bash scripts are stored in `bash_scripts/`.

`citeseq-fm/` is the machine learning model directory. `out_refactored/` is the output of the model training.

`cellxhaustive/` is the tool to assign cell phenotypes or cell types to the cells. `cellxhaustive_logs/` is the directory to store the corresponding logs. `markers.txt` is the text file containing the 8 markers used to assign phenotypes.

Lastly, `renv/` and `renv.lock` define the R environment. All R scripts were launched using the `arthur_patch_4.4.2.sif` singularity container.

---

## ⚙️ Processing Pipeline

All datasets were processed using **R scripts** that were launched via **SLURM batch jobs** (`bash_scripts/*.sh`), which call the corresponding (script names are different between the two) `r_scripts/*.R`. The **SLURM batch jobs** can also launch **python scripts**.

Every **python scripts** were run using the `citeseq-fm` conda environment.

Each dataset required specific preprocessing due to differences in file formats and experimental design. They were most of them often inconsistent and required dataset-specific handling. Below are examples:

---

### **Gildea_2024**
- Inspired by the lab’s GitHub pipeline :  https://github.com/giannarelli-lab/Immune-checkpoint-landscape-of-human-atherosclerosis-and-influence-of-cardiometabolic-factors
- Data was split into **4h** and **24h** timestamps.  
- Processing steps:
  1. Load data via `Read10X()`.  
  2. Separate hashing counts (`CMO` tags) and store as `HTO` assay.  
  3. Create `RNA` and `ADT` assays inside a Seurat object.  
  4. Normalize hashing with **CLR** and run **HTODemux** for demultiplexing.  
  5. Select **singlet cells** only.  
  6. Map `hash.ID` to experimental conditions (e.g., `CTLA4-4h`, `PD1-24h`, `PBMC-1-4h`, etc.). This was only possible because of the GitHub.
  7. Extract `RNA` and `ADT` count matrices and harmonize metadata with batch labels (`4h`, `24h`).  
  8. Merge both experiments (4h + 24h).  

---

### **Scott_2021**
- Input was a **combined MTX file** containing both RNA and ADT counts.  
- Processing steps:
  1. Load matrix via `ReadMtx()`.  
  2. Split into RNA (first 20057 rows) and ADT (remaining rows).  
  3. Clean feature names (`_ADT` suffix removed).  
  4. Load metadata (`pheno.csv`) and merge with counts.  
  5. Ensure consistent cell naming (`sampleID_cellID`).  
  6. Create Seurat objects for RNA and ADT separately.  
  7. Filter out cells from patient `pt_id = 2055` because the associated data was really bad.  

---

### **Virazels_2025**
- Counts provided as **TSV files**.  
- Processing steps:
  1. Read `barcodes.tsv`, `features.tsv`, and `matrix.tsv` separately for RNA and ADT.  
  2. Construct metadata: batch (`M*`) and sample/week (`S*`) extracted from barcode names.  
  3. Align cells across RNA and ADT by intersecting common cell barcodes.  
  4. Reorder count matrices and metadata to maintain alignment.  

---

### **all3**
- The dataset is the concatenation of **Gildea_2024**, **Scott_2021** and **Virazels_2025** after individual filtering.
- The RNA data was integrated using Harmony and Azimuth.
- The protein counts were concatenated after individual normalization.
- This dataset was mainly used for the machine learning part.

---

### **Other Datasets**
- **Bosticardo_2024**, **Unterman_2021**, followed similar processing but remain unfinished because of complex processing :
  - Load raw counts.  
  - Split into RNA/ADT.
  - Demultiplex.
  - Normalize RNA (log normalization) and ADT (`ADTnorm`).
  - Save results in `.rds`, `.h5Seurat`, `.h5ad`, and 10x-like formats for downstream analysis.

- **McNamara_2022** was removed because the metadata was missing information for around 50000 cells (for a total of 150000 cells).

- **Park_2025**, **Rahman_2025** are datasets with great experimental settings but were not processed yet.

---

## 🖥️ Running the Pipeline

1. **Submit jobs with SLURM**  
   Example:
   ```bash
   sbatch bash_scripts/gildea.sh
   ```
   This will execute the corresponding R script:
   ```bash
   Rscript r_scripts/gildea2024.R
   ```

2. **Outputs saved in `results/<dataset>/`**
   Multiple formats are exported:
   - `.rds` (R native format).
   - `.h5Seurat` / `.h5ad` (for python).
   - Only for RNA, 10X format MTX (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`)

`bash_scripts/master.sh` is the script that will process every dataset at once (from downloading the data to filtering the counts).

## 📊 Machine Learning `citeseq-fm`

Training was performed using processed RNA counts only.
Models:
- Logistic Regression.
- XGBoost.
- Custom PyTorch Multi-Layer Perceptron wrapped in Sklearn.

Prediction task: classify cells into 11 phenotypes.
Performance with PyTorch MLP (best performing model):
- Accuracy: ~70%.
- Average Recall: ~60%.

## Tools

To download `citeseq-fm`:
```bash
git clone git@github.com:bdsc-tds/citeseq-fm.git
```

To download `cellxhaustive`:
```bash
pip install -i https://test.pypi.org/simple/ cellxhaustive --extra-index-url https://pypi.python.org/simple
```

To download `ADTnorm`:
```R
# install.packages("remotes")
remotes::install_github("yezhengSTAT/ADTnorm", build_vignettes = FALSE)
```