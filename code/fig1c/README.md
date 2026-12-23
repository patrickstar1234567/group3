# Reproduction of Figure 1C

This repository documents the process and methodology used to reproduce **Figure 1C** from the study *"Topological screen identifies hundreds of Cp190- and CTCF-dependent Drosophila chromatin insulator elements"* (Kahn et al., 2023).

The goal is to generate a hierarchical clustering dendrogram of Hi-C data to compare the chromatin topological similarity between **Control (Ras3)**, **Cp190-KO (CP-R6)**, and **CTCF-KO (CTCF 19.7-1c)** *Drosophila* cell lines.

## 1. Prerequisites

### Data Source
The raw Hi-C contact maps were obtained from the Gene Expression Omnibus (GEO) under accession **GSE198760**.
- **Format**: `.gcmap.gz` (gzip-compressed HDF5 files)
- **Analysis Resolution**: 40kb (extracted from the `/chr/40kb` dataset inside each `.gcmap` file)
- **Genome Build**: dm6 *(note: the paper reports using dm3 coordinates for cross-dataset comparisons and dm6 for visualization/reporting)*
- **Chromosomes Analyzed**: `chr2L`, `chr2R`, `chr3L`, `chr3R`, `chrX`

| Sample Name | Condition | GEO Accession | File Name |
| :--- | :--- | :--- | :--- |
| **Ras3_rep1** | Control | GSM5956402 | `GSM5956402_RAS3_rep1_05k_dm6.gcmap.gz` |
| **Ras3_rep2** | Control | GSM5956403 | `GSM5956403_RAS3_rep2_05k_dm6.gcmap.gz` |
| **CPR6_rep1** | Cp190-KO | GSM5956404 | `GSM5956404_CPR6_rep1_05k_dm6.gcmap.gz` |
| **CPR6_rep2** | Cp190-KO | GSM5956405 | `GSM5956405_CPR6_rep2_05k_dm6.gcmap.gz` |
| **CTCF_rep1** | CTCF-KO | GSM5956406 | `GSM5956406_CTCF_rep1_05k_dm6.gcmap.gz` |
| **CTCF_rep2** | CTCF-KO | GSM5956407 | `GSM5956407_CTCF_rep2_05k_dm6.gcmap.gz` |

### Environment & Tools
The analysis is implemented in **R** using base R (`stats`, `utils`, `graphics`) and the Bioconductor package **`rhdf5`**.

**Required R Package:**
```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("rhdf5")
```
## 2. Methodology

The reproduction follows the statistical methods described in the original paper:
1. **Data Extraction**: Decompressed each `.gcmap.gz` file to a temporary `.h5` file and extracted the **40kb resolution** contact matrix (`/<chr>/40kb`) and no-data flags (`/<chr>/40kb-bNoData`) for `chr2L`, `chr2R`, `chr3L`, `chr3R`, and `chrX`.
2. **Bin Filtering**: Retained only bins that, across **all six experiments**, are not flagged as no-data (`TRUE` or `1`) and have at least **2 non-zero contact entries** (`rowSums(matrix > 0, na.rm = TRUE) >= 2`).
3. **Contact-Pair Selection**: Extracted the **upper triangle** of each chromosome matrix, excluding the diagonal (`bins_apart >= 1`) and pairs separated by more than **40 bins** (`40 × 40 kb = 1.6 Mb`), keeping only pairs where both bins are valid in all six experiments.
4. **Correlation & Clustering**: Combined comparable bin pairs across all five chromosomes, calculated pairwise **Spearman rank correlations (ρ)** using `pairwise.complete.obs`, computed the distance matrix as **`1 - |ρ|`**, and performed **Hierarchical Clustering** using the **Average Linkage (UPGMA)** method (`hclust(..., method = "average")`).
5. **Robustness Check (Fig. S4)**: Repeated the hierarchical clustering across four parameter combinations—Spearman (`ρ`) and Pearson (`r`) correlation paired with `average` (UPGMA) and `complete` linkage—to verify whether cluster structure is stable across methods.

## 3. Step-by-Step Reproduction Guide

### Step 1: Download and Organize Data
Download the six `dm6.gcmap.gz` files from GEO (`GSE198760`) and place them in a folder named `HiC_Data/` at the root of the repository. Keep them compressed as `.gcmap.gz`—the script handles decompression automatically.

### Step 2: Automatic File & Label Validation
When executed, `figure1C_clustering.R` automatically verifies the input files before reading any matrices:
- Confirms that **exactly 6** `dm6.gcmap.gz` files exist in `HiC_Data/`.
- Explicitly matches each filename to its condition: `RAS3` → `Control`, `CPR6` → `Cp190-KO`, and `CTCF` → `CTCF-KO` (stopping with an error if any filename is unrecognized).
- Extracts the replicate number (`_rep([0-9]+)_`) as an integer and sorts samples in the paper's order: `Control`, `Cp190-KO`, `CTCF-KO`.
- Prints a summary table of assigned labels and filenames for quick verification.

### Step 3: Run the Analysis Script
Run `figure1C_clustering.R` from the repository root (either via terminal or inside RStudio with the working directory set to the repository root).

**Command:**
```bash
Rscript figure1C_clustering.R
```

**Key R Code Logic:**
```r
# 1. Read 40kb matrix and no-data flags from temporary HDF5 file
matrices[[chr]] <- h5read(tmp, paste0("/", chr, "/", resolution))
flags           <- h5read(tmp, paste0("/", chr, "/", resolution, "-bNoData"))
no_data[[chr]]  <- as.character(flags) %in% c("TRUE", "1")

# 2. Keep valid bins across all six experiments
has_data <- !s$no_data[[chr]]
enough   <- rowSums(s$matrices[[chr]] > 0, na.rm = TRUE) >= min_contacts
keep     <- keep & has_data & enough

# 3. Extract upper-triangle pairs within 40 bins (<= 1.6 Mb)
bins_apart <- col(first_matrix) - row(first_matrix)
both_good  <- outer(good_bins[[chr]], good_bins[[chr]], "&")
use        <- bins_apart >= 1 & bins_apart <= max_bins_apart & both_good

# 4. Spearman correlation & hierarchical clustering (UPGMA)
correlation <- cor(contacts, method = "spearman", use = "pairwise.complete.obs")
distance    <- 1 - abs(correlation)
tree        <- hclust(as.dist(distance), method = "average")
```

## 5. Output
The script prints the leaf ordering for each robustness variant to the console and saves the following files to `results/fig1c/`:
- `results/fig1c/figure1C_clustering.png` — Reproduced hierarchical clustering dendrogram (`1600 × 1300 px`, `200 dpi`).
- `results/fig1c/figure1C_spearman_matrix.csv` — Pairwise Spearman correlation matrix rounded to 5 decimal places.
- `results/fig1c/figure1C_robustness.png` — 2×2 robustness check dendrogram grid (`2000 × 1800 px`, `200 dpi`) comparing `spearman`/`pearson` correlation and `average`/`complete` linkage.

