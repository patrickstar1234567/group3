# Figure 2B Hi-C contact maps

These scripts reproduce the three Hi-C heatmaps of the *Drosophila* bithorax complex on chromosome 3R (dm6) from [GEO GSE198760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198760). Each panel sums the two 5 kb contact matrices for one group (Ras3 control, Cp190-KO, or CTCF-KO). The panels share a contact-count scale from 0 to 160. The green dashed lines mark the reference positions at 16,799,278 and 16,874,278 bp.

## Plot from the included CSVs

From the repository root, install the Python dependencies and run the plotting script from `results/fig2b`. The script looks for the six CSVs in the current working directory.

```bash
python -m pip install numpy pandas matplotlib h5py
cd results/fig2b
python ../../code/fig2b/plot_Fig2B.py
```

The script writes `Fig2B_restored.png` and `Fig2B_restored.pdf` to `results/fig2b/`. The repository also includes [Fig2B.png](../../results/fig2b/Fig2B.png) for preview.

## Re-extract the six matrices from GEO

Download the supplementary `*_05k_dm6.gcmap.gz` file for each sample and place it in `data/raw/hic/`. `extract_bithorax_gcmap.py` also accepts an unpacked `.gcmap`. Use the output names below because the plotting script expects them.

| Group | Replicate | GEO sample | CSV filename |
| --- | --- | --- | --- |
| Ras3 control | 1 | [GSM5956402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956402) | `RAS3_dm6_bithorax_5kb.csv` |
| Ras3 control | 2 | [GSM5956403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956403) | `RAS3_rep2_dm6_bithorax_5kb.csv` |
| Cp190-KO (CPR6) | 1 | [GSM5956404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956404) | `CPR6_dm6_bithorax_5kb.csv` |
| Cp190-KO (CPR6) | 2 | [GSM5956405](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956405) | `CPR6_rep2_dm6_bithorax_5kb.csv` |
| CTCF-KO | 1 | [GSM5956406](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956406) | `CTCF_dm6_bithorax_5kb.csv` |
| CTCF-KO | 2 | [GSM5956407](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956407) | `CTCF_rep2_dm6_bithorax_5kb.csv` |

From the repository root, run the following Bash command for Ras3 replicate 1. Repeat for the other five samples using the corresponding accession and CSV filename.

```bash
python code/fig2b/extract_bithorax_gcmap.py \
  --gcmap data/raw/hic/GSM5956402_*_05k_dm6.gcmap.gz \
  --chrom 3R --start 16570000 --end 17100000 \
  --out results/fig2b/RAS3_dm6_bithorax_5kb.csv
```

The extraction window (`chr3R:16,570,000–17,100,000`, end exclusive) matches the six included 106 × 106 matrices and includes the flanks around the labeled bithorax interval. The script reads the `5kb` dataset from each HDF5 file and writes the bin start coordinates as both the row and column labels. Keep this window when regenerating the figure because the plotting script uses fixed tick positions.
