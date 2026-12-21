# RNA-seq 差異表現 + GO 富集分析（負責：Aaron）

問題：剔除 Cp190 或 CTCF 之後，哪些基因表現改變？這些基因集中在哪些生物功能？

資料：GEO **GSE198761**，6 個樣本（每個樣本有 str1、str2 兩個檔），dm6 座標。

| 樣本 | 組別 | GEO |
|---|---|---|
| Ras3_rep1 / rep2 | Control | GSM5956408 / GSM5956409 |
| CPR6_rep1 / rep2 | Cp190-KO | GSM5956410 / GSM5956411 |
| CTCF_rep1 / rep2 | CTCF-KO | GSM5956412 / GSM5956413 |

## 一次跑完

```bash
conda activate fp-r                    # 第一次要先建環境：conda env create -f code/env/r-go.yml
bash code/download_data.sh go          # 下載 12 個 BED 檔到 data/raw/rnaseq/
bash code/go_analysis/run_go.sh        # 依序跑 01 → 02 → 03
```

不想用 conda、習慣 RStudio 的話：在 R 裡先裝套件，再在 repo 根目錄用 Terminal 跑 `Rscript`：

```r
install.packages("BiocManager")
BiocManager::install(c("rtracklayer", "GenomicRanges", "GenomicFeatures",
  "TxDb.Dmelanogaster.UCSC.dm6.ensGene", "org.Dm.eg.db", "DESeq2",
  "clusterProfiler", "enrichplot", "ggplot2", "stringr"))
```

## 三個步驟

| 步驟 | 指令 | 輸入 → 輸出 |
|---|---|---|
| 1. 算 count matrix | `Rscript code/go_analysis/01_count_matrix.R --input data/raw/rnaseq --output data/processed/rnaseq_gene_counts.csv` | BED 檔 → count matrix |
| 2. 差異表現 | `Rscript code/go_analysis/02_deseq2.R --input data/processed/rnaseq_gene_counts.csv --output results/go_analysis` | count matrix → `DE_*.csv`、`Volcano_*.png`、`PCA_samples.png`、`DE_summary.txt` |
| 3. GO 富集 | `Rscript code/go_analysis/03_go_enrichment.R --input results/go_analysis --output results/go_analysis` | DE 表 → `GO_*.csv`、`GO_*_dotplot.png` |

`run_go.sh` 就是依序跑這三行。

門檻：padj < 0.05 且 |log2FC| > 1；GO 用 Biological Process、BH 校正。

## 跟前一屆（1141 group1）做法的差別

1. **count 的算法**：GEO 的 BED 檔第 4 欄是訊號值（coverage），不是一條條 read。前一屆用 `countSubjectHits()`
   數「有幾段區間碰到基因」，那其實是在數訊號值變了幾次。我們改成 Σ(訊號值 × 重疊長度) ÷ read 長度（126 bp），
   比較接近真正的 read 數；程式會自動判斷檔案是 coverage 還是 read，兩種都能處理。
2. **GO 的背景基因**：改用「這些細胞裡有表現的基因」當 universe。前一屆用全基因體當背景，
   結果出現 sensory perception of smell、inter-male aggressive behavior 這類細胞株本來就不會表現的功能。
   兩種背景都會輸出（`*_genomeUniverse.csv` 是前一屆的做法），可以直接在簡報比較。
3. **組別依欄名判斷**（Ras3 / CPR6 / CTCF），不靠檔案排列順序；上調、下調基因分開做 GO。
4. **多了品質檢查**：PCA 看重複樣本有沒有聚在一起、火山圖看差異基因分布。
5. **路徑都是相對路徑**，在 repo 根目錄就能跑，不用改 `setwd()`。

## 限制（報告時可以提）

- coverage 換算成 count 只是近似；最準確的做法是從 SRA 下載 FASTQ（RNA-seq 約 26 GB），
  用 STAR/HISAT2 比對後再用 featureCounts 計數，超出本專題的運算資源。
- 兩股相加等於不分股計數；如果確定 str1/str2 對應的股別，可以改成只算 sense 股。

## 參考

- DESeq2：Love, Huber & Anders (2014) *Genome Biology* 15:550
- clusterProfiler：Yu et al. (2012) *OMICS* 16:284；Wu et al. (2021) *The Innovation* 2:100141
- rtracklayer：Lawrence, Gentleman & Carey (2009) *Bioinformatics* 25:1841
- GenomicRanges：Lawrence et al. (2013) *PLoS Comput Biol* 9:e1003118
