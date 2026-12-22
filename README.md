[![Review Assignment Due Date](https://classroom.github.com/assets/deadline-readme-button-22041afd0340ce965d47ae6ef1cefeee28c7c493a6346c4f15d667ab976d596c.svg)](https://classroom.github.com/a/k4IGslji)
[![Open in Visual Studio Code](https://classroom.github.com/assets/open-in-vscode-2e0aaae1b6195c2367325f4f02e2d04e9abb55f0b24a779b69b11b9e10269abc.svg)](https://classroom.github.com/online_ide?assignment_repo_id=21940648&assignment_repo_type=AssignmentRepo)
# Topological screen identifies hundreds of Cp190- and CTCF-dependent *Drosophila* chromatin insulator elements

Kahn TG, Savitsky M, Kuong C, Jacquier C, Cavalli G, Chang JM, Schwartz YB. *Science Advances* 9, eade0090 (2023).
[Paper](https://www.science.org/doi/10.1126/sciadv.ade0090) · GEO SuperSeries [GSE198763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198763)

### Members
* 黃子維 Duncan, 113306033 — Fig. 2B、Fig. 6B（Hi-C 區域分析）
* 艾妮卡 Erica, 115703157 — Fig. 1C（Hi-C 分群）
* 陳心祈 Aaron, 113306025 — Fig. 2A（ChIP-seq + RNA-seq 訊號軌）、GO 富集分析

### Demo
在 repo 根目錄執行。每支程式都用 `--input` / `--output` 指定輸入與輸出（省略時用下面的預設值）。

```bash
# Fig. 2A：bithorax complex 訊號軌
conda env create -f code/env/tracks.yml && conda activate fp-tracks
bash code/download_data.sh fig2a
bash code/fig2a/run_fig2a.sh --input data/raw --output results/fig2a

# GO 富集分析（RNA-seq）
conda env create -f code/env/r-go.yml && conda activate fp-r
bash code/download_data.sh go
Rscript code/go_analysis/01_count_matrix.R --input data/raw/rnaseq --output data/processed/rnaseq_gene_counts.csv
Rscript code/go_analysis/02_deseq2.R --input data/processed/rnaseq_gene_counts.csv --output results/go_analysis
Rscript code/go_analysis/03_go_enrichment.R --input results/go_analysis --output results/go_analysis

# Fig. 1C：Hi-C 階層式分群與穩健性檢查（需先將 6 個 dm6.gcmap.gz 放入 HiC_Data/）
Rscript code/fig1c/figure1C_clustering.R

# Fig. 2B / 6B：見各資料夾的 README
```

## Folder organization and its related information
idea by Noble WS (2009) [A Quick Guide to Organizing Computational Biology Projects.](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000424) PLoS Comput Biol 5(7): e1000424.

```
├── README.md
├── code/
│   ├── env/             conda 環境檔（tracks.yml、r-go.yml）
│   ├── download_data.sh 從 GEO / UCSC 下載資料
│   ├── fig1c/           figure1C_clustering.R、README.md
│   ├── fig2a/           make_track.py、tableS3_to_bed.py、fig2a_tracks.ini、run_fig2a.sh、README.md
│   ├── fig2b/           Duncan
│   ├── fig6b/           Duncan
│   └── go_analysis/     01_count_matrix.R、02_deseq2.R、03_go_enrichment.R、run_go.sh、README.md
├── data/                annotation/、fig6_data/（Table S3）等小型檔案；大型資料不上傳
├── results/             fig1c/、fig2a/、fig2b/、fig6b/、go_analysis/
└── docs/                1151_bioinformatics_FP_group3.pdf
```

### docs
* Presentation：`docs/1151_bioinformatics_FP_group3.pdf`（**01.02 9:20 am** 前上傳）
* Related documents（software user guide）：
  * Fig. 2A 操作說明：[`code/fig2a/README.md`](code/fig2a/README.md)
  * GO 分析操作說明：[`code/go_analysis/README.md`](code/go_analysis/README.md)
    * Fig. 1C 操作說明：[`code/fig1c/README.md`](code/fig1c/README.md)


### data (do not upload fastq file)
本專題從 GEO 上作者處理好的檔案開始，不重新比對 reads；
大型檔案用 `code/download_data.sh` 重新下載，`.gitignore` 已排除。

| 資料 | Source | Format | Size* |
|---|---|---|---|
| ChIP-seq（Ras3：CTCF、Cp190 × 2 重複） | GEO GSE198762 | WIG，dm6 | ___ |
| RNA-seq（6 樣本 × 2 股） | GEO GSE198761 | BED（第 4 欄為訊號值），dm6 | ___ |
| H3K27me3 ChIP-chip（BG3） | GEO GSE20780 | bedGraph（M values），dm3 | ___ |
| Hi-C 接觸矩陣 | GEO GSE198760 | .gcmap（HDF5），5 kb | ___ |
| Insulator 清單 | 論文 Table S3（`data/fig6_data/`） | .xlsx（745 筆） | 84 KB |
| dm6 基因註解、dm3→dm6 chain | UCSC | .gtf.gz、.chain.gz | ___ |

\* 下載後用 `du -sh data/raw/*` 填入。原始 FASTQ 在 SRA：共 56 runs、約 233 GB、約 75 億條 reads（Hi-C 196.5 GB、RNA-seq 25.9 GB、ChIP-seq 10.5 GB），本專題不下載。

### code
* Which packages do you use?
  * original packages in the paper：Hi-C 矩陣以 gcMapExplorer 的 .gcmap 格式提供；RNA-seq / ChIP-seq 前處理見論文 Methods
  * additional packages we use：

| 部分 | 套件 |
|---|---|
| Fig. 2A | Python 3.10、bedtools、UCSC bedGraphToBigWig / liftOver、pyGenomeTracks、openpyxl |
| GO | R 4.3：rtracklayer、GenomicRanges、GenomicFeatures、TxDb.Dmelanogaster.UCSC.dm6.ensGene、DESeq2、clusterProfiler、org.Dm.eg.db、ggplot2、stringr |
| Fig. 1C | R（base R：`cor`、`hclust`、`graphics`）、Bioconductor `rhdf5` |
| Fig. 2B / 6B | TODO（h5py、pandas、numpy、matplotlib） |

* Analysis steps
  * Fig. 2A：下載 → `make_track.py` 裁區域、切開重疊區間、2 重複取平均 → H3K27me3 liftOver dm3→dm6 → bedGraphToBigWig → 基因（dm6 RefSeq）與 insulator（Table S3）註解 → pyGenomeTracks
  * GO：BED → 每個基因的 count（訊號值 × 重疊長度 ÷ read 長度）→ DESeq2（Cp190-KO、CTCF-KO 各對 Control，padj < 0.05、|log2FC| > 1）→ clusterProfiler enrichGO（BP，背景 = 有表現的基因）
   * Fig. 1C：驗證 6 個 `dm6.gcmap.gz` 檔名與重複編號 → `rhdf5` 讀取 5 條主要染色體（`chr2L`、`chr2R`、`chr3L`、`chr3R`、`chrX`）的 40 kb 矩陣與 `bNoData` 標記 → 篩選共同有效 bin（非 no-data 且非零接觸數 ≥ 2）→ 取上三角且距離 1–40 bins（≤ 1.6 Mb）的 bin pairs → 計算成對 Spearman ρ → 以 `1 − |ρ|` 進行 average linkage（UPGMA）階層式分群 → 輸出 `figure1C_clustering.png` 與 `figure1C_spearman_matrix.csv`，並執行 Fig. S4 四種組合（Spearman/Pearson × average/complete）穩健性檢查（`figure1C_robustness.png`）

### results
* Which part of the paper do you reproduce?
  * Fig. 1C、Fig. 2A、Fig. 2B、Fig. 6B，加上延伸的 GO 富集分析（論文沒有）
* Any improvement or change in your package?（與前一屆 1141 group1 做法相比）
  * Fig. 2A：自寫 `make_track.py` 處理重疊區間，保留 ChIP 峰形（`bedtools merge` 會把首尾相接的區間平均成方塊）；基因與 insulator 改用真實 dm6 座標（RefSeq、Table S3）；只處理要畫的區域，筆電可跑
  * GO：count 改用 coverage × 長度換算（原本是數區間個數）；GO 背景改為有表現的基因；上下調分開；增加 PCA、火山圖品質檢查
 * Fig. 1C：以純 R（`rhdf5` + base R）依照論文 Methods 實作；加入檔案數量（6 個）與檔名（`RAS3`、`CPR6`、`CTCF`）驗證、`on.exit()` 自動清除暫存 `.h5` 檔、`as.dendrogram()` + `mtext()` 縮放繪圖修正標籤裁切問題，並加入 Fig. S4 四種組合（Spearman/Pearson × average/complete）的穩健性檢查

## References
* Packages you use
  * Lopez-Delisle L et al. (2021) pyGenomeTracks. *Bioinformatics* 37:422–423
  * Quinlan AR, Hall IM (2010) BEDTools. *Bioinformatics* 26:841–842
  * Kent WJ et al. (2010) BigWig and BigBed. *Bioinformatics* 26:2204–2207
  * Love MI, Huber W, Anders S (2014) DESeq2. *Genome Biol* 15:550
  * Yu G et al. (2012) clusterProfiler. *OMICS* 16:284–287
  * Lawrence M et al. (2013) GenomicRanges. *PLoS Comput Biol* 9:e1003118
  * Fischer B et al. (2025) rhdf5: R Interface to HDF5. Bioconductor package.
  * Kumar R et al. (2017) gcMapExplorer. *Nucleic Acids Res* 45:e152
* Related publications
  * Kahn TG et al. (2023) *Sci Adv* 9:eade0090
  * Noble WS (2009) *PLoS Comput Biol* 5:e1000424
