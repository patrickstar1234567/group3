# Figure 6B 的 Hi-C 跨越接觸差異

`reproduce_fig6b.py` 使用六份 5 kb Hi-C 接觸矩陣重現 Figure 6B 的 Cp190-KO 分析。圖中比較 Cp190 絕緣子（5% FDR）與抽樣對照區域，分別畫出兩組重複的 Cp190-KO − Ras3。預設使用 dm3 座標。

## 準備資料與環境

需要 Python 和下列套件，以及可執行的 `Rscript`。`fig6b_fastlo.R` 使用 base R 的 `loess()` 實作校正。

```bash
python -m pip install numpy pandas matplotlib h5py openpyxl
```

從 [GEO GSE198760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198760) 下載下表六份樣本各自的 `*_05k_dm3.gcmap.gz`，保留 `.gz` 與原檔名，放到 `data/fig6_data/`。座標使用 repo 內的 [ade0090_Table_S3.xlsx](../../data/fig6_data/ade0090_Table_S3.xlsx)，讀取 `insulators` 工作表。

| 組別 | Replicate 1 | Replicate 2 |
| --- | --- | --- |
| Ras3 對照組 | [GSM5956402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956402) | [GSM5956403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956403) |
| Cp190-KO（CPR6） | [GSM5956404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956404) | [GSM5956405](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956405) |
| CTCF-KO | [GSM5956406](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956406) | [GSM5956407](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5956407) |

## 執行與輸出

從 repo 根目錄執行。

```bash
python code/fig6b/reproduce_fig6b.py
```

- 使用 `--assembly dm6` 可重跑 dm6 版本，並讀取同一批樣本的 `*_05k_dm6.gcmap.gz` 及 Table S3 的 dm6 座標。
- `Rscript` 若未加入 `PATH`，可用 `--rscript "<Rscript 的完整路徑>"` 指定。
- `--control-sites <CSV>` 可指定對照位點。CSV 須有 `chrom`（例如 `chr3R`）和 `midpoint`（所選組裝的 bp 座標）兩欄。

輸出寫入 `results/fig6b/`。下列是預設 dm3 的檔名，dm6 版本的後綴為 `_dm6`。

| 檔案 | 內容 |
| --- | --- |
| [Fig6B_Cp190_5pct_fastlo_dm3.png](../../results/fig6b/Fig6B_Cp190_5pct_fastlo_dm3.png) | 兩組重複的絕緣子與對照曲線 |
| [Fig6B_Cp190_5pct_fastlo_dm3.csv](../../results/fig6b/Fig6B_Cp190_5pct_fastlo_dm3.csv) | 各距離的平均差值、標準誤與有效位點數 |
| [Fig6B_control_sites_dm3.csv](../../results/fig6b/Fig6B_control_sites_dm3.csv) | 本次使用的對照位點座標 |

## 計算方式

1. 讀取 Table S3 中 Cp190 5% FDR 欄為 `TRUE` 的位點，取區間中點所在的 5 kb bin 為中心 `b0`。原作者的補充 ZIP 缺少 `insulators_all_sorted.tsv`。本流程預設用種子 `2023` 從六個樣本皆有資料、且排除 Table S3 絕緣子區間所涵蓋的 bins 中，不重複抽出 344 個近似對照。這些對照位點的 insulator protein 結合狀態未經驗證。
2. 依染色體臂和接觸距離分組，並按 multiHiCcompare 的方式把相鄰距離逐步合併。對繪圖需要的完整距離組，將六個樣本一起做 fastlo 校正（span 0.7，共 3 輪）。
3. 在距中心左右各 `d` 的 bin 之間取接觸值（`d` 為 5–300 kb，每 5 kb 取一點），以相同重複編號計算 Cp190-KO − Ras3。CTCF-KO 樣本參與前一步的校正。曲線呈現絕緣子或對照位點的平均差值，誤差棒為位點間的標準誤（SEM）。

[論文](https://www.science.org/doi/10.1126/sciadv.ade0090) · [作者補充程式 ZIP](https://www.ebi.ac.uk/biostudies/files/S-EPMC9897668/sciadv.ade0090_supplementary_code.zip)

## 早期縮放版本

`fig6b.py` 使用 `Cp190 15% TRUE.csv` 和四份已解壓的 dm6 接觸矩陣。把解壓後的檔案放在 `code/fig6b/`，檔名須與下列清單一致（含大小寫）。程式讀取 repo 內 CSV 的 `chrom`、`start`、`end` 欄位。

```text
GSM5956402_RAS3_rep1_05k_dm6.gcmap
GSM5956403_RAS3_rep2_05k_dm6.gcmap
GSM5956404_CPR6_rep1_05k_dm6.gcmap
GSM5956405_CPR6_rep2_05k_dm6.gcmap
```

```bash
cd code/fig6b
python fig6b.py
```

程式依隨機對照區域的訊號總量調整 Ras3，再以同一倍數縮放四條曲線，使 Replicate 1 的絕緣子曲線峰值對齊 10。輸出是目前資料夾下的 `Fig6B_15%FDR_PY.png`。
