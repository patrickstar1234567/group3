# Fig. 2A — bithorax complex 訊號軌（負責：Aaron）

重現 Kahn et al. 2023 *Sci. Adv.* Fig. 2A：在 bithorax complex（chr3R:16,649,278–17,024,278，dm6）上同時畫出
H3K27me3、CTCF ChIP、Cp190 ChIP、RNA-seq（正負股）、基因位置與 insulator 位置。

## 一次跑完

```bash
conda activate fp-tracks              # 第一次要先建環境：conda env create -f code/env/tracks.yml
bash code/download_data.sh fig2a      # 下載資料到 data/raw/（約幾 GB，只要一次）
bash code/fig2a/run_fig2a.sh --input data/raw --output results/fig2a   # 處理 + 畫圖，約 1–3 分鐘
```

輸出：`results/fig2a/Fig2A_reproduced.png`（`--input`、`--output` 省略時就用上面的預設值）

## 流程

```
ChIP-seq WIG (GSE198762) ─┐
RNA-seq BED  (GSE198761) ─┼─ make_track.py：裁區域 → 切開重疊 → 2 重複取平均 → bedGraph ─ bedGraphToBigWig ─┐
H3K27me3     (GSE20780)  ─┘    （H3K27me3 先清理格式 + liftOver dm3→dm6）                                   ├─ pyGenomeTracks → PNG
dm6 RefSeq GTF（只取這個區域）+ 論文 Table S3 insulator 座標 ───────────────────────────────────────────────┘
```

| 檔案 | 作用 |
|---|---|
| `make_track.py` | 自己寫的轉檔工具：讀 WIG/bedGraph/BED（可 .gz），只留要畫的區域，處理重疊區間，重複樣本取平均 |
| `tableS3_to_bed.py` | 把論文 Table S3 的 745 個 insulator 轉成 dm6 BED（repo 已附結果 `data/annotation/insulators_tableS3.dm6.bed`） |
| `fig2a_tracks.ini` | pyGenomeTracks 設定（每一軌的顏色、高度、標題） |
| `run_fig2a.sh` | 把上面串起來的主程式 |

## 跟前一屆（1141 group1）做法的差別

1. **峰的形狀**：前一屆用 `bedtools merge -c 4 -o mean` 處理重疊，但 bedtools merge 預設會把首尾相接的區間也合併，
   一整段連續訊號被平均成一個方塊（例：`100-120=1, 120-140=50, 140-160=2` → `100-160=17.7`），所以他們的 ChIP 峰是平頂的。
   `make_track.py` 只在真正重疊處切開，峰的形狀保留下來。
2. **基因與 insulator 位置是真的座標**：前一屆的基因、調控區、insulator 是手動輸入的估計值（例如 Fub 放在 16,680,000）。
   我們改用 dm6 RefSeq 基因註解與論文 Table S3（Fub 實際在 chr3R:16,798,553）。
3. **只處理要畫的區域**：全基因體檔案很大，先裁到 chr3R:16.4–17.3 Mb，筆電也跑得動、跑得快。
4. **重複樣本取平均**而不是相加（`bigWigMerge` 預設是相加），數值比較好解讀。

## 要自己確認的地方

- **str1 / str2 哪一個是正股**：程式假設 str1 = +、str2 = −。畫完後對照基因軌的箭頭方向：基因在負股（箭頭朝左）的話，它的 RNA 訊號應該出現在「− strand」那一軌，也可以直接跟論文原圖比；如果相反，把 `run_fig2a.sh` 第 2 步的 str1/str2 對調。
- **下載失敗**：GEO 檔名如果跟 script 裡不同，到錯誤訊息給的 GEO 網址看正確檔名，改 `code/download_data.sh`。
- **Mac M 系列晶片**建環境失敗：改用 `CONDA_SUBDIR=osx-64 conda env create -f code/env/tracks.yml`。
- **Windows**：請在 WSL（Ubuntu）裡跑，bioconda 不支援原生 Windows。

## 參考

- pyGenomeTracks：Lopez-Delisle et al. (2021) *Bioinformatics* 37:422
- BEDTools：Quinlan & Hall (2010) *Bioinformatics* 26:841
- bigWig / UCSC tools：Kent et al. (2010) *Bioinformatics* 26:2204
- H3K27me3（BG3）：GEO GSE20780
