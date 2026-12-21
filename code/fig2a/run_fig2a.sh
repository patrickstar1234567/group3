#!/usr/bin/env bash
# ==============================================================================
# run_fig2a.sh — 重現 Kahn et al. 2023 Fig. 2A（bithorax complex 的訊號軌）
#
# 前置：
#   conda activate fp-tracks          # 見 code/env/tracks.yml
#   bash code/download_data.sh fig2a  # 先下載資料
#
# 執行（在 repo 根目錄）：
#   bash code/fig2a/run_fig2a.sh --input data/raw --output results/fig2a
#   （兩個參數都有預設值，可省略）
#
# 輸出：
#   data/processed/fig2a/*.bw          中間檔（bigWig，不推上 GitHub）
#   <output>/Fig2A_reproduced.png      最終圖
# ==============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."

PLOT_REGION=${PLOT_REGION:-chr3R:16649278-17024278}   # 論文圖的範圍
WORK_REGION=${WORK_REGION:-chr3R:16400000-17300000}   # 處理時多抓一點，左右留邊
RAW=data/raw
RES=results/fig2a
while [[ $# -gt 0 ]]; do
  case $1 in
    --input)  RAW=$2; shift 2 ;;
    --output) RES=$2; shift 2 ;;
    *) echo "不認得的參數：$1（可用 --input、--output）"; exit 1 ;;
  esac
done
OUT=data/processed/fig2a
ANN=data/annotation
SIZES=data/ref/dm6.chrom.sizes
mkdir -p "$OUT" "$RES"

for tool in python bedGraphToBigWig liftOver pyGenomeTracks; do
  command -v $tool >/dev/null || { echo "找不到 ${tool}，請先 conda activate fp-tracks（環境檔：code/env/tracks.yml）"; exit 1; }
done

to_bw() {  # to_bw <bedGraph> → 同名 .bw
  sort -k1,1 -k2,2n "$1" -o "$1"
  bedGraphToBigWig "$1" "$SIZES" "${1%.bedGraph}.bw"
}

echo "== 1. ChIP-seq：CTCF、Cp190（2 重複取平均）"
python code/fig2a/make_track.py --region "$WORK_REGION" --out "$OUT/CTCF_ctrl.bedGraph" \
  $RAW/chipseq/GSM5956436_*CTCF*.wig.gz $RAW/chipseq/GSM5956442_*CTCF*.wig.gz
python code/fig2a/make_track.py --region "$WORK_REGION" --out "$OUT/Cp190_ctrl.bedGraph" \
  $RAW/chipseq/GSM5956439_*Cp190*.wig.gz $RAW/chipseq/GSM5956445_*Cp190*.wig.gz
to_bw "$OUT/CTCF_ctrl.bedGraph"
to_bw "$OUT/Cp190_ctrl.bedGraph"

echo "== 2. RNA-seq：對照組 Ras3，正負股分開（2 重複取平均）"
# 注意：這裡假設 str1 = 正股(+)、str2 = 負股(-)。畫完請對照論文圖確認，
# 若相反（例如 Ubx 的訊號出現在錯的那一軌），把下面兩行的 str1/str2 對調即可。
python code/fig2a/make_track.py --region "$WORK_REGION" --out "$OUT/RNA_ctrl_plus.bedGraph" \
  $RAW/rnaseq/GSM5956408_Ras3_rep1_str1_dm6.bed.gz $RAW/rnaseq/GSM5956409_Ras3_rep2_str1_dm6.bed.gz
python code/fig2a/make_track.py --region "$WORK_REGION" --out "$OUT/RNA_ctrl_minus.bedGraph" \
  $RAW/rnaseq/GSM5956408_Ras3_rep1_str2_dm6.bed.gz $RAW/rnaseq/GSM5956409_Ras3_rep2_str2_dm6.bed.gz
to_bw "$OUT/RNA_ctrl_plus.bedGraph"
to_bw "$OUT/RNA_ctrl_minus.bedGraph"

echo "== 3. H3K27me3（BG3）：清理 → dm3 轉 dm6 → 2 重複取平均"
for f in $RAW/h3k27me3/GSM520863_269.Mvalues.bedgraph.gz $RAW/h3k27me3/GSM520865_268.Mvalues.bedgraph.gz; do
  id=$(basename "$f" | cut -d_ -f1)
  # 第一行是欄名、分隔是空白、有些區間 start>end → 一次清掉
  gzip -dc "$f" | tail -n +2 | awk 'BEGIN{OFS="\t"} NF>=4 && $2<$3 {print $1,$2,$3,$4}' > "$OUT/$id.dm3.bed"
  liftOver "$OUT/$id.dm3.bed" data/ref/dm3ToDm6.over.chain.gz "$OUT/$id.dm6.bed" "$OUT/$id.unmapped"
  echo "  ${id}：$(wc -l < "$OUT/$id.dm6.bed") 筆轉成功，$(grep -vc '^#' "$OUT/$id.unmapped" || true) 筆無法轉換"
done
python code/fig2a/make_track.py --region "$WORK_REGION" --out "$OUT/H3K27me3_BG3.bedGraph" \
  "$OUT/GSM520863.dm6.bed" "$OUT/GSM520865.dm6.bed"
to_bw "$OUT/H3K27me3_BG3.bedGraph"

echo "== 4. 註解軌：基因（dm6 RefSeq GTF，只留這個區域）與 insulator（論文 Table S3）"
# 只留畫圖範圍內的基因，並去掉 lncRNA / miRNA / asRNA 等小基因，避免標籤擠在一起
read -r WCHR WSTART WEND < <(echo "$PLOT_REGION" | tr ':-' '  ')
gzip -dc data/ref/dm6.ncbiRefSeq.gtf.gz | \
  awk -v c="$WCHR" -v s="$WSTART" -v e="$WEND" -F'\t' '$1==c && $5>s && $4<e' | \
  grep -v -E 'gene_name "(lncRNA:|asRNA:|mir-|snoRNA:|CR[0-9])' > "$OUT/genes_region.gtf"
echo "  基因軌：$(cut -f9 "$OUT/genes_region.gtf" | grep -o 'gene_name "[^"]*"' | sort -u | wc -l) 個基因"
[[ -s "$ANN/insulators_tableS3.dm6.bed" ]] || \
  python code/fig2a/tableS3_to_bed.py data/fig6_data/ade0090_Table_S3.xlsx "$ANN/insulators_tableS3.dm6.bed"

echo "== 5. 畫圖"
pyGenomeTracks --tracks code/fig2a/fig2a_tracks.ini --region "$PLOT_REGION" \
  --width 30 --dpi 300 --out "$RES/Fig2A_reproduced.png"
echo "完成 → $RES/Fig2A_reproduced.png"
