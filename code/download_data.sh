#!/usr/bin/env bash
# ==============================================================================
# download_data.sh — 從 NCBI GEO 下載 Fig 2A 與 GO 分析要用的「處理好的檔案」
# （不下載 FASTQ 原始 reads，不需要重新比對）
#
# 用法（在 repo 根目錄）：
#   bash code/download_data.sh fig2a   # ChIP-seq WIG + Ras3 RNA-seq BED + H3K27me3 + 參考檔
#   bash code/download_data.sh go      # 6 個 RNA-seq 樣本的 BED（GO 分析用）
#   bash code/download_data.sh all
#   可加 --output <資料夾> 改變下載位置（預設 data/raw）
#
# 檔案會放在 data/raw/ 底下、參考檔在 data/ref/（.gitignore 已排除，不會被推上 GitHub）。
# 已經下載過的檔案會自動略過。
# ==============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."

GEO=https://ftp.ncbi.nlm.nih.gov/geo/samples
WHAT=${1:-}; shift || true
RAW=data/raw
[[ ${1:-} == --output ]] && RAW=$2

fetch() {  # fetch <輸出資料夾> <GSM 編號> <檔名>
  local dir=$1 gsm=$2 file=$3
  local url="$GEO/${gsm:0:${#gsm}-3}nnn/$gsm/suppl/$file"   # GSM5956436 → GSM5956nnn
  mkdir -p "$dir"
  if [[ -s "$dir/$file" ]]; then echo "  已存在：$file"; return; fi
  echo "  下載：$file"
  local try
  for try in 1 2 3 4 5 6 7 8 9 10; do   # NCBI 常中途斷線：用 -C - 從斷掉的地方續傳
    curl -fL -C - -o "$dir/$file.part" "$url" && break
    echo "  斷線，5 秒後續傳（第 $try 次）…"; sleep 5
  done
  if ! gzip -t "$dir/$file.part" 2>/dev/null; then
    echo "  !! 下載不完整：$url"
    echo "     再跑一次同一個指令就會從斷掉的地方繼續；若一直失敗，到 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$gsm 確認檔名"
    return 1
  fi
  mv "$dir/$file.part" "$dir/$file"
}

get_fig2a() {
  echo "== ChIP-seq (GSE198762)：對照組 Ras3 的 CTCF 與 Cp190，各 2 重複"
  fetch $RAW/chipseq GSM5956436 GSM5956436_Ras13_CTCF_q30_x180_norm_seq_depth-dm6.wig.gz
  fetch $RAW/chipseq GSM5956442 GSM5956442_Ras14_CTCF_q30_x180_norm_seq_depth-dm6.wig.gz
  fetch $RAW/chipseq GSM5956439 GSM5956439_Ras13_Cp190_q30_x180_norm_seq_depth-dm6.wig.gz
  fetch $RAW/chipseq GSM5956445 GSM5956445_Ras14_Cp190_q30_x180_norm_seq_depth-dm6.wig.gz

  echo "== H3K27me3 ChIP-chip (BG3 細胞, GSE20780, dm3 座標)"
  fetch $RAW/h3k27me3 GSM520863 GSM520863_269.Mvalues.bedgraph.gz
  fetch $RAW/h3k27me3 GSM520865 GSM520865_268.Mvalues.bedgraph.gz

  echo "== RNA-seq 對照組 (Ras3)"
  get_rna Ras3

  echo "== 參考檔：dm3 → dm6 liftOver chain、dm6 染色體長度"
  mkdir -p data/ref
  [[ -s data/ref/dm3ToDm6.over.chain.gz ]] || \
    curl -fL -o data/ref/dm3ToDm6.over.chain.gz \
      https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDm6.over.chain.gz
  [[ -s data/ref/dm6.chrom.sizes ]] || \
    curl -fL -o data/ref/dm6.chrom.sizes \
      https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/dm6.chrom.sizes

  echo "== 參考檔：dm6 基因註解（NCBI RefSeq GTF，畫基因軌用）"
  [[ -s data/ref/dm6.ncbiRefSeq.gtf.gz ]] || \
    curl -fL -o data/ref/dm6.ncbiRefSeq.gtf.gz \
      https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/genes/dm6.ncbiRefSeq.gtf.gz
}

get_rna() {  # get_rna Ras3|CPR6|CTCF|all
  local which=${1:-all}
  # GSM 編號 樣本名（GSE198761）
  local samples=(
    "GSM5956408 Ras3_rep1" "GSM5956409 Ras3_rep2"
    "GSM5956410 CPR6_rep1" "GSM5956411 CPR6_rep2"
    "GSM5956412 CTCF_rep1" "GSM5956413 CTCF_rep2"
  )
  for s in "${samples[@]}"; do
    read -r gsm name <<<"$s"
    [[ $which == all || $name == ${which}_* ]] || continue
    for str in str1 str2; do
      fetch $RAW/rnaseq "$gsm" "${gsm}_${name}_${str}_dm6.bed.gz"
    done
  done
}

case "$WHAT" in
  fig2a) get_fig2a ;;
  go)    get_rna all ;;
  all)   get_fig2a; get_rna all ;;
  *)     echo "用法：bash code/download_data.sh fig2a|go|all"; exit 1 ;;
esac
echo "完成。目前 $RAW 大小："; du -sh "$RAW"/* 2>/dev/null || true
