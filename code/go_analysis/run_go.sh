#!/usr/bin/env bash
# 依序跑 GO 分析的三個步驟（在 repo 根目錄執行：bash code/go_analysis/run_go.sh）
set -euo pipefail
cd "$(dirname "$0")/../.."
Rscript code/go_analysis/01_count_matrix.R --input data/raw/rnaseq --output data/processed/rnaseq_gene_counts.csv --read-length 126
Rscript code/go_analysis/02_deseq2.R --input data/processed/rnaseq_gene_counts.csv --output results/go_analysis
Rscript code/go_analysis/03_go_enrichment.R --input results/go_analysis --output results/go_analysis
echo "完成 → results/go_analysis/"
