#!/usr/bin/env Rscript
# ==============================================================================
# 01_count_matrix.R — 把 GEO 上的 RNA-seq BED 檔（GSE198761）轉成「基因 × 樣本」的 count matrix
#
# 用法（在 repo 根目錄）：
#   Rscript code/go_analysis/01_count_matrix.R --input data/raw/rnaseq \
#       --output data/processed/rnaseq_gene_counts.csv --read-length 126
#   （三個參數都有預設值，可省略）
#
# 跟前一屆做法的差別：
#   前一屆用 countSubjectHits() 數「有幾段 BED 區間碰到這個基因」。如果 BED 檔其實是
#   coverage track（第 4 欄是訊號值），區間數只代表「訊號值變了幾次」，不是 read 數。
#   這支程式會先看第 4 欄：
#     - 是數字 → coverage 模式：每個基因 count ≈ Σ(訊號值 × 重疊長度) ÷ read 長度
#     - 不是數字（真的是一條條 read）→ read 模式：數每個基因被幾條 read 碰到
#   兩股（str1 + str2）加總，等於不分股計數。
# ==============================================================================
suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(TxDb.Dmelanogaster.UCSC.dm6.ensGene)
})

get_arg <- function(name, default) {   # 讀取 --name value 形式的參數
  a <- commandArgs(trailingOnly = TRUE)
  i <- match(paste0("--", name), a)
  if (!is.na(i) && i < length(a)) a[i + 1] else default
}

detect_mode <- function(path) {
  con <- gzfile(path, "r"); on.exit(close(con))
  repeat {
    line <- readLines(con, n = 1)
    if (length(line) == 0) stop("空檔案：", path)
    if (!grepl("^(track|browser|#)", line) && nzchar(line)) break
  }
  f <- strsplit(line, "[ \t]+")[[1]]
  if (length(f) >= 4 && !is.na(suppressWarnings(as.numeric(f[4])))) "coverage" else "reads"
}

# genes: GRangesList，每個基因的 exon（已 reduce，不重複計算重疊的 exon）
count_one_file <- function(path, genes, read_len = 126) {
  mode <- detect_mode(path)
  gene_ids <- names(genes)
  out <- setNames(numeric(length(genes)), gene_ids)
  if (mode == "coverage") {
    gr <- import(path, format = "bedGraph")
    flat <- unlist(genes, use.names = TRUE)          # 每個 exon 一列，names = gene id
    hits <- findOverlaps(gr, flat, ignore.strand = TRUE)
    ov_w <- width(pintersect(gr[queryHits(hits)], flat[subjectHits(hits)], ignore.strand = TRUE))
    bases <- score(gr)[queryHits(hits)] * ov_w
    per_gene <- tapply(bases, names(flat)[subjectHits(hits)], sum)
    out[names(per_gene)] <- per_gene / read_len
  } else {
    gr <- import(path, format = "BED")
    out[] <- countOverlaps(genes, gr, ignore.strand = TRUE)
  }
  message(sprintf("  %-45s %-8s %10d 筆區間  基因總計 %.0f", basename(path), mode, length(gr), sum(out)))
  out
}

main <- function() {
  in_dir   <- get_arg("input", "data/raw/rnaseq")
  out_csv  <- get_arg("output", "data/processed/rnaseq_gene_counts.csv")
  read_len <- as.numeric(get_arg("read-length", "126"))

  files <- sort(list.files(in_dir, pattern = "_str[12]_dm6\\.bed(\\.gz)?$", full.names = TRUE))
  if (length(files) == 0) stop("在 ", in_dir, " 找不到 *_str1_dm6.bed.gz，請先跑 bash code/download_data.sh go")

  message("載入 dm6 基因註解 …")
  genes <- reduce(exonsBy(TxDb.Dmelanogaster.UCSC.dm6.ensGene, by = "gene"))

  # GSM5956408_Ras3_rep1_str1_dm6.bed.gz → Ras3_rep1
  sample_of <- sub("^GSM[0-9]+_", "", sub("_str[12]_dm6\\.bed(\\.gz)?$", "", basename(files)))
  samples <- unique(sample_of)
  message("偵測到樣本：", paste(samples, collapse = ", "))

  mat <- matrix(0, nrow = length(genes), ncol = length(samples),
                dimnames = list(names(genes), samples))
  for (i in seq_along(files)) {
    mat[, sample_of[i]] <- mat[, sample_of[i]] + count_one_file(files[i], genes, read_len)
  }
  mat <- round(mat)
  dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
  write.csv(mat, out_csv)
  message("完成 → ", out_csv, "（", nrow(mat), " 個基因 × ", ncol(mat), " 個樣本）")
  print(colSums(mat))
}

if (sys.nframe() == 0L) main()
