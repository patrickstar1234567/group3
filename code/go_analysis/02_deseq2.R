#!/usr/bin/env Rscript
# ==============================================================================
# 02_deseq2.R — 差異表現分析：Cp190-KO vs Control、CTCF-KO vs Control
#
# 用法（在 repo 根目錄）：
#   Rscript code/go_analysis/02_deseq2.R --input data/processed/rnaseq_gene_counts.csv \
#       --output results/go_analysis
#
# 輸出：
#   PCA_samples.png               6 個樣本的 PCA（品質檢查：重複樣本有沒有聚在一起）
#   DE_<KO>_vs_Control.csv        每個基因的 log2FC、padj（依 padj 排序）
#   Volcano_<KO>_vs_Control.png   火山圖
#   DE_summary.txt                顯著上調 / 下調基因數
#   expressed_genes.txt           有表現的基因（下一步 GO 分析的背景基因 universe）
# ==============================================================================
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

get_arg <- function(name, default) {   # 讀取 --name value 形式的參數
  a <- commandArgs(trailingOnly = TRUE)
  i <- match(paste0("--", name), a)
  if (!is.na(i) && i < length(a)) a[i + 1] else default
}
in_csv  <- get_arg("input", "data/processed/rnaseq_gene_counts.csv")
out_dir <- get_arg("output", "results/go_analysis")
PADJ <- 0.05
LFC  <- 1
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

counts <- as.matrix(read.csv(in_csv, row.names = 1, check.names = FALSE))

# 依欄名判斷組別（不依賴欄位順序）
condition <- ifelse(grepl("^Ras3", colnames(counts)), "Control",
             ifelse(grepl("^CPR6", colnames(counts)), "Cp190_KO",
             ifelse(grepl("^CTCF", colnames(counts)), "CTCF_KO", NA)))
if (anyNA(condition)) stop("無法判斷組別的欄位：", paste(colnames(counts)[is.na(condition)], collapse = ", "))
col_data <- data.frame(row.names = colnames(counts),
                       condition = factor(condition, levels = c("Control", "Cp190_KO", "CTCF_KO")))
print(col_data)

dds <- DESeqDataSetFromMatrix(countData = round(counts), colData = col_data, design = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= 2           # 至少 2 個樣本 count >= 10 才算有表現
dds <- dds[keep, ]
message("有表現的基因：", sum(keep), " / ", length(keep))
writeLines(rownames(dds), file.path(out_dir, "expressed_genes.txt"))

dds <- DESeq(dds)

# --- 品質檢查：PCA ---
vsd <- vst(dds, blind = TRUE, nsub = min(1000, nrow(dds)))
pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 4) + geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       title = "RNA-seq samples (VST, PCA)") +
  theme_bw()
ggsave(file.path(out_dir, "PCA_samples.png"), p, width = 6, height = 5, dpi = 300)

# --- 兩組比較 ---
summary_lines <- c(sprintf("門檻：padj < %.2f 且 |log2FC| > %g", PADJ, LFC),
                   sprintf("有表現的基因數：%d", nrow(dds)))
for (ko in c("Cp190_KO", "CTCF_KO")) {
  res <- results(dds, contrast = c("condition", ko, "Control"), alpha = PADJ)
  df <- as.data.frame(res)
  df$gene_id <- rownames(df)
  df$direction <- ifelse(!is.na(df$padj) & df$padj < PADJ & df$log2FoldChange >  LFC, "up",
                  ifelse(!is.na(df$padj) & df$padj < PADJ & df$log2FoldChange < -LFC, "down", "ns"))
  df <- df[order(df$padj), c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "direction")]
  write.csv(df, file.path(out_dir, sprintf("DE_%s_vs_Control.csv", ko)), row.names = FALSE)

  n_up <- sum(df$direction == "up"); n_dn <- sum(df$direction == "down")
  summary_lines <- c(summary_lines, sprintf("%s vs Control：上調 %d、下調 %d", ko, n_up, n_dn))
  message(tail(summary_lines, 1))

  v <- ggplot(df[!is.na(df$padj), ], aes(log2FoldChange, -log10(padj), color = direction)) +
    geom_point(size = 0.8, alpha = 0.7) +
    scale_color_manual(values = c(up = "#c0392b", down = "#2e6fb5", ns = "grey70")) +
    geom_vline(xintercept = c(-LFC, LFC), linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = -log10(PADJ), linetype = "dashed", linewidth = 0.3) +
    labs(title = sprintf("%s vs Control  (up %d, down %d)", sub("_KO", "-KO", ko), n_up, n_dn),
         x = "log2 fold change", y = "-log10 adjusted p") +
    theme_bw()
  ggsave(file.path(out_dir, sprintf("Volcano_%s_vs_Control.png", ko)), v, width = 6, height = 5, dpi = 300)
}
writeLines(summary_lines, file.path(out_dir, "DE_summary.txt"))
message("完成 → ", out_dir)
