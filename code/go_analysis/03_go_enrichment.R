#!/usr/bin/env Rscript
# ==============================================================================
# 03_go_enrichment.R — 對差異表現基因做 GO (Biological Process) 富集分析
#
# 用法（在 repo 根目錄，先跑完 02_deseq2.R）：
#   Rscript code/go_analysis/03_go_enrichment.R --input results/go_analysis --output results/go_analysis
#   （--input 是 02 的輸出資料夾；--output 省略時同 --input）
#
# 跟前一屆做法的差別：
#   背景基因 (universe) 用「這些細胞裡有表現的基因」，不是整個果蠅基因體。
#   細胞株本來就不表現嗅覺受器、光受器等基因；用全基因體當背景，
#   這類 GO term 很容易「看起來」顯著。兩種背景的結果都會輸出，方便在簡報比較。
#
# 輸出（每個 KO 各一組）：
#   GO_<KO>_<all|up|down>.csv        富集結果表（背景 = 有表現的基因）
#   GO_<KO>_all_genomeUniverse.csv   對照：背景 = 全基因體（前一屆的做法）
#   GO_<KO>_dotplot.png              點圖（all，前 20 個 term）
# ==============================================================================
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Dm.eg.db)
  library(ggplot2)
  library(stringr)
})

get_arg <- function(name, default) {   # 讀取 --name value 形式的參數
  a <- commandArgs(trailingOnly = TRUE)
  i <- match(paste0("--", name), a)
  if (!is.na(i) && i < length(a)) a[i + 1] else default
}
res_dir <- get_arg("input", "results/go_analysis")
out_dir <- get_arg("output", res_dir)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
universe <- readLines(file.path(res_dir, "expressed_genes.txt"))

run_go <- function(genes, universe = NULL) {
  if (length(genes) < 5) return(NULL)
  enrichGO(gene = genes, universe = universe, OrgDb = org.Dm.eg.db, keyType = "FLYBASE",
           ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
           readable = TRUE)
}

save_tbl <- function(ego, path) {
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message("  ", basename(path), "：沒有顯著的 GO term")
    return(invisible(FALSE))
  }
  write.csv(as.data.frame(ego), path, row.names = FALSE)
  message("  ", basename(path), "：", nrow(as.data.frame(ego)), " 個顯著 term；前 3 名 = ",
          paste(head(as.data.frame(ego)$Description, 3), collapse = " / "))
  invisible(TRUE)
}

for (ko in c("Cp190_KO", "CTCF_KO")) {
  de_file <- file.path(res_dir, sprintf("DE_%s_vs_Control.csv", ko))
  if (!file.exists(de_file)) { message("略過 ", ko, "（找不到 ", de_file, "）"); next }
  de <- read.csv(de_file)
  sets <- list(all  = de$gene_id[de$direction != "ns"],
               up   = de$gene_id[de$direction == "up"],
               down = de$gene_id[de$direction == "down"])
  message("== ", ko, "：all ", length(sets$all), "、up ", length(sets$up), "、down ", length(sets$down), " 個基因")

  egos <- lapply(sets, run_go, universe = universe)
  for (nm in names(egos)) save_tbl(egos[[nm]], file.path(out_dir, sprintf("GO_%s_%s.csv", ko, nm)))
  save_tbl(run_go(sets$all, universe = NULL),
           file.path(out_dir, sprintf("GO_%s_all_genomeUniverse.csv", ko)))

  ego <- egos$all
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    p <- dotplot(ego, showCategory = 20) +
      ggtitle(sprintf("GO BP enrichment: %s vs Control", sub("_KO", "-KO", ko)),
              subtitle = "background = genes expressed in these cells") +
      scale_y_discrete(labels = function(x) str_wrap(x, width = 45)) +
      theme(axis.text.y = element_text(size = 9))
    ggsave(file.path(out_dir, sprintf("GO_%s_dotplot.png", ko)), p, width = 8, height = 9, dpi = 300)
  }
}
message("完成 → ", out_dir)
