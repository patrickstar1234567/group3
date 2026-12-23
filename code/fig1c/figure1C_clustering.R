# =====================================================================
# Figure 1C (Kahn et al., 2023)
# Hierarchical clustering of six Hi-C experiments
# Genome assembly: dm6 (note: paper reports dm3 for comparisons, dm6 for display)
# Resolution: 40 kb
# =====================================================================

library(rhdf5)

# ---------------------------------------------------------------------
# 0. SETTINGS
# ---------------------------------------------------------------------
input_dir      <- "HiC_Data"          # folder with the six .gcmap.gz files
output_dir     <- "results/fig1c"     # figures and tables are saved here
chromosomes    <- c("chr2L", "chr2R", "chr3L", "chr3R", "chrX")
resolution     <- "40kb"              # bin size used in the paper's Fig. 1C
max_bins_apart <- 40                  # 40 bins x 40 kb = 1.6 Mb (paper's limit)
min_contacts   <- 2                   # a bin needs at least 2 non-zero contacts

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. IDENTIFY AND ORDER THE SIX FILES
# ---------------------------------------------------------------------
files <- list.files(input_dir, pattern = "dm6\\.gcmap\\.gz$", full.names = TRUE)

if (length(files) != 6) {
  stop("Expected 6 dm6.gcmap.gz files in '", input_dir, "', found ", length(files), ".")
}

# Match each cell line explicitly (avoid silently defaulting unknown names)
cell_line <- ifelse(grepl("RAS3", basename(files)), "Control",
                    ifelse(grepl("CPR6", basename(files)), "Cp190-KO",
                           ifelse(grepl("CTCF", basename(files)), "CTCF-KO", NA_character_)))

if (anyNA(cell_line)) {
  stop(
    "Unrecognized cell line in file(s): ",
    paste(basename(files[is.na(cell_line)]), collapse = ", ")
  )
}

replicate <- as.integer(sub(".*_rep([0-9]+)_.*", "\\1", basename(files)))
if (anyNA(replicate)) {
  stop("Could not parse replicate number from one or more filenames.")
}

# Sort in the paper's order: Control, Cp190-KO, CTCF-KO
order_samples <- order(factor(cell_line, levels = c("Control", "Cp190-KO", "CTCF-KO")), replicate)
files         <- files[order_samples]
labels        <- paste0(cell_line[order_samples], " (rep. ", replicate[order_samples], ")")

print(data.frame(label = labels, file = basename(files)))  # sanity check

# ---------------------------------------------------------------------
# 2. READ THE HI-C MATRICES
# ---------------------------------------------------------------------
read_one_file <- function(gz_file) {
  # Unzip to a temporary file and ensure cleanup even if an error occurs
  tmp <- tempfile(fileext = ".h5")
  on.exit(unlink(tmp), add = TRUE)
  
  zipped   <- gzfile(gz_file, "rb")
  unzipped <- file(tmp, "wb")
  on.exit({
    try(close(zipped), silent = TRUE)
    try(close(unzipped), silent = TRUE)
  }, add = TRUE)
  
  repeat {
    piece <- readBin(zipped, "raw", n = 5e7)
    if (length(piece) == 0) break
    writeBin(piece, unzipped)
  }
  close(zipped)
  close(unzipped)
  
  # Read the contact matrix and the "no data" flags for each chromosome
  matrices <- list()
  no_data  <- list()
  for (chr in chromosomes) {
    matrices[[chr]] <- h5read(tmp, paste0("/", chr, "/", resolution))
    flags           <- h5read(tmp, paste0("/", chr, "/", resolution, "-bNoData"))
    no_data[[chr]]  <- as.character(flags) %in% c("TRUE", "1")
  }
  
  list(matrices = matrices, no_data = no_data)
}

# ---------------------------------------------------------------------
# 3. READ ALL SIX FILES
# ---------------------------------------------------------------------
cat("Reading the six files...\n")
data <- lapply(files, read_one_file)
names(data) <- labels

# ---------------------------------------------------------------------
# 4. IDENTIFY VALID BINS
#
# Keep bins that are not flagged as no-data and have at least
# `min_contacts` non-zero contact entries in all six experiments.
# ---------------------------------------------------------------------
good_bins <- list()
for (chr in chromosomes) {
  keep <- rep(TRUE, length(data[[1]]$no_data[[chr]]))
  for (s in data) {
    has_data <- !s$no_data[[chr]]
    enough   <- rowSums(s$matrices[[chr]] > 0, na.rm = TRUE) >= min_contacts
    keep     <- keep & has_data & enough
  }
  good_bins[[chr]] <- keep
  cat(chr, ":", sum(keep), "good bins out of", length(keep), "\n")
}

# ---------------------------------------------------------------------
# 5. EXTRACT COMPARABLE CONTACT-MAP VALUES
#
# Use the upper triangle, excluding the diagonal.
# Include bin pairs no more than 40 bins apart (<= 1.6 Mb).
# Both bins must be valid in all six experiments.
# ---------------------------------------------------------------------
pieces <- list()
for (chr in chromosomes) {
  first_matrix <- data[[1]]$matrices[[chr]]
  bins_apart   <- col(first_matrix) - row(first_matrix)
  both_good    <- outer(good_bins[[chr]], good_bins[[chr]], "&")
  use          <- bins_apart >= 1 & bins_apart <= max_bins_apart & both_good
  
  pieces[[chr]] <- sapply(data, function(s) as.numeric(s$matrices[[chr]][use]))
}
contacts <- do.call(rbind, pieces)
cat("Bin pairs compared:", nrow(contacts), "\n")

# ---------------------------------------------------------------------
# 6. CALCULATE SPEARMAN CORRELATIONS
#    Spearman correlation (rho): 1 = identical ranking, 0 = unrelated
# ---------------------------------------------------------------------
correlation <- cor(contacts, method = "spearman", use = "pairwise.complete.obs")
print(round(correlation, 4))

# ---------------------------------------------------------------------
# 7. CALCULATE DISTANCE AND PERFORM HIERARCHICAL CLUSTERING
#
# Distance = 1 - |Spearman correlation|
# Linkage method = average (UPGMA)
# ---------------------------------------------------------------------
distance <- 1 - abs(correlation)
tree     <- hclust(as.dist(distance), method = "average")

# ---------------------------------------------------------------------
# 8. DRAW AND SAVE FIGURE 1C
# ---------------------------------------------------------------------
draw_tree <- function(hclust_obj, title_text, ylab_expr, cex_labels = 0.9, mar = c(9, 5.5, 3, 1)) {
  old_par <- par(mar = mar, mgp = c(4, 0.8, 0))
  on.exit(par(old_par), add = TRUE)
  
  dend  <- as.dendrogram(hclust_obj)
  h_min <- min(hclust_obj$height)
  h_max <- max(hclust_obj$height)
  pad   <- (h_max - h_min) * 0.12
  if (pad == 0) pad <- h_max * 0.05
  
  plot(
    dend,
    ylim    = c(max(0, h_min - pad), h_max + pad),
    leaflab = "none",           # hide default labels at y = 0
    las     = 1,
    main    = title_text,
    xlab    = "",
    ylab    = ylab_expr
  )
  
  # Place labels evenly below the zoomed branches (same visual effect as hang = -1)
  mtext(
    text = labels(dend),
    side = 1,
    at   = seq_along(labels(dend)),
    las  = 2,
    line = 0.5,
    cex  = cex_labels
  )
}

# Save high-resolution PNG
png(file.path(output_dir, "figure1C_clustering.png"), width = 1600, height = 1300, res = 200)
draw_tree(tree, "Hi-C experiment clustering", expression("Branch length (1 - " * rho * ")"))
dev.off()

# Save Spearman correlation matrix
write.csv(round(correlation, 5), file.path(output_dir, "figure1C_spearman_matrix.csv"))

# ---------------------------------------------------------------------
# 9. ROBUSTNESS CHECK (four variations, Fig. S4)
# ---------------------------------------------------------------------
variants <- list(
  list(cor = "spearman", link = "average"),
  list(cor = "spearman", link = "complete"),
  list(cor = "pearson",  link = "average"),
  list(cor = "pearson",  link = "complete")
)

draw_variants <- function(verbose = FALSE) {
  old_par <- par(mfrow = c(2, 2), mar = c(8.5, 5, 3, 1), mgp = c(3.5, 0.7, 0))
  on.exit(par(old_par), add = TRUE)
  
  for (v in variants) {
    r    <- cor(contacts, method = v$cor, use = "pairwise.complete.obs")
    t    <- hclust(as.dist(1 - abs(r)), method = v$link)
    dend <- as.dendrogram(t)
    
    h_min <- min(t$height)
    h_max <- max(t$height)
    pad   <- (h_max - h_min) * 0.12
    if (pad == 0) pad <- h_max * 0.05
    
    ylab_expr <- if (v$cor == "spearman") {
      expression("Branch length (1 - " * rho * ")")
    } else {
      "Branch length (1 - r)"
    }
    
    plot(
      dend,
      ylim    = c(max(0, h_min - pad), h_max + pad),
      leaflab = "none",
      las     = 1,
      xlab    = "",
      ylab    = ylab_expr,
      main    = paste(v$cor, "+", v$link)
    )
    
    mtext(
      text = labels(dend),
      side = 1,
      at   = seq_along(labels(dend)),
      las  = 2,
      line = 0.5,
      cex  = 0.75
    )
    
    if (verbose) {
      cat(v$cor, "+", v$link, "-> order:", paste(labels(dend), collapse = " | "), "\n")
    }
  }
}

cat("\nRobustness check (order of samples in each tree):\n")
png(file.path(output_dir, "figure1C_robustness.png"), width = 2000, height = 1800, res = 200)
draw_variants(verbose = TRUE)
dev.off()
