# Fixed-span fastlo from multiHiCcompare, applied independently to each
# chromosome arm and progressive distance pool needed by Figure 6B.
# https://github.com/dozmorovlab/multiHiCcompare/blob/master/R/fastlo.R

folder <- commandArgs(trailingOnly = TRUE)[1]
manifest <- read.csv(file.path(folder, "manifest.csv"))
control <- loess.control(surface = "interpolate", statistics = "approximate",
                         trace.hat = "approximate")

for (i in seq_len(nrow(manifest))) {
  path <- file.path(folder, manifest$prefix[i])
  n <- manifest$rows[i]
  contacts <- matrix(readBin(paste0(path, ".bin"), "double", n * 6, endian = "little"),
                     nrow = n, ncol = 6, byrow = TRUE)
  observed <- contacts != 0
  log_contacts <- log2(contacts + 1)
  for (iteration in seq_len(3)) {
    baseline <- rowMeans(log_contacts)
    for (sample in seq_len(ncol(log_contacts))) {
      deviation <- log_contacts[, sample] - baseline
      fit <- loess(deviation ~ baseline, span = 0.7, degree = 1, control = control)
      log_contacts[, sample] <- log_contacts[, sample] - fit$fitted
    }
  }
  normalized <- (2^log_contacts - 1) * observed
  normalized[!is.finite(normalized) | normalized < 0] <- 0
  difference <- normalized[, 5:6] - normalized[, 1:2]
  writeBin(as.vector(t(difference)), paste0(path, "_difference.bin"), endian = "little")
  if (i %% 10 == 0 || i == nrow(manifest)) {
    message("Normalized ", i, " / ", nrow(manifest), " pools")
  }
}
