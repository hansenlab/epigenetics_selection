source("epigenetics_selection_updated/setup.R")

###
### 1. Query Roadmap Epigenomics H3K36me3 ChIP-seq datasets
###
qhs <- query(epiFiles, "H3K36me3")

# keep only narrowPeak GRanges entries
narrowpeak_idx <- grep("narrowPeak", qhs$title)
qhs_narrow <- qhs[narrowpeak_idx]

# Derive EIDs with WGBS data
wgbs_files <- query(epiFiles, "methylation")
wgbs_files <- wgbs_files[grep("WGBS", wgbs_files$title)]
wgbs_eids <- extractEID(wgbs_files$title)

# Restrict to samples that have both RNA-seq and WGBS data
keep_idx <- which(extractEID(qhs_narrow$title) %in% rna_eids &
                  extractEID(qhs_narrow$title) %in% wgbs_eids)
qhs_narrow <- qhs_narrow[keep_idx]

cat("H3K36me3 samples with matched RNA-seq and WGBS:", length(qhs_narrow), "\n")
###

###
### 2. Helper: compute per-transcript mean signal from exon-level overlaps
###
getTranscriptSignal <- function(exons_grange, signal_grange) {
  exons_with_signal <- addSignalToGrange(exons_grange, signal_grange)
  signal_by_tx <- split(exons_with_signal$signal_strength, names(exons_with_signal))
  sapply(signal_by_tx, mean)
}
###

###
### 3. Build summary matrix: download matched samples, compute signal per transcript
###    rows = tx_ids, columns = loeuf, lof_exp, signal per sample
###
tx_ids <- unique(names(exons))
h3k36me3_matrix <- data.frame(
  loeuf = constraint[tx_ids, "lof.oe_ci.upper"],
  lof_exp = constraint[tx_ids, "lof.exp"],
  row.names = tx_ids,
  stringsAsFactors = FALSE
)

for (i in seq_along(names(qhs_narrow))) {
  id <- names(qhs_narrow)[i]
  nm <- qhs_narrow$title[i]
  cat("Downloading and processing:", nm, "\n")
  gr <- liftOverToHg38(qhs_narrow[[id]], chain)
  tx_signal <- getTranscriptSignal(exons, gr)
  h3k36me3_matrix[[nm]] <- tx_signal[tx_ids]
}
###

###
### 4. R^2 analysis: variance in H3K36me3 explained by expression vs expression + LOEUF
###
signal_cols <- setdiff(colnames(h3k36me3_matrix), c("loeuf", "lof_exp"))
sample_eids <- extractEID(signal_cols)

cat("H3K36me3 samples in matrix:", length(signal_cols), "\n")

# Shared transcripts between H3K36me3 matrix and expression matrix
shared_tx <- intersect(rownames(h3k36me3_matrix), rownames(expr_matrix))

r2_results_h3k36me3 <- data.frame(
  sample = signal_cols,
  eid = sample_eids,
  r2_expr = NA,
  r2_expr_loeuf = NA,
  delta_r2 = NA,
  beta_loeuf_alone = NA,
  beta_loeuf_with_expr = NA,
  cor_loeuf = NA,
  p_loeuf_alone = NA,
  p_loeuf_with_expr = NA,
  stringsAsFactors = FALSE
)

for (i in seq_along(signal_cols)) {
  nm  <- signal_cols[i]
  eid <- sample_eids[i]
  res <- computeR2comparison(
    signal_vec = h3k36me3_matrix[shared_tx, nm],
    expr_vec   = expr_matrix[shared_tx, eid],
    loeuf_vec  = h3k36me3_matrix[shared_tx, "loeuf"]
  )
  r2_results_h3k36me3$r2_expr[i]             <- res$r2_expr
  r2_results_h3k36me3$r2_expr_loeuf[i]       <- res$r2_expr_loeuf
  r2_results_h3k36me3$delta_r2[i]            <- res$delta_r2
  r2_results_h3k36me3$beta_loeuf_alone[i]    <- res$beta_loeuf_alone
  r2_results_h3k36me3$beta_loeuf_with_expr[i] <- res$beta_loeuf_with_expr
  r2_results_h3k36me3$cor_loeuf[i]           <- res$cor_loeuf
  r2_results_h3k36me3$p_loeuf_alone[i]       <- res$p_loeuf_alone
  r2_results_h3k36me3$p_loeuf_with_expr[i]   <- res$p_loeuf_with_expr
}

# R^2 histograms
pdf("epigenetics_selection_updated/h3k36me3_r2_comparison_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_h3k36me3$r2_expr, breaks = 30, col = rgb(0.2, 0.6, 0.4, 0.6), border = "white",
     xlab = expression(R^2 ~ "(expression only)"), ylab = "Number of samples",
     main = "H3K36me3 ~ expression", font.main = 1)
hist(r2_results_h3k36me3$delta_r2, breaks = 30, col = rgb(0.4, 0.4, 0.8, 0.6), border = "white",
     xlab = expression(Delta ~ R^2 ~ "(adding LOEUF)"), ylab = "Number of samples",
     main = "H3K36me3 ~ expression + LOEUF", font.main = 1)
dev.off()

# LOEUF coefficient histograms: alone vs controlling for expression
pdf("epigenetics_selection_updated/h3k36me3_loeuf_beta_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_h3k36me3$beta_loeuf_alone, breaks = 30, col = rgb(0.8, 0.4, 0.2, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "H3K36me3 ~ LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
hist(r2_results_h3k36me3$beta_loeuf_with_expr, breaks = 30, col = rgb(0.6, 0.2, 0.6, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "H3K36me3 ~ LOEUF + expression", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 5. Plot: average H3K36me3 signal vs average LOEUF in 100 bins (3 selected samples)
###
samples_for_plot <- c(ESC = "E003-H3K36me3.narrowPeak.gz",
                      Brain = "E071-H3K36me3.narrowPeak.gz",
                      Skeletal_Muscle = "E100-H3K36me3.narrowPeak.gz")

plot_df <- do.call(rbind, lapply(names(samples_for_plot), function(tissue) {
  makeBinnedData(h3k36me3_matrix$loeuf,
                 h3k36me3_matrix[[samples_for_plot[tissue]]], tissue)
}))

pdf("epigenetics_selection_updated/h3k36me3_vs_loeuf_binned.pdf", height = 4, width = 5)
par(mfrow = c(1, 3))
plot(plot_df$avg_loeuf[plot_df$tissue == "ESC"],
     plot_df$avg_signal[plot_df$tissue == "ESC"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average H3K36me3 signal",
     bty = 'l', main = "hESC")
plot(plot_df$avg_loeuf[plot_df$tissue == "Brain"],
     plot_df$avg_signal[plot_df$tissue == "Brain"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average H3K36me3 signal",
     bty = 'l', main = "Brain (Hippocampus)")
plot(plot_df$avg_loeuf[plot_df$tissue == "Skeletal_Muscle"],
     plot_df$avg_signal[plot_df$tissue == "Skeletal_Muscle"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average H3K36me3 signal",
     bty = 'l', main = "Skeletal Muscle (Psoas)")
dev.off()
###

###
### 6. Correlation between H3K36me3 signal and LOEUF across samples
###
pdf("epigenetics_selection_updated/h3k36me3_cor_loeuf_histogram.pdf", height = 5, width = 5)
hist(r2_results_h3k36me3$cor_loeuf, breaks = 30, col = rgb(0.2, 0.6, 0.8, 0.6), border = "white",
     xlab = "Pearson r (H3K36me3 vs LOEUF)", ylab = "Number of samples",
     main = "H3K36me3\nvs LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 7. Save results
###
save(exons, h3k36me3_matrix, 
     file = "epigenetics_selection_updated/h3k36me3_signal_at_coding_exons_hg38.rda")
###
