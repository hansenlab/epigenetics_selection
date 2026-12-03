source("epigenetics_selection_updated/setup.R")

###
### 1. Load pre-computed methylation matrices from the promoters script
###    (dna_methylation_at_promoters_hg38.R must be run first)
###
load("epigenetics_selection_updated/methylation_at_promoters_hg38.rda")
# Objects loaded: proms, meth_matrix,
#                 proms_no_bidir, proms_boundary, boundary_meth_matrix, cpg_count_matrix
###

###
### 2. Identify promoters hypomethylated in the proximal promoter
###    Criterion: mean methylation across all WGBS samples < 0.2
###
signal_cols_prox <- setdiff(colnames(meth_matrix), c("loeuf", "lof_exp"))
row_means_prox <- rowMeans(meth_matrix[, signal_cols_prox, drop = FALSE], na.rm = TRUE)
hypometh_tx <- names(row_means_prox)[row_means_prox < 0.2]

cat("Promoters with mean proximal methylation < 0.2:", length(hypometh_tx),
    "out of", length(row_means_prox), "\n")

# Subset boundary matrix to hypomethylated promoters only
# (proms_no_bidir is a subset of proms; intersect to be safe)
hypometh_tx_boundary <- intersect(hypometh_tx, rownames(boundary_meth_matrix))
boundary_meth_hypo <- boundary_meth_matrix[hypometh_tx_boundary, ]

cat("Hypomethylated promoters with boundary data:", nrow(boundary_meth_hypo), "\n")
###

###
### 3. R^2 analysis: boundary methylation ~ expression vs expression + LOEUF
###    (restricted to hypomethylated proximal promoters)
###
signal_cols <- setdiff(colnames(boundary_meth_hypo), c("loeuf", "lof_exp"))

# Extract EID from WGBS titles
sample_eids <- extractEID(signal_cols)

# Keep only samples with matched RNA-seq
matched_idx <- which(sample_eids %in% rna_eids)
matched_signal_cols <- signal_cols[matched_idx]
matched_eids <- sample_eids[matched_idx]

cat("Boundary WGBS samples with matched RNA-seq:", length(matched_signal_cols), "\n")

# Shared transcripts
shared_tx <- intersect(rownames(boundary_meth_hypo), rownames(expr_matrix))

r2_results_boundary <- data.frame(
  sample = matched_signal_cols,
  eid = matched_eids,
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

for (i in seq_along(matched_signal_cols)) {
  nm <- matched_signal_cols[i]
  eid <- matched_eids[i]
  res <- computeR2comparison(
    signal_vec = boundary_meth_hypo[shared_tx, nm],
    expr_vec   = expr_matrix[shared_tx, eid],
    loeuf_vec  = boundary_meth_hypo[shared_tx, "loeuf"]
  )
  r2_results_boundary$r2_expr[i]             <- res$r2_expr
  r2_results_boundary$r2_expr_loeuf[i]       <- res$r2_expr_loeuf
  r2_results_boundary$delta_r2[i]            <- res$delta_r2
  r2_results_boundary$beta_loeuf_alone[i]    <- res$beta_loeuf_alone
  r2_results_boundary$beta_loeuf_with_expr[i] <- res$beta_loeuf_with_expr
  r2_results_boundary$cor_loeuf[i]           <- res$cor_loeuf
  r2_results_boundary$p_loeuf_alone[i]       <- res$p_loeuf_alone
  r2_results_boundary$p_loeuf_with_expr[i]   <- res$p_loeuf_with_expr
}

# R^2 histograms
pdf("epigenetics_selection_updated/boundary_meth_r2_comparison_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_boundary$r2_expr, breaks = 30, col = rgb(0.2, 0.6, 0.4, 0.6), border = "white",
     xlab = expression(R^2 ~ "(expression only)"), ylab = "Number of samples",
     main = "Boundary meth ~ expression", font.main = 1)
hist(r2_results_boundary$delta_r2, breaks = 30, col = rgb(0.4, 0.4, 0.8, 0.6), border = "white",
     xlab = expression(Delta ~ R^2 ~ "(adding LOEUF)"), ylab = "Number of samples",
     main = "Boundary meth ~ expression + LOEUF", font.main = 1)
dev.off()

# LOEUF coefficient histograms: alone vs controlling for expression
pdf("epigenetics_selection_updated/boundary_meth_loeuf_beta_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_boundary$beta_loeuf_alone, breaks = 30, col = rgb(0.8, 0.4, 0.2, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "Boundary meth ~ LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
hist(r2_results_boundary$beta_loeuf_with_expr, breaks = 30, col = rgb(0.6, 0.2, 0.6, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "Boundary meth ~ LOEUF + expression", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 4. Plot: average boundary methylation vs average LOEUF in 100 bins (3 selected samples)
###
samples_for_plot <- c(ESC = "E003_WGBS_FractionalMethylation.bigwig",
                      Brain = "E071_WGBS_FractionalMethylation.bigwig",
                      Skeletal_Muscle = "E100_WGBS_FractionalMethylation.bigwig")

plot_df_boundary <- do.call(rbind, lapply(names(samples_for_plot), function(tissue) {
  makeBinnedData(boundary_meth_hypo$loeuf,
                 boundary_meth_hypo[[samples_for_plot[tissue]]], tissue)
}))

pdf("epigenetics_selection_updated/boundary_meth_vs_loeuf_binned.pdf", height = 4, width = 5)
par(mfrow = c(1, 3))
plot(plot_df_boundary$avg_loeuf[plot_df_boundary$tissue == "ESC"],
     plot_df_boundary$avg_signal[plot_df_boundary$tissue == "ESC"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average boundary methylation",
     bty = 'l', main = "hESC", ylim = c(0.3, 0.7))
plot(plot_df_boundary$avg_loeuf[plot_df_boundary$tissue == "Brain"],
     plot_df_boundary$avg_signal[plot_df_boundary$tissue == "Brain"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average boundary methylation",
     bty = 'l', main = "Brain (Hippocampus)", ylim = c(0.3, 0.7))
plot(plot_df_boundary$avg_loeuf[plot_df_boundary$tissue == "Skeletal_Muscle"],
     plot_df_boundary$avg_signal[plot_df_boundary$tissue == "Skeletal_Muscle"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average boundary methylation",
     bty = 'l', main = "Skeletal Muscle (Psoas)", ylim = c(0.3, 0.7))
dev.off()
###

###
### 5. Correlation between boundary methylation and LOEUF across samples
###
pdf("epigenetics_selection_updated/boundary_meth_cor_loeuf_histogram.pdf", height = 5, width = 5)
hist(r2_results_boundary$cor_loeuf, breaks = 30, col = rgb(0.2, 0.6, 0.8, 0.6), border = "white",
     xlab = "Pearson r (methylation vs LOEUF)", ylab = "Number of samples",
     main = "Boundary methylation\nvs LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 6. Save results
###
save(hypometh_tx_boundary, boundary_meth_hypo,
     file = "epigenetics_selection_updated/boundary_meth_at_promoters_hg38.rda")
###
