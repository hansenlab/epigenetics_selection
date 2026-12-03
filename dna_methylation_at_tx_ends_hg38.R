source("epigenetics_selection_updated/setup.R")

###
### 1. Query Roadmap Epigenomics WGBS DNA methylation datasets
###
meth_files <- query(epiFiles, "methylation")

# restrict to WGBS samples only
wgbs_idx <- grep("WGBS", meth_files$title)
meth_files <- meth_files[wgbs_idx]

cat("Number of Roadmap WGBS methylation BigWig datasets:", length(meth_files), "\n")
cat("Dataset titles:\n")
print(meth_files$title)
###

###
### 2. Define transcriptional end regions (1kb downstream of TES, strand-aware)
###    Exclude regions overlapping any promoter +/- 3kb (strand-agnostic)
###

# Get all MANE Select transcripts on autosomes
tx_all <- transcripts(edb, columns = c("tx_id", "gene_id"))
genome(seqinfo(tx_all)) <- "hg38"
seqlevelsStyle(tx_all) <- "ucsc"
tx_all <- tx_all[which(seqnames(tx_all) %in% paste0("chr", 1:22))]
seqlevels(tx_all) <- paste0("chr", 1:22)

# Keep only MANE Select transcripts with lof.exp >= 10
tx_ends <- tx_all[which(tx_all$tx_id %in% names(proms))]
names(tx_ends) <- tx_ends$tx_id

# Build 1kb window immediately downstream of TES (strand-aware):
# first collapse to the TES (1bp at the 3' end), then extend 1000bp downstream
tx_ends <- resize(tx_ends, width = 1, fix = "end")
tx_ends <- resize(tx_ends, width = 1000, fix = "start")

# Attach loeuf and lof_exp
tx_ends$loeuf   <- constraint[tx_ends$tx_id, "lof.oe_ci.upper"]
tx_ends$lof_exp <- constraint[tx_ends$tx_id, "lof.exp"]

# Exclude tx end regions overlapping any promoter +/- 3kb (strand-agnostic)
#proms_3kb <- proms_all + 3000
#proms_overlap_hits <- queryHits(findOverlaps(tx_ends, proms_3kb, ignore.strand = TRUE))
#tx_ends <- tx_ends[-proms_overlap_hits]

cat("Tx end regions (1kb downstream):", length(tx_ends), "\n")
###

###
### 3. Build summary matrix: download each WGBS sample once, compute mean methylation
###    at tx end regions
###    rows = tx_ids, columns = loeuf, lof_exp, mean_meth per sample
###
tx_end_meth_matrix <- data.frame(
  loeuf   = tx_ends$loeuf,
  lof_exp = tx_ends$lof_exp,
  row.names = names(tx_ends),
  stringsAsFactors = FALSE
)

# Compute query regions in hg19 once before the loop
query_regions_hg38 <- reduce(tx_ends)
query_regions_hg19 <- liftOverToHg19(query_regions_hg38, chain_hg38_to_hg19)
# Drop seqinfo so it doesn't conflict with the BigWig's seqinfo on import
seqinfo(query_regions_hg19) <- Seqinfo(seqnames = seqlevels(query_regions_hg19))

for (i in seq_along(names(meth_files))) {
  id <- names(meth_files)[i]
  nm <- meth_files$title[i]
  cat("Downloading and processing:", nm, "\n")

  # meth_files[[id]] caches the file locally and returns the local path.
  # format = "BigWig" is explicit because the cached file lacks an extension.
  local_bw <- meth_files[[id]]
  cpg_gr <- import(local_bw, format = "BigWig", which = query_regions_hg19)
  cpg_gr <- liftOverToHg38(cpg_gr, chain)

  overlaps <- findOverlaps(tx_ends, cpg_gr)
  cpgs_by_region <- split(cpg_gr$score[subjectHits(overlaps)], queryHits(overlaps))
  mean_meth <- rep(NA_real_, length(tx_ends))
  mean_meth[unique(queryHits(overlaps))] <- sapply(cpgs_by_region, mean, na.rm = TRUE)
  tx_end_meth_matrix[[nm]] <- mean_meth

  rm(local_bw, cpg_gr, overlaps, cpgs_by_region, mean_meth)
  gc()
}
###

###
### 3b. Constraint metric
###
###     "shet"  -- log10(s_het), Sunyaev 2026, via shet_vs_loeuf.rda
###     "loeuf" -- gnomAD v4.1.1 lof.oe_ci.upper, the matrix's own column
###
###     THE SIGN FLIPS BETWEEN THEM: constrained genes have HIGH s_het but LOW
###     LOEUF, so the s_het correlations are the mirror image of the LOEUF ones.
###     Output filenames are tagged so the two versions do not overwrite.
###
METRIC <- "shet"
MTAG   <- if (METRIC == "loeuf") "" else paste0("_", METRIC)

if (METRIC == "shet") {
  .e <- new.env(); load("epigenetics_selection_updated/shet_vs_loeuf.rda", envir = .e)
  constraint_by_tx <- setNames(log10(as.numeric(.e$shet_by_tx)), names(.e$shet_by_tx))
  CLAB <- expression("Pearson r with " * log[10] * "(" * s[het] * ")")
} else {
  constraint_by_tx <- setNames(tx_end_meth_matrix$loeuf, rownames(tx_end_meth_matrix))
  CLAB <- "Pearson r (signal vs LOEUF)"
}
cat("metric:", METRIC, "| transcripts with a value:",
    sum(!is.na(constraint_by_tx)), "\n")
###

###
### 4. R^2 analysis: variance in tx end methylation explained by expression vs expression + constraint
###
signal_cols <- setdiff(colnames(tx_end_meth_matrix), c("loeuf", "lof_exp"))

# Extract EID from WGBS titles
sample_eids <- extractEID(signal_cols)

# Keep only samples with matched RNA-seq
matched_idx         <- which(sample_eids %in% rna_eids)
matched_signal_cols <- signal_cols[matched_idx]
matched_eids        <- sample_eids[matched_idx]

cat("WGBS samples with matched RNA-seq:", length(matched_signal_cols), "\n")

# Shared transcripts
shared_tx <- Reduce(intersect, list(rownames(tx_end_meth_matrix), rownames(expr_matrix),
                                    names(constraint_by_tx)[!is.na(constraint_by_tx)]))

r2_results_tx_end_meth <- data.frame(
  sample = matched_signal_cols,
  eid = matched_eids,
  r2_expr = NA,
  r2_expr_loeuf = NA,
  delta_r2 = NA,
  beta_loeuf_alone = NA,
  beta_loeuf_with_expr = NA,
  cor_loeuf = NA,
  stringsAsFactors = FALSE
)

for (i in seq_along(matched_signal_cols)) {
  nm  <- matched_signal_cols[i]
  eid <- matched_eids[i]
  res <- computeR2comparison(
    signal_vec = tx_end_meth_matrix[shared_tx, nm],
    expr_vec   = expr_matrix[shared_tx, eid],
    loeuf_vec  = constraint_by_tx[shared_tx]
  )
  r2_results_tx_end_meth$r2_expr[i]             <- res$r2_expr
  r2_results_tx_end_meth$r2_expr_loeuf[i]       <- res$r2_expr_loeuf
  r2_results_tx_end_meth$delta_r2[i]            <- res$delta_r2
  r2_results_tx_end_meth$beta_loeuf_alone[i]    <- res$beta_loeuf_alone
  r2_results_tx_end_meth$beta_loeuf_with_expr[i] <- res$beta_loeuf_with_expr
  r2_results_tx_end_meth$cor_loeuf[i]           <- res$cor_loeuf
}

# R^2 histograms
pdf("epigenetics_selection_updated/tx_end_meth_r2_comparison_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_tx_end_meth$r2_expr, breaks = 30, col = rgb(0.2, 0.6, 0.4, 0.6), border = "white",
     xlab = expression(R^2 ~ "(expression only)"), ylab = "Number of samples",
     main = "Tx end meth ~ expression", font.main = 1)
hist(r2_results_tx_end_meth$delta_r2, breaks = 30, col = rgb(0.4, 0.4, 0.8, 0.6), border = "white",
     xlab = expression(Delta ~ R^2 ~ "(adding LOEUF)"), ylab = "Number of samples",
     main = "Tx end meth ~ expression + LOEUF", font.main = 1)
dev.off()

# LOEUF coefficient histograms: alone vs controlling for expression
pdf("epigenetics_selection_updated/tx_end_meth_loeuf_beta_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_tx_end_meth$beta_loeuf_alone, breaks = 30, col = rgb(0.8, 0.4, 0.2, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "Tx end meth ~ LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
hist(r2_results_tx_end_meth$beta_loeuf_with_expr, breaks = 30, col = rgb(0.6, 0.2, 0.6, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "Tx end meth ~ LOEUF + expression", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 5. Plot: average tx end methylation vs average LOEUF in 100 bins (3 selected samples)
###
samples_for_plot <- c(ESC = "E003_WGBS_FractionalMethylation.bigwig",
                      Brain = "E071_WGBS_FractionalMethylation.bigwig",
                      Skeletal_Muscle = "E100_WGBS_FractionalMethylation.bigwig")

plot_df_tx_end <- do.call(rbind, lapply(names(samples_for_plot), function(tissue) {
  makeBinnedData(tx_end_meth_matrix$loeuf,
                 tx_end_meth_matrix[[samples_for_plot[tissue]]], tissue)
}))

pdf("epigenetics_selection_updated/tx_end_meth_vs_loeuf_binned.pdf", height = 4, width = 5)
par(mfrow = c(1, 3))
plot(plot_df_tx_end$avg_loeuf[plot_df_tx_end$tissue == "ESC"],
     plot_df_tx_end$avg_signal[plot_df_tx_end$tissue == "ESC"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average tx end methylation",
     bty = 'l', main = "hESC", ylim = c(0.5, 1))
plot(plot_df_tx_end$avg_loeuf[plot_df_tx_end$tissue == "Brain"],
     plot_df_tx_end$avg_signal[plot_df_tx_end$tissue == "Brain"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average tx end methylation",
     bty = 'l', main = "Brain (Hippocampus)", ylim = c(0.5, 1))
plot(plot_df_tx_end$avg_loeuf[plot_df_tx_end$tissue == "Skeletal_Muscle"],
     plot_df_tx_end$avg_signal[plot_df_tx_end$tissue == "Skeletal_Muscle"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average tx end methylation",
     bty = 'l', main = "Skeletal Muscle (Psoas)", ylim = c(0.5, 1))
dev.off()
###

###
### 6. Correlation between tx end methylation and LOEUF across samples
###
pdf(sprintf("epigenetics_selection_updated/tx_end_meth_cor%s_histogram.pdf", MTAG), height = 5, width = 5)
hist(r2_results_tx_end_meth$cor_loeuf, breaks = 30, col = rgb(0.2, 0.6, 0.8, 0.6), border = "white",
     xlab = "Pearson r (tx end methylation vs LOEUF)", ylab = "Number of samples",
     main = "Tx end methylation\nvs LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

quartz(file = sprintf("epigenetics_selection_updated/cor_txend_stripchart%s.pdf", MTAG),
       height = 1.6, width = 2.2, pointsize = 8, type = "pdf")
par(bty = "l")
stripchart(list("Tx end\nmethylation" = r2_results_tx_end_meth$cor_loeuf),
           method = "jitter", jitter = 0.2,
           pch = 16, cex = 0.45, col = rgb(0.2, 0.5, 0.8, 0.7),
           vertical = FALSE,
           xlim = c(-0.3, 0.3),
           xlab = CLAB, 
           ylab = "", main = "",  cex.axis = 0.55)
abline(v = 0, lty = "dashed", col = "grey60")
dev.off()

###
### 7. Save results
###
save(tx_ends, tx_end_meth_matrix,
     file = sprintf("epigenetics_selection_updated/methylation_at_tx_ends_hg38%s.rda", MTAG))
###
