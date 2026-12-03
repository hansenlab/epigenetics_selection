source("epigenetics_selection_updated/setup.R")

###
### This script combines the promoter and tx-end sliding window analyses so
### that each WGBS BigWig file is downloaded only once.  Results are stored
### in clearly named matrices:
###   sw_prom_cor_matrix  — promoter windows shifted upstream and downstream
###                         of the TSS (-100 kb to +25 kb)
###   sw_txend_cor_matrix — tx-end windows shifted downstream  (0 / TES to +100 kb)
###

###
### 1. Sliding window parameters
###
prom_offsets  <- seq(-25000, 25000, by = 500)
txend_offsets <- seq(0, 50000, by = 500)

###
### Constraint metric correlated against methylation in each window.
###   "shet"  -- log10(s_het), Sunyaev 2026, via shet_vs_loeuf.rda
###   "loeuf" -- gnomAD v4.1.1 lof.oe_ci.upper
###
### THE SIGN FLIPS: constrained genes have HIGH s_het but LOW LOEUF, so the
### s_het profile is the mirror image of the LOEUF one.  Output names are
### tagged so the two do not overwrite, and the y limits are set per metric.
###
### The correlations are computed inside the download loop, so changing METRIC
### requires re-running that loop -- the stored matrices hold correlations, not
### methylation, and cannot be re-scored after the fact.
###
METRIC <- "shet"
MTAG   <- if (METRIC == "loeuf") "" else paste0("_", METRIC)
CLAB   <- if (METRIC == "loeuf") "Pearson r (DNAm vs LOEUF)" else
            expression("Pearson r (DNAm vs " * log[10] * "(" * s[het] * "))")

###
### 2. Reconstruct tx_ends
###    Identical to dna_methylation_at_tx_ends_hg38.R:
###    1 kb window immediately downstream of the TES, strand-aware.
###
tx_all <- transcripts(edb, columns = c("tx_id", "gene_id"))
genome(seqinfo(tx_all)) <- "hg38"
seqlevelsStyle(tx_all) <- "ucsc"
tx_all   <- tx_all[which(seqnames(tx_all) %in% paste0("chr", 1:22))]
seqlevels(tx_all) <- paste0("chr", 1:22)

tx_ends        <- tx_all[which(tx_all$tx_id %in% names(proms))]
names(tx_ends) <- tx_ends$tx_id
tx_ends        <- resize(tx_ends, width =    1, fix = "end")    # collapse to TES (1 bp)
tx_ends        <- resize(tx_ends, width = 1000, fix = "start")  # extend 1 kb downstream
tx_ends$loeuf   <- constraint[tx_ends$tx_id, "lof.oe_ci.upper"]
tx_ends$lof_exp <- constraint[tx_ends$tx_id, "lof.exp"]

cat("Promoter windows:", length(proms), "\n")
cat("Tx end windows:  ", length(tx_ends), "\n")
###

###
### 3. Restrict to Roadmap WGBS samples with matched RNA-seq
###    (same 33 samples used in the main methylation analyses)
###
meth_files <- query(epiFiles, "methylation")
meth_files <- meth_files[grep("WGBS", meth_files$title)]
keep_idx   <- which(extractEID(meth_files$title) %in% rna_eids)
meth_files <- meth_files[keep_idx]

cat("WGBS samples with matched RNA-seq:", length(meth_files), "\n")
print(meth_files$title)
###

###
### 3b. Restrict proms and tx_ends to transcripts present in the expression matrix
###     (same gene set used in computeR2comparison)
###
if (METRIC == "shet") {
  .e <- new.env(); load("epigenetics_selection_updated/shet_vs_loeuf.rda", envir = .e)
  cvec <- setNames(log10(as.numeric(.e$shet_by_tx)), names(.e$shet_by_tx))
  proms$loeuf   <- unname(cvec[names(proms)])      # name kept: constraint vector
  tx_ends$loeuf <- unname(cvec[names(tx_ends)])
  cat("metric: shet | proms with a value:", sum(!is.na(proms$loeuf)), "\n")
}

shared_tx <- intersect(names(proms), rownames(expr_matrix))
proms      <- proms[shared_tx]
tx_ends    <- tx_ends[names(tx_ends) %in% shared_tx]
cat("Transcripts in shared gene set:", length(shared_tx), "\n")
###

###
### 4. Pre-compute broad query regions (hg19) covering all window positions
###    for both analyses in a single import per sample.
###
###    Promoter windows shift up to 100 kb upstream and 25 kb downstream →
###      expand proms by max(abs(prom_offsets)) = 100 kb on both sides
###      (symmetric expansion comfortably covers the smaller +25 kb shift).
###    Tx-end windows shift up to 100 kb in the positive direction →
###      expand tx_ends by 100 kb on both sides.
###    reduce() merges nearby regions to minimise import overhead.
###
query_regions_hg38 <- reduce(c(proms   + max(abs(prom_offsets)),
                               tx_ends + max(txend_offsets)))
query_regions_hg19 <- liftOverToHg19(query_regions_hg38, chain_hg38_to_hg19)
seqinfo(query_regions_hg19) <- Seqinfo(seqnames = seqlevels(query_regions_hg19))

cat("Pre-computed broad query regions:", length(query_regions_hg19), "(hg19)\n")
###

###
### 5. Helper: sliding window correlation for one anchor set and one CpG GRanges
###
###    Offsets are interpreted in the gene's own orientation, so a negative
###    offset is upstream for every gene regardless of strand.
###
###    GenomicRanges::shift() is NOT strand-aware — its method body is just
###    `new_start <- start(x) + shift`, with no reference to strand (unlike
###    flank(), resize() and promoters(), which are strand-aware).  Shifting
###    every anchor in genomic coordinates therefore runs the window upstream
###    for + strand genes and downstream for - strand genes, mixing the two
###    directions at every offset.  Since prom_offsets is asymmetric
###    (-100 kb to +25 kb), that mixing is not harmless: on synthetic data with
###    a methylation-LOEUF correlation planted ONLY upstream, the genomic-shift
###    version reported r = 0.53 upstream and a spurious r = 0.59 downstream,
###    where the strand-aware version gives 0.79 and -0.005.
###
###    shiftByStrand() is defined in setup.R.
###
slidingMethCor <- function(anchor_gr, offsets, cpg_gr) {
  cors <- rep(NA_real_, length(offsets))
  sl   <- seqlengths(anchor_gr)
  for (j in seq_along(offsets)) {
    shifted <- shiftByStrand(anchor_gr, offsets[j])

    # Both bounds matter now: a given offset moves + and - strand anchors in
    # opposite genomic directions, so either end of the chromosome can be hit.
    lim   <- sl[as.character(seqnames(shifted))]
    valid <- start(shifted) >= 1L & (is.na(lim) | end(shifted) <= lim)
    if (sum(valid) < 100L) next

    shifted_valid <- shifted[valid]
    loeuf_valid   <- anchor_gr$loeuf[valid]

    overlaps    <- findOverlaps(shifted_valid, cpg_gr)
    cpgs_by_win <- split(cpg_gr$score[subjectHits(overlaps)], queryHits(overlaps))
    meth_vec    <- rep(NA_real_, sum(valid))
    meth_vec[unique(queryHits(overlaps))] <- sapply(cpgs_by_win, mean, na.rm = TRUE)

    ok <- complete.cases(meth_vec, loeuf_valid)
    if (sum(ok) >= 30L)
      cors[j] <- cor(meth_vec[ok], loeuf_valid[ok])
  }
  cors
}
###

###
### 6. Build correlation matrices — one BigWig download per sample
###
n_samples <- length(meth_files)

sw_prom_cor_matrix <- matrix(
  NA_real_,
  nrow     = length(prom_offsets),
  ncol     = n_samples,
  dimnames = list(as.character(prom_offsets), meth_files$title)
)

sw_txend_cor_matrix <- matrix(
  NA_real_,
  nrow     = length(txend_offsets),
  ncol     = n_samples,
  dimnames = list(as.character(txend_offsets), meth_files$title)
)

for (i in seq_len(n_samples)) {
  id <- names(meth_files)[i]
  nm <- meth_files$title[i]
  cat("Downloading and processing:", nm, "\n")

  local_bw <- meth_files[[id]]
  cpg_gr   <- import(local_bw, format = "BigWig", which = query_regions_hg19)
  cpg_gr   <- liftOverToHg38(cpg_gr, chain)

  sw_prom_cor_matrix[,  i] <- slidingMethCor(proms,   prom_offsets,  cpg_gr)
  sw_txend_cor_matrix[, i] <- slidingMethCor(tx_ends, txend_offsets, cpg_gr)

  rm(local_bw, cpg_gr); gc()
}

cat("Sliding window correlation matrices complete.\n\n")
###

###
### 7. Per-offset summary statistics
###
makeSummary <- function(mat, offsets) {
  data.frame(
    offset   = offsets,
    r_mean   = rowMeans(mat, na.rm = TRUE),
    r_sd     = apply(mat, 1, sd, na.rm = TRUE),
    n_sample = apply(mat, 1, function(x) sum(!is.na(x))),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

prom_summary_df  <- makeSummary(sw_prom_cor_matrix,  prom_offsets)
txend_summary_df <- makeSummary(sw_txend_cor_matrix, txend_offsets)

cat("Promoter sliding window summary:\n");  print(prom_summary_df,  digits = 3)
cat("\nTx-end sliding window summary:\n");  print(txend_summary_df, digits = 3)
cat("\n")
###

###
### 8. Plots
###
## Same upstream/downstream palette as the CTCF and H3K4me3 window figures.
## Assigned per window by the sign of the offset, matching their rule
## (up <- WIN_MID < 0), so offset 0 counts as downstream in both places.
UP_COL   <- "#2166ac"
DOWN_COL <- "#b2182b"
winCols  <- function(offsets, alpha = 1) {
  cols <- ifelse(offsets < 0, UP_COL, DOWN_COL)
  if (alpha < 1) cols <- adjustcolor(cols, alpha.f = alpha)
  cols
}

## The TES panel runs 0 to +100 kb, so every one of its windows is downstream
## and it comes out uniformly red -- that is the same convention, not an
## omission.
prom_cols  <- winCols(prom_offsets)
txend_cols <- winCols(txend_offsets)

prom_whiskers  <- apply(sw_prom_cor_matrix,  1, function(x) boxplot.stats(x[!is.na(x)])$stats[c(1, 5)])
txend_whiskers <- apply(sw_txend_cor_matrix, 1, function(x) boxplot.stats(x[!is.na(x)])$stats[c(1, 5)])

## Data-driven and shared by both panels.  The sign flips with METRIC -- the
## s_het profile is negative where the LOEUF one is positive -- so a hardcoded
## range would clip one metric entirely.
y_range <- range(c(prom_whiskers, txend_whiskers,
                   prom_summary_df$r_mean, txend_summary_df$r_mean), na.rm = TRUE)
y_range <- y_range + c(-0.05, 0.05) * diff(y_range)

quartz(file = sprintf("epigenetics_selection_updated/cor_sliding_window%s.pdf", MTAG),
       height = 2.2, width = 4.4, pointsize = 8, type = "pdf")
par(mfrow = c(1, 2), bty = "l")

plot(prom_offsets, prom_summary_df$r_mean,
     type = "n",
     ylim = y_range,
     ylab = CLAB,
     xlab = "Distance from TSS (kb)",
     main = "", xaxt = "n", yaxt = 'n')
segments(prom_offsets, prom_whiskers[1, ],
         prom_offsets, prom_whiskers[2, ],
         col = winCols(prom_offsets, 0.5), lwd = 0.8)
points(prom_offsets, prom_summary_df$r_mean,
       pch = 16, cex = 0.35, col = prom_cols)
axis(1, at = c(-25000, -20000, -15000, -10000, -5000, 0, 5000, 10000, 15000, 20000, 25000),
     labels = c("-25", "-20", "-15", "-10", "-5", "0", "5", "10", "15", "20", "25"), cex.axis = 0.5)
axis(2, at = c(-0.5, -0.25, 0), labels = c("-0.5", "-0.25", "0"))

plot(txend_offsets, txend_summary_df$r_mean,
     type = "n",
     ylim = y_range,
     ylab = "",
     xlab = "Distance from TES (kb)",
     main = "", xaxt = "n", yaxt = 'n')
segments(txend_offsets, txend_whiskers[1, ],
         txend_offsets, txend_whiskers[2, ],
         col = winCols(txend_offsets, 0.5), lwd = 0.8)
points(txend_offsets, txend_summary_df$r_mean,
       pch = 16, cex = 0.35, col = txend_cols)
axis(1, at = c(0, 10000, 20000, 30000, 40000, 50000),
     labels = c("0", "10", "20", "30", "40", "50"), cex.axis = 0.5)
axis(2, at = c(-0.5, -0.25, 0), labels = c("-0.5", "-0.25", "0"))

dev.off()

###
### 9. Save
###
save(prom_offsets,  sw_prom_cor_matrix,  prom_summary_df,
     txend_offsets, sw_txend_cor_matrix, txend_summary_df,
     file = sprintf("epigenetics_selection_updated/sliding_window_meth_vs_constraint%s.rda", MTAG))

cat("Saved: sliding_window_meth_vs_constraint", MTAG, ".rda\n", sep = "")
###
