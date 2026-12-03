#!/usr/bin/env Rscript
###
### CTCF cCRE z-score vs LOEUF, per biosample, in 500 bp windows across
### TSS +/- 10 kb -- WITHOUT thresholding the z-scores.
###
### This is the companion to ctcf_ccre_window_cor_loeuf.R (WINDOW_SCHEME
### "fine"), which used only cCREs active at z >= 1.64.  Here every MEASURED
### cCRE contributes its z-score, whatever its value:
###
###   score(gene, window, biosample)
###     = mean z over the cCREs in that window whose z is not the -10 sentinel
###     = 0 if the gene has no cCRE in the window, or every one of them is
###       sentinel in that biosample
###
### So the only cells excluded are the "assay not available" sentinels, and a
### gene scores 0 only when nothing is measurable -- which is far rarer than
### "nothing is active".  Scores can now be negative, since most cCREs sit
### below zero in most biosamples.
###
### Correlations are computed across ALL 15,716 genes, zeros included, as
### requested, and reported as r_pearson / r_spearman.  r_*_nz restricts to the
### genes that have >=1 MEASURED element in the window.  Both are in results_df
### and in the printed table; the FIGURE is drawn from r_pearson_nz.  Coverage
### here runs 45-95%, so the two track each other closely near the TSS and
### separate in the flanks, where roughly half the genes score zero.
###
### WHY NOT REUSE THE GRangesList.  ctcf_ccre_granges_by_gene.rds stores only
### supra-threshold z-scores, and dropped cCREs active in no biosample, so it
### cannot answer this.  Rather than rebuild it unthresholded -- which would
### mean ~17M pairs x ~164 measured biosamples, billions of list entries -- this
### works from the raw matrix.  At +/-10 kb only a few hundred thousand cCREs
### are in range, so their rows extract cheaply and the whole thing stays small.
###
### Output, in CTCF/other:
###   data/ctcf_ccre_window500_unthresh_cor_loeuf.rda
###   plot/ctcf_ccre_window500_unthresh_cor_loeuf.pdf
###

source("epigenetics_selection_updated/setup.R")
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(data.table)
})

###
### 0. Parameters
###
OTHER    <- "epigenetics_selection_updated/CTCF/other"
DATA_DIR <- file.path(OTHER, "data")
PLOT_DIR <- file.path(OTHER, "plot")
ZDIR     <- file.path(DATA_DIR, "human_ctcf_core_collection_zscores")
NPY      <- file.path(ZDIR, "human_cCRE_CTCF_core_collection_zscore.npy")
BED      <- file.path(ZDIR, "GRCh38-cCREs.Rows.bed")
META     <- file.path(ZDIR, "ctcf-biosamples-metadata-core-collection-columns.txt")
HELPER   <- file.path(OTHER, "ctcf_ccre_submatrix_helper.py")
WORK     <- file.path(DATA_DIR, "ctcf_unthresh_work")

### Which constraint metric the z-scores are correlated against.
### "loeuf" -- gnomAD v4.1.1 lof.oe_ci.upper, available for all 15,716 genes.
### "shet"  -- log10(s_het), Sunyaev 2026, via shet_vs_loeuf.rda.
###
### THE SIGN FLIPS BETWEEN THEM.  Constrained genes have LOW LOEUF but HIGH
### s_het (the two correlate -0.83 on the log scale), so every correlation in
### the s_het figure is the mirror image of the LOEUF one.  Axis limits and
### ticks are therefore set per metric, not shared.
###
### s_het is missing for 340 of the 15,716 transcripts, so the gene set is
### subset to those with the metric BEFORE anything else -- that keeps n_genes,
### the coverage denominator and the correlations on one consistent set.  For
### LOEUF the subset is a no-op.
METRIC <- "shet"

STEM    <- sprintf("ctcf_ccre_window500_unthresh_cor_%s", METRIC)
OUT_RDA <- file.path(DATA_DIR, paste0(STEM, ".rda"))
OUT_PDF <- file.path(PLOT_DIR, paste0(STEM, ".pdf"))

SHET_RDA <- "epigenetics_selection_updated/shet_vs_loeuf.rda"
MSPEC <- switch(METRIC,
  loeuf = list(lab = "Pearson r with LOEUF",
               ylim = c(-0.25, 0.14), ticks = c(-0.2, -0.1, 0, 0.1)),
  # whiskers run -0.122 to +0.286, so the top must clear 0.29
  shet  = list(lab = expression("Pearson r with " * log[10] * "(" * s[het] * ")"),
               ylim = c(-0.15, 0.30), ticks = c(-0.1, 0, 0.1, 0.2, 0.3)),
  stop("METRIC must be 'loeuf' or 'shet'"))

BREAKS     <- seq(-10000L, 10000L, by = 500L)
WIN_LABELS <- sprintf("%+.2f", (head(BREAKS, -1) + 250) / 1000)   # midpoint, kb
WIN_MID    <- (head(BREAKS, -1) + tail(BREAKS, -1)) / 2
SENTINEL   <- -10

stopifnot(file.exists(NPY), file.exists(BED), file.exists(META), file.exists(HELPER))
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)
###

###
### 1. cCREs and gene windows
###
bed <- fread(BED, header = FALSE, showProgress = FALSE,
             col.names = c("chrom", "start", "end", "rdhs", "ccre", "ccre_class"))
meta <- fread(META, header = FALSE, sep = "\t", showProgress = FALSE)
bios_names <- paste0(meta$V6, " (", meta$V1, ")")     # celltype alone is not unique
stopifnot(!anyDuplicated(bios_names))
n_bio <- length(bios_names)

ccre_gr  <- GRanges(bed$chrom, IRanges(bed$start + 1L, bed$end))
ccre_mid <- (bed$start + 1L + bed$end) / 2

if (METRIC == "shet") {
  e <- new.env(); load(SHET_RDA, envir = e)
  stopifnot(identical(names(e$shet_by_tx), names(proms)))
  # log10 as in shet_vs_loeuf.R: s_het is severely right-skewed, so Pearson on
  # the raw scale would be driven by a handful of extreme genes.
  cvec <- log10(as.numeric(e$shet_by_tx))
} else {
  cvec <- proms$loeuf
}
have <- !is.na(cvec)
cat(sprintf("metric: %s | genes with a value: %d of %d\n",
            METRIC, sum(have), length(proms)))
proms <- proms[have]
loeuf <- cvec[have]        # name kept: this is the constraint vector throughout

tss_pos  <- ifelse(as.character(strand(proms)) == "+",
                   start(proms) + 500L, end(proms) - 500L)
prom_str <- as.character(strand(proms))
n_genes  <- length(proms)
stopifnot(!anyNA(loeuf), length(loeuf) == n_genes)

tss_gr <- GRanges(seqnames(proms), IRanges(tss_pos, width = 1L), strand = strand(proms))
win_gr <- tss_gr + max(abs(BREAKS))
start(win_gr) <- pmax(start(win_gr), 1L)

hits <- findOverlaps(win_gr, ccre_gr, ignore.strand = TRUE)
gi <- queryHits(hits); ci <- subjectHits(hits)
d  <- ifelse(prom_str[gi] == "+", ccre_mid[ci] - tss_pos[gi],
                                  tss_pos[gi] - ccre_mid[ci])
wi <- cut(d, breaks = BREAKS, labels = FALSE, right = FALSE)
keep <- !is.na(wi)
gi <- gi[keep]; ci <- ci[keep]; wi <- wi[keep]

cat("genes:", n_genes, "| biosamples:", n_bio, "\n")
cat("gene-cCRE pairs in +/-", max(abs(BREAKS)), ":", format(length(gi), big.mark = ","),
    "| unique cCREs:", format(length(unique(ci)), big.mark = ","), "\n")
###

###
### 2. Pull the z-submatrix for just those cCREs
###
need      <- sort(unique(ci))
need0     <- as.integer(need - 1L)                       # 0-based, for the helper
need_file <- file.path(WORK, "need_rows.i32")
cach_file <- file.path(WORK, "need_rows_cached.i32")
sub_file  <- file.path(WORK, "submatrix.f64")
writeBin(need0, need_file, size = 4)

## The cache is keyed on the ROW SET, not on mere file existence.
##
## file.exists() alone is not safe here: changing the gene set (e.g. METRIC =
## "shet", which drops the 340 genes with no s_het) changes which cCREs are in
## range, so `need` shrinks -- but the stale submatrix stays on disk and gets
## reused.  readBin then asks for fewer doubles than the file holds and happily
## returns a TRUNCATED, MISALIGNED block with no error, silently scrambling
## every z-score.  That produced a run whose correlations collapsed to ~0.
## Comparing the stored row set (and the file size) catches it.
cached_rows <- if (file.exists(cach_file))
  readBin(cach_file, "integer", n = length(need0) + 1L, size = 4) else integer(0)
cache_ok <- file.exists(sub_file) && identical(cached_rows, need0) &&
            file.info(sub_file)$size == length(need) * n_bio * 8

if (!cache_ok) {
  cmd <- sprintf("python3 %s --npy %s --work %s",
                 shQuote(HELPER), shQuote(NPY), shQuote(WORK))
  cat("\nCache miss (row set or size differs) -- running helper:\n  ", cmd, "\n")
  if (system(cmd) != 0) stop("submatrix helper failed")
  stopifnot(file.info(sub_file)$size == length(need) * n_bio * 8)
  file.copy(need_file, cach_file, overwrite = TRUE)
} else {
  cat("\nReusing cached submatrix in", WORK, "(row set verified)\n")
}

Zsub <- matrix(readBin(sub_file, "double", n = length(need) * n_bio, size = 8),
               nrow = length(need), ncol = n_bio, byrow = TRUE)
stopifnot(nrow(Zsub) == length(need),
          file.info(sub_file)$size == length(need) * n_bio * 8)
row_of_pair <- match(ci, need)
cat("submatrix:", nrow(Zsub), "x", ncol(Zsub),
    "| sentinel cells:", sprintf("%.2f%%", 100 * mean(Zsub == SENTINEL)), "\n\n")
###

###
### 3. Per window: mean non-sentinel z per (gene, biosample), then correlate
###
###    Done a window at a time: each holds a few thousand pairs, so the masked
###    row-sums stay small even though the full pair set does not.
###
lz  <- rank(loeuf)
res <- vector("list", length(WIN_LABELS) * n_bio); k <- 0L

for (w in seq_along(WIN_LABELS)) {
  sel <- which(wi == w)
  M   <- Zsub[row_of_pair[sel], , drop = FALSE]
  val <- M != SENTINEL
  # rowsum() OMITS genes with no rows in this window, so its output is shorter
  # than n_genes; scatter it back into a full matrix rather than assuming
  # alignment.  Genes absent here keep score 0 and count 0, as intended.
  sums <- rowsum(ifelse(val, M, 0), gi[sel], reorder = FALSE)
  cnts <- rowsum(val * 1,           gi[sel], reorder = FALSE)
  present <- as.integer(rownames(sums))
  stopifnot(!anyNA(present), identical(rownames(sums), rownames(cnts)))

  S  <- matrix(0, n_genes, n_bio)
  Cn <- matrix(0L, n_genes, n_bio)
  S[present, ]  <- ifelse(cnts > 0, sums / cnts, 0)
  Cn[present, ] <- cnts
  cnts <- Cn                                # gene x biosample measured counts

  for (b in seq_len(n_bio)) {
    v  <- S[, b]
    nz <- cnts[, b] > 0
    k <- k + 1L
    res[[k]] <- data.table(
      biosample = bios_names[b], organ = meta$V9[b],
      window = WIN_LABELS[w], win_idx = w,
      n_nonzero = sum(nz),
      r_pearson  = if (sd(v) > 0) cor(v, loeuf) else NA_real_,
      r_spearman = if (sd(v) > 0) cor(rank(v), lz) else NA_real_,
      r_pearson_nz  = if (sum(nz) > 2L && sd(v[nz]) > 0) cor(v[nz], loeuf[nz]) else NA_real_,
      r_spearman_nz = if (sum(nz) > 2L && sd(v[nz]) > 0)
                        cor(rank(v[nz]), rank(loeuf[nz])) else NA_real_)
  }
  if (w %% 10 == 0) cat("  window", w, "/", length(WIN_LABELS), "\n")
}
results_df <- rbindlist(res)
results_df[, window := factor(window, levels = WIN_LABELS)]

cat("\n--- median across", n_bio, "biosamples (unthresholded) ---\n")
print(results_df[, .(all_pearson  = round(median(r_pearson,    na.rm = TRUE), 4),
                     all_spearman = round(median(r_spearman,   na.rm = TRUE), 4),
                     nz_pearson   = round(median(r_pearson_nz, na.rm = TRUE), 4),
                     median_n     = median(n_nonzero),
                     pct_zero     = round(100 * (1 - median(n_nonzero) / n_genes), 1)),
                 by = window], row.names = FALSE)
###

###
### 4. Plot
###



openDev <- function(file, width, height, pointsize = 8) {
  if (capabilities("aqua"))
    quartz(file = file, width = width, height = height, pointsize = pointsize, type = "pdf")
  else pdf(file = file, width = width, height = height, pointsize = pointsize)
}

up <- WIN_MID < 0; cols <- ifelse(up, "#2166ac", "#b2182b")
nw <- length(WIN_LABELS)

## Ticks on window BOUNDARIES, not centres.  Box i spans [i-0.5, i+0.5] and
## begins at BREAKS[i], so BREAKS[i] lives at i-0.5; labelling the centre put
## every label half a window (250 bp) off.  Going to 40.5 also recovers the
## +10 kb tick, which seq(1, 40, by = 4) could never reach -- it stopped at box
## 37, i.e. +8 kb.  11 ticks now, symmetric about the TSS.
tick_at  <- seq(0.5, nw + 0.5, by = 4)
tick_lab <- BREAKS[seq(1, nw + 1, by = 4)] / 1000        # bp -> kb
stopifnot(length(tick_at) == length(tick_lab),
          max(tick_lab) == 10, min(tick_lab) == -10)

axWin <- function() {
  axis(1, at = tick_at, labels = tick_lab, las = 1, cex.axis = 0.7)
  mtext("Distance from TSS (kb)", side = 1, line = 2.2, cex = 0.75)
}

openDev(OUT_PDF, width = 6.6, height = 3.0)
par(mfrow = c(1, 2), bty = "l", mar = c(3.8, 4.0, 2.2, 0.8), mgp = c(2.4, 0.7, 0))

## (a) correlation with the constraint metric, by window.  Limits and ticks
## come from MSPEC because the sign flips between LOEUF and s_het.
boxplot(results_df$r_pearson_nz ~ results_df$window, outline = FALSE,
        xaxt = "n", yaxt = "n", ylim = MSPEC$ylim,
        col = adjustcolor(cols, 0.35), border = cols, xlab = "",
        ylab = MSPEC$lab, main = "", cex.axis = 0.7)
axis(2, at = MSPEC$ticks, las = 1, cex.axis = 0.7)
axWin()
abline(h = 0, lty = 2, col = "grey60")
abline(v = sum(up) + 0.5, lty = 3, col = "grey40")

## (c) coverage
boxplot(results_df$n_nonzero / n_genes * 100 ~ results_df$window, outline = FALSE,
        xaxt = "n", col = adjustcolor(cols, 0.35), border = cols, xlab = "",
        ylab = "% of genes with a measured cCRE", main = "", cex.axis = 0.7, las = 1)
axWin()
abline(v = sum(up) + 0.5, lty = 3, col = "grey40")

dev.off()
cat("Saved:", OUT_PDF, "\n")
###

###
### 5. Save
###
save(results_df, WIN_LABELS, WIN_MID, BREAKS, bios_names, SENTINEL, file = OUT_RDA)
cat("Saved:", OUT_RDA, "\n")
###
