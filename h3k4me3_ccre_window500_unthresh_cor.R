#!/usr/bin/env Rscript
###
### H3K4me3 cCRE z-score vs a constraint metric, per biosample, in 500 bp
### windows across TSS +/- 10 kb -- WITHOUT thresholding the z-scores.
###
### Direct port of CTCF/other/ctcf_ccre_window500_unthresh_cor_loeuf.R onto the
### ENCODE4 H3K4me3 core collection.  The two z-score releases share a layout
### (same GRCh38-cCREs.Rows.bed, same 170-biosample 10-column metadata, same
### -10 sentinel), so only the file paths and the output stem differ.
###
###   score(gene, window, biosample)
###     = mean z over the cCREs in that window whose z is not the -10 sentinel
###     = 0 if the gene has no cCRE in the window, or every one of them is
###       sentinel in that biosample
###
### So the only cells excluded are the "assay not available" sentinels, and a
### gene scores 0 only when nothing is measurable.  Scores can be negative.
###
### Correlations are computed across all genes, zeros included, and reported as
### r_pearson / r_spearman.  r_*_nz restricts to genes with >=1 MEASURED element
### in the window; the FIGURE is drawn from r_pearson_nz.
###
### Output, in H3K4me3:
###   data/h3k4me3_ccre_window500_unthresh_cor_<metric>.rda
###   plot/h3k4me3_ccre_window500_unthresh_cor_<metric>.pdf
###

source("epigenetics_selection_updated/setup.R")
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(data.table)
})

###
### 0. Parameters
###
BASE     <- "epigenetics_selection_updated/H3K4me3"
DATA_DIR <- file.path(BASE, "data")
PLOT_DIR <- file.path(BASE, "plot")
ZDIR     <- file.path(DATA_DIR, "human_h3k4me3_core_collection_zscores")
NPY      <- file.path(ZDIR, "human_cCRE_H3K4me3_core_collection_zscore.npy")
BED      <- file.path(ZDIR, "GRCh38-cCREs.Rows.bed")
META     <- file.path(ZDIR, "h3k4me3-biosamples-metadata-core-collection-columns.txt")
WORK     <- file.path(DATA_DIR, "h3k4me3_unthresh_work")

### The submatrix helper is generic (it only takes --npy and --work), so the
### CTCF copy is reused rather than duplicated.
HELPER <- "epigenetics_selection_updated/CTCF/other/ctcf_ccre_submatrix_helper.py"

### Which constraint metric the z-scores are correlated against.
### "shet"  -- log10(s_het), Sunyaev 2026, via shet_vs_loeuf.rda
### "loeuf" -- gnomAD v4.1.1 lof.oe_ci.upper
###
### THE SIGN FLIPS BETWEEN THEM.  Constrained genes have HIGH s_het but LOW
### LOEUF, so the s_het figure is the mirror image of the LOEUF one.
###
### s_het is missing for 340 of the 15,716 transcripts, so the gene set is
### subset to those with the metric BEFORE anything else -- that keeps n_genes,
### the coverage denominator and the correlations on one consistent set.
METRIC <- "shet"

STEM    <- sprintf("h3k4me3_ccre_window500_unthresh_cor_%s", METRIC)
OUT_RDA <- file.path(DATA_DIR, paste0(STEM, ".rda"))
OUT_PDF <- file.path(PLOT_DIR, paste0(STEM, ".pdf"))

SHET_RDA <- "epigenetics_selection_updated/shet_vs_loeuf.rda"
MLAB <- switch(METRIC,
  loeuf = "Pearson r with LOEUF",
  shet  = expression("Pearson r with " * log[10] * "(" * s[het] * ")"),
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

## The cache is keyed on the ROW SET, not on mere file existence: changing the
## gene set (e.g. switching METRIC) changes which cCREs are in range, and a
## stale submatrix would be read back truncated and misaligned with no error.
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
lz  <- rank(loeuf)
res <- vector("list", length(WIN_LABELS) * n_bio); k <- 0L

for (w in seq_along(WIN_LABELS)) {
  sel <- which(wi == w)
  M   <- Zsub[row_of_pair[sel], , drop = FALSE]
  val <- M != SENTINEL
  # rowsum() omits genes with no rows in this window, so scatter its output back
  # into a full matrix rather than assuming alignment.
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
## begins at BREAKS[i], so BREAKS[i] lives at i-0.5.
tick_at  <- seq(0.5, nw + 0.5, by = 4)
tick_lab <- BREAKS[seq(1, nw + 1, by = 4)] / 1000        # bp -> kb
stopifnot(length(tick_at) == length(tick_lab),
          max(tick_lab) == 10, min(tick_lab) == -10)

axWin <- function() {
  axis(1, at = tick_at, labels = tick_lab, las = 1, cex.axis = 0.7)
  mtext("Distance from TSS (kb)", side = 1, line = 2.2, cex = 0.75)
}

## Data-driven y range: the H3K4me3 correlations are not on the same scale as
## CTCF's, so a hardcoded limit would clip.  Taken from the drawn whiskers
## (outliers are suppressed by outline = FALSE) with a small pad.
wstats <- boxplot(results_df$r_pearson_nz ~ results_df$window, plot = FALSE)$stats
ylim_cor <- range(wstats, na.rm = TRUE)
ylim_cor <- ylim_cor + c(-0.04, 0.04) * diff(ylim_cor)

openDev(OUT_PDF, width = 6.6, height = 3.0)
par(mfrow = c(1, 2), bty = "l", mar = c(3.8, 4.0, 2.2, 0.8), mgp = c(2.4, 0.7, 0))

## (a) correlation with the constraint metric, by window
boxplot(results_df$r_pearson_nz ~ results_df$window, outline = FALSE,
        xaxt = "n", ylim = ylim_cor,
        col = adjustcolor(cols, 0.35), border = cols, xlab = "",
        ylab = MLAB, main = "", cex.axis = 0.7, las = 1)
axWin()
abline(h = 0, lty = 2, col = "grey60")
abline(v = sum(up) + 0.5, lty = 3, col = "grey40")

## (b) coverage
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
save(results_df, WIN_LABELS, WIN_MID, BREAKS, bios_names, SENTINEL, METRIC,
     file = OUT_RDA)
cat("Saved:", OUT_RDA, "\n")
###
