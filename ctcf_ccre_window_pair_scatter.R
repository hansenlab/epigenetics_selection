#!/usr/bin/env Rscript
###
### Upstream vs downstream CTCF-constraint correlation for an ARBITRARY PAIR of
### TSS-relative windows, one point per biosample.
###
### The companion to ctcf_ccre_flank_updown_cor_scatter.R panel (a), which is
### hard-wired to [-500, 0) vs [0, 500).  Here both windows are parameters, so
### the downstream side can be moved away from the TSS -- the motivating case
### being [500, 1000), which asks whether the up/down asymmetry is about the
### immediate downstream window specifically or about downstream in general.
###
### Windows are half-open [lo, hi) in the GENE'S OWN ORIENTATION and elements
### are assigned by cCRE MIDPOINT, matching the flanking builder exactly.
###
### VALIDATION.  Setting DOWN_WIN = c(0, 500) must reproduce panel (a) of
### ctcf_ccre_flank_updown_cor_scatter.R.  That is checked explicitly below
### against the saved .rda when it exists, because this script re-derives the
### element set and the z-submatrix from scratch rather than reusing the
### flanking object, and a silent misalignment there would be invisible.
###
### Per gene, per biosample: mean z over that gene's cCREs in the window, with
### the -10 sentinel masked first.  Correlations are taken ACROSS GENES, over
### the genes that have >=1 cCRE in BOTH windows, so the two axes rest on one
### gene set.
###
### Output, in CTCF/other:
###   data/ctcf_ccre_window_pair_scatter_<tag>.rda
###   plot/ctcf_ccre_window_pair_scatter_<tag>.pdf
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
WORK     <- file.path(DATA_DIR, "ctcf_winpair_work")

UP_WIN   <- c(-500, 0)        # [lo, hi), gene orientation
DOWN_WIN <- c(500, 1000)   # c(0, 500) reproduces the existing panel (a)

METRIC   <- "shet"            # "loeuf" or "shet"; see the flanking scatter
MTAG     <- if (METRIC == "loeuf") "" else paste0("_", METRIC)
SHET_RDA <- "epigenetics_selection_updated/shet_vs_loeuf.rda"

TAG      <- sprintf("up%gto%g_down%gto%g%s",
                    UP_WIN[1], UP_WIN[2], DOWN_WIN[1], DOWN_WIN[2], MTAG)
STEM     <- paste0("ctcf_ccre_window_pair_scatter_", TAG)
OUT_RDA  <- file.path(DATA_DIR, paste0(STEM, ".rda"))
OUT_PDF  <- file.path(PLOT_DIR, paste0(STEM, ".pdf"))
SENTINEL <- -10

stopifnot(file.exists(NPY), file.exists(BED), file.exists(META), file.exists(HELPER),
          UP_WIN[1] < UP_WIN[2], DOWN_WIN[1] < DOWN_WIN[2])
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)
cat(sprintf("windows: up [%g, %g)  down [%g, %g) | metric %s\n",
            UP_WIN[1], UP_WIN[2], DOWN_WIN[1], DOWN_WIN[2], METRIC))
###

###
### 1. Constraint metric, and the gene set that has one
###
if (METRIC == "shet") {
  e <- new.env(); load(SHET_RDA, envir = e)
  stopifnot(identical(names(e$shet_by_tx), names(proms)))
  cvec <- log10(as.numeric(e$shet_by_tx))
} else {
  cvec <- proms$loeuf
}
names(cvec) <- names(proms)
have <- !is.na(cvec)
cat(sprintf("genes with %s: %d of %d\n", METRIC, sum(have), length(proms)))
proms <- proms[have]; cvec <- cvec[have]
###

###
### 2. cCREs falling in either window
###
bed <- fread(BED, header = FALSE, showProgress = FALSE,
             col.names = c("chrom", "start", "end", "rdhs", "ccre", "ccre_class"))
meta <- fread(META, header = FALSE, sep = "\t", showProgress = FALSE)
bios_names <- paste0(meta$V6, " (", meta$V1, ")")   # celltype alone is not unique
stopifnot(!anyDuplicated(bios_names))
n_bio <- length(bios_names)

ccre_gr  <- GRanges(bed$chrom, IRanges(bed$start + 1L, bed$end))
ccre_mid <- (bed$start + 1L + bed$end) / 2

tss_pos  <- ifelse(as.character(strand(proms)) == "+",
                   start(proms) + 500L, end(proms) - 500L)
prom_str <- as.character(strand(proms))
tss_gr   <- GRanges(seqnames(proms), IRanges(tss_pos, width = 1L), strand = strand(proms))

# one overlap query wide enough for both windows, then classify by midpoint
reach  <- max(abs(c(UP_WIN, DOWN_WIN)))
win_gr <- tss_gr + reach
start(win_gr) <- pmax(start(win_gr), 1L)
hits <- findOverlaps(win_gr, ccre_gr, ignore.strand = TRUE)
gi <- queryHits(hits); ci <- subjectHits(hits)

# signed midpoint distance, negative upstream, in the gene's own orientation.
# double, not integer: an even-width cCRE has a half-integer midpoint, and
# truncating would move a -0.5 across the TSS boundary.
d <- ifelse(prom_str[gi] == "+", ccre_mid[ci] - tss_pos[gi],
                                 tss_pos[gi] - ccre_mid[ci])
in_up <- d >= UP_WIN[1]   & d < UP_WIN[2]
in_dn <- d >= DOWN_WIN[1] & d < DOWN_WIN[2]
stopifnot(!any(in_up & in_dn))            # windows must not overlap
keep <- in_up | in_dn
gi <- gi[keep]; ci <- ci[keep]; d <- d[keep]
side <- factor(ifelse(in_up[keep], "up", "down"), levels = c("up", "down"))

cat("(gene, cCRE) pairs:", format(length(gi), big.mark = ","), "\n")
print(table(side))
cat("unique cCREs:", format(length(unique(ci)), big.mark = ","),
    "| genes represented:", format(length(unique(gi)), big.mark = ","), "\n")
###

###
### 3. z-submatrix for exactly those cCREs
###
### The cache is keyed on the ROW SET, not on file existence: changing either
### window changes which cCREs are needed, and a stale submatrix of a different
### length would be read back truncated and misaligned with no error.  That bug
### has already bitten this project once.
###
need      <- sort(unique(ci))
need0     <- as.integer(need - 1L)
need_file <- file.path(WORK, "need_rows.i32")
cach_file <- file.path(WORK, "need_rows_cached.i32")
sub_file  <- file.path(WORK, "submatrix.f64")
writeBin(need0, need_file, size = 4)

cached_rows <- if (file.exists(cach_file))
  readBin(cach_file, "integer", n = length(need0) + 1L, size = 4) else integer(0)
cache_ok <- file.exists(sub_file) && identical(cached_rows, need0) &&
            file.info(sub_file)$size == length(need) * n_bio * 8

if (!cache_ok) {
  cmd <- sprintf("python3 %s --npy %s --work %s",
                 shQuote(HELPER), shQuote(NPY), shQuote(WORK))
  cat("\nCache miss -- running helper:\n  ", cmd, "\n")
  if (system(cmd) != 0) stop("submatrix helper failed")
  stopifnot(file.info(sub_file)$size == length(need) * n_bio * 8)
  file.copy(need_file, cach_file, overwrite = TRUE)
} else cat("\nReusing cached submatrix (row set verified)\n")

Zsub <- matrix(readBin(sub_file, "double", n = length(need) * n_bio, size = 8),
               nrow = length(need), ncol = n_bio, byrow = TRUE)
stopifnot(nrow(Zsub) == length(need),
          file.info(sub_file)$size == length(need) * n_bio * 8)
Zmat <- Zsub[match(ci, need), , drop = FALSE]      # one row per (gene, cCRE) pair
Zmat[Zmat == SENTINEL] <- NA_real_                 # mask before any averaging
cat("z matrix:", nrow(Zmat), "x", ncol(Zmat), "\n")
###

###
### 4. Per-gene mean z in each window
###
gene_ids <- names(proms)
n_gene   <- length(gene_ids)
loeuf    <- cvec

Mup <- matrix(NA_real_, n_gene, n_bio, dimnames = list(gene_ids, bios_names))
Mdn <- Mup
has_up <- has_dn <- logical(n_gene)

for (sd in c("up", "down")) {
  k  <- which(side == sd)
  gk <- gi[k]
  for (g in unique(gk)) {
    rows <- k[gk == g]
    v <- colMeans(Zmat[rows, , drop = FALSE], na.rm = TRUE)
    v[is.nan(v)] <- NA_real_
    if (sd == "up") { Mup[g, ] <- v; has_up[g] <- TRUE }
    else            { Mdn[g, ] <- v; has_dn[g] <- TRUE }
  }
}
both <- has_up & has_dn
cat("\ngenes: up", sum(has_up), "| down", sum(has_dn), "| BOTH (used):", sum(both), "\n")
###

###
### 5. Correlations, one per biosample
###
corSet <- function(mat) vapply(seq_len(n_bio), function(b) {
  v <- mat[both, b]; l <- loeuf[both]; ok <- !is.na(v)
  if (sum(ok) > 2L && sd(v[ok]) > 0) cor(v[ok], l[ok]) else NA_real_
}, numeric(1))

wide <- data.table(biosample = bios_names, organ = meta$V9,
                   up = corSet(Mup), down = corSet(Mdn))

cat(sprintf("\nmedian r: up %+.4f | down %+.4f | down - up %+.4f\n",
            median(wide$up), median(wide$down), median(wide$down - wide$up)))
cat(sprintf("biosamples with down < up: %d/%d | paired Wilcoxon p = %s\n",
            sum(wide$down < wide$up), n_bio,
            format.pval(wilcox.test(wide$down, wide$up, paired = TRUE)$p.value, digits = 3)))

## Validation against the hard-wired flanking scatter, when the windows match it
ref <- file.path(DATA_DIR, sprintf("ctcf_ccre_flank_updown_cor_scatter_p1e-06%s.rda", MTAG))
if (identical(as.numeric(DOWN_WIN), c(0, 500)) && file.exists(ref)) {
  r <- new.env(); load(ref, envir = r)
  w2 <- as.data.table(r$wide)[match(wide$biosample, r$wide$biosample)]
  cat(sprintf("\nVALIDATION vs flanking scatter: max |diff| up %.2e, down %.2e | genes %d vs %d\n",
              max(abs(wide$up - w2$up)), max(abs(wide$down - w2$down)),
              sum(both), sum(r$both_genes)))
}
###

###
### 6. Plot -- house style, matching r2_scatterplots.R
###
openDev <- function(file, width, height, pointsize = 8) {
  if (capabilities("aqua"))
    quartz(file = file, width = width, height = height, pointsize = pointsize, type = "pdf")
  else pdf(file = file, width = width, height = height, pointsize = pointsize)
}
STICKS <- if (METRIC == "loeuf") c(-0.2, -0.1, 0, 0.1) else c(-0.1, 0, 0.1, 0.2)

openDev(OUT_PDF, width = 2.2, height = 2.2, pointsize = 8)
par(bty = "l", mar = c(3.4, 3.4, 1.4, 0.8), mgp = c(2.1, 0.7, 0))
lim <- range(c(wide$up, wide$down), na.rm = TRUE)
plot(wide$up, wide$down, xlim = lim, ylim = lim,
     pch = 19, col = rgb(0.2, 0.4, 0.8, 0.5), cex = 0.8,
     xlab = sprintf("r (%g to %g bp)", UP_WIN[1], UP_WIN[2]),
     ylab = sprintf("r (%g to %g bp)", DOWN_WIN[1], DOWN_WIN[2]),
     main = "", font.main = 1, bty = "l", xaxt = "n", yaxt = "n")
abline(0, 1, lty = "dashed", col = "black")
abline(v = 0, lty = "dashed", col = rgb(0, 0, 0, 0.4))
st <- STICKS[STICKS >= lim[1] & STICKS <= lim[2]]      # drop any that fall outside
if (length(st) < length(STICKS))
  cat("NOTE: ticks outside the data range were dropped:",
      setdiff(STICKS, st), "\n")
axis(1, at = st, labels = st)
axis(2, at = st, labels = st)
dev.off()
cat("Saved:", OUT_PDF, "\n")
###

save(wide, Mup, Mdn, both, gene_ids, loeuf, bios_names, UP_WIN, DOWN_WIN,
     file = OUT_RDA)
cat("Saved:", OUT_RDA, "\n")
