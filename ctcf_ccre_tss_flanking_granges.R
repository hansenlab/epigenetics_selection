#!/usr/bin/env Rscript
###
### A GRanges of the cCREs immediately flanking each TSS -- one row per
### (gene, cCRE) pair, restricted to the two 500 bp windows:
###
###   upstream    cCRE midpoint in [-500, 0)   in the gene's own orientation
###   downstream  cCRE midpoint in [   0, 500)
###
### A cCRE near two TSSs appears once per gene, since the object is per gene.
###
### Metadata columns:
###   tx_id, gene_name, loeuf     the gene this row belongs to
###   ccre, ccre_class            the element
###   distance                    SIGNED midpoint distance from the TSS,
###                               negative upstream, on both strands.  Kept as a
###                               double: an even-width cCRE has a half-integer
###                               midpoint, so truncating to integer would move
###                               a -0.5 to 0 and contradict `side`.
###   side                        "upstream" / "downstream"
###   n_measured                  biosamples with a real z for this cCRE
###   z                           a MATRIX column, nrow(gr) x 170, unthresholded
###   has_motif, motif_strand, motif_score, orientation
###
### THE z MATRIX IS UNTHRESHOLDED and keeps the -10 sentinel, matching
### ctcf_ccre_granges_by_gene.rds.  -10 means "assay not available for this
### (cCRE, biosample)", NOT a very low signal: 2.27M such cells sit at exactly
### -10 against 466 anywhere in (-10, -9).  Averaging it in silently drags means
### down by a per-biosample amount, which is a mistake already made once in this
### project.  Mask before any arithmetic:
###
###   z <- gr$z; z[z == -10] <- NA; rowMeans(z, na.rm = TRUE)
###
### n_measured is provided so the masking can be checked: it is the per-row
### count of non-sentinel biosamples.
###
### Output, in CTCF/other/data:
###   ctcf_ccre_tss_flanking_granges_p<MOTIF_PVALUE>.rds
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
ZDIR     <- file.path(DATA_DIR, "human_ctcf_core_collection_zscores")
NPY      <- file.path(ZDIR, "human_cCRE_CTCF_core_collection_zscore.npy")
BED      <- file.path(ZDIR, "GRCh38-cCREs.Rows.bed")
META     <- file.path(ZDIR, "ctcf-biosamples-metadata-core-collection-columns.txt")
HELPER   <- file.path(OTHER, "ctcf_ccre_submatrix_helper.py")
WORK     <- file.path(DATA_DIR, "ctcf_flank_work")


FLANK        <- 500L        # window half-width each side of the TSS
SENTINEL     <- -10
MOTIF_AH_ID  <- "AH104729"  # hg38.MA0139.1, Bioconductor CTCF package
MOTIF_PVALUE <- 1e-6

# Outputs are tagged with the motif threshold so runs at different cutoffs
# coexist rather than overwriting each other.
PTAG    <- sprintf("%.0e", MOTIF_PVALUE)   # "1e-04", never "0.0001"
OUT_RDS <- file.path(DATA_DIR, sprintf("ctcf_ccre_tss_flanking_granges_p%s.rds", PTAG))

stopifnot(file.exists(NPY), file.exists(BED), file.exists(META), file.exists(HELPER))
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
###

###
### 1. cCREs, biosamples, genes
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
tss_gr   <- GRanges(seqnames(proms), IRanges(tss_pos, width = 1L),
                    strand = strand(proms))
cat("genes:", length(proms), "| biosamples:", n_bio, "| cCREs:", nrow(bed), "\n")
###

###
### 2. Pairs whose cCRE midpoint falls in either flanking window
###
win_gr <- tss_gr + FLANK
start(win_gr) <- pmax(start(win_gr), 1L)
hits <- findOverlaps(win_gr, ccre_gr, ignore.strand = TRUE)
gi <- queryHits(hits); ci <- subjectHits(hits)

d <- ifelse(prom_str[gi] == "+", ccre_mid[ci] - tss_pos[gi],
                                 tss_pos[gi] - ccre_mid[ci])
keep <- d >= -FLANK & d < FLANK          # assignment is by MIDPOINT, not overlap
gi <- gi[keep]; ci <- ci[keep]; d <- d[keep]
side <- factor(ifelse(d < 0, "upstream", "downstream"),
               levels = c("upstream", "downstream"))

cat("(gene, cCRE) pairs in +/-", FLANK, ":", format(length(gi), big.mark = ","), "\n")
print(table(side))
cat("genes represented:", format(length(unique(gi)), big.mark = ","),
    "of", length(proms), "| unique cCREs:", format(length(unique(ci)), big.mark = ","), "\n")
###

###
### 3. Unthresholded z for exactly those cCREs
###
need <- sort(unique(ci))
writeBin(as.integer(need - 1L), file.path(WORK, "need_rows.i32"), size = 4)  # 0-based
if (!file.exists(file.path(WORK, "submatrix.f64"))) {
  cmd <- sprintf("python3 %s --npy %s --work %s",
                 shQuote(HELPER), shQuote(NPY), shQuote(WORK))
  cat("\nRunning helper:\n  ", cmd, "\n")
  if (system(cmd) != 0) stop("submatrix helper failed")
} else cat("\nReusing cached submatrix in", WORK, "\n")

Zsub <- matrix(readBin(file.path(WORK, "submatrix.f64"), "double",
                       n = length(need) * n_bio, size = 8),
               nrow = length(need), ncol = n_bio, byrow = TRUE)
stopifnot(nrow(Zsub) == length(need))
Zmat <- Zsub[match(ci, need), , drop = FALSE]      # one row per PAIR
colnames(Zmat) <- bios_names
n_measured <- rowSums(Zmat != SENTINEL)
cat("z matrix:", nrow(Zmat), "x", ncol(Zmat),
    "| sentinel cells:", sprintf("%.2f%%", 100 * mean(Zmat == SENTINEL)),
    "| rows fully unmeasured:", sum(n_measured == 0L), "\n")
###

###
### 4. CTCF motif, best-scoring per cCRE, and its orientation to this TSS
###
mo <- ah[[MOTIF_AH_ID]]
mo <- mo[mo$pvalue < MOTIF_PVALUE]
seqlevels(mo, pruning.mode = "coarse") <- intersect(seqlevels(mo), seqlevels(ccre_gr))

n_ccre <- nrow(bed)
m_strand <- rep("*", n_ccre); m_score <- rep(NA_real_, n_ccre); m_mid <- rep(NA_real_, n_ccre)
h <- findOverlaps(ccre_gr, mo, ignore.strand = TRUE)
ord  <- order(queryHits(h), -mo$score[subjectHits(h)])
qh <- queryHits(h)[ord]; sh <- subjectHits(h)[ord]; best <- !duplicated(qh)
m_strand[qh[best]] <- as.character(strand(mo))[sh[best]]
m_score[qh[best]]  <- mo$score[sh[best]]
m_mid[qh[best]]    <- (start(mo)[sh[best]] + end(mo)[sh[best]]) / 2

ms <- m_strand[ci]; mm <- m_mid[ci]
# Purely geometric: does the motif point at this TSS?  Independent of gene strand.
toward <- (ms == "+" & mm < tss_pos[gi]) | (ms == "-" & mm > tss_pos[gi])
orientation <- factor(ifelse(ms == "*", NA_character_,
                             ifelse(toward, "convergent", "divergent")),
                      levels = c("convergent", "divergent"))
cat("\npairs with a CTCF motif:", format(sum(ms != "*"), big.mark = ","),
    sprintf("(%.1f%%)\n", 100 * mean(ms != "*")))
print(table(orientation, useNA = "no"))
###

###
### 5. Assemble and save
###
gr <- ccre_gr[ci]
mcols(gr) <- DataFrame(
  tx_id       = names(proms)[gi],
  gene_name   = proms$gene_name[gi],
  loeuf       = proms$loeuf[gi],
  ccre        = bed$ccre[ci],
  ccre_class  = bed$ccre_class[ci],
  distance    = d,
  side        = side,
  n_measured  = as.integer(n_measured),
  z           = I(Zmat),
  has_motif   = ms != "*",
  motif_strand= ms,
  motif_score = m_score[ci],
  orientation = orientation)

# side and distance must not disagree, including at the half-integer midpoints
stopifnot(identical(gr$distance < 0, gr$side == "upstream"),
          all(gr$distance >= -FLANK & gr$distance < FLANK),
          all(gr$n_measured == rowSums(gr$z != SENTINEL)))

cat("\nGRanges:", format(length(gr), big.mark = ","), "ranges |",
    ncol(gr$z), "biosample columns in z |", format(object.size(gr), units = "MB"), "\n")
saveRDS(gr, OUT_RDS)
cat("Saved:", OUT_RDS, "\n")
cat("\nNOTE: gr$z keeps the -10 sentinel. Mask it before averaging:\n",
    "  z <- gr$z; z[z == -10] <- NA; rowMeans(z, na.rm = TRUE)\n")
###
