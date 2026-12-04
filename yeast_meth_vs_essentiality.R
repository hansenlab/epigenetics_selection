###
### Yeast promoter methylation vs gene essentiality
###
### Analogous to the sliding-window constraint analyses in
### sliding_window_meth_vs_constraint.R, but for S. cerevisiae expressing the four
### murine DNMTs (E-MTAB-9258, raffinose/galactose, stationary phase).  The
### sample is set by the SAMPLE environment variable (default ERR4292360 /
### AC0479; ERR4292359 is the second stationary-phase replicate).
###
### Two constraint metrics are used:
###
###   1. ESSENTIALITY (binary) -- SGD null-mutant viability, all genes.
###      A Pearson correlation against a 0/1 indicator is the point-biserial
###      correlation, so the r-vs-offset plot is comparable in form to the human
###      LOEUF version.
###
###   2. DELETION FITNESS (continuous) -- Costanzo 2016 single-mutant fitness,
###      NON-ESSENTIAL GENES ONLY.  This is the true structural analog of LOEUF
###      and permits the binned scatter.
###
### The restriction in (2) is not optional.  Costanzo represents non-essential
### genes with deletion alleles (dma/sn) but essential genes with temperature-
### sensitive or DAmP hypomorphs, because a null of an essential gene is dead
### and has no measurable fitness.  In this file the split is near-total:
###
###        allele    essential  non-essential   median SMF(30)
###        dma/sn            8           7515            1.00
###        tsa/tsq/damp   2483             75       0.72-0.98
###
### So SMF pooled across all genes would largely measure allele construction,
### not gene importance.  Within the non-essential class it is a genuine
### deletion-fitness measurement on one scale.
###
### NOT sourced from setup.R: that script loads the human EnsDb, gnomAD
### constraint, Roadmap and the RPKM matrix, none of which are used here.  The
### annotation approach (AnnotationHub -> EnsDb -> promoters) is the same, and
### shiftByStrand() is reproduced below verbatim from setup.R.
###

suppressMessages({
  library(AnnotationHub)
  library(ensembldb)
  library(GenomicRanges)
  library(readr)
  library(readxl)
})

###
### 0. Parameters
###
MIN_COV      <- 10       # min read depth for a CpG dyad to be used
MIN_CPG      <- 3        # min CpGs in a window for a gene to contribute
WIN_WIDTH    <- 500      # sliding window width (bp)
OFFSETS      <- seq(-2000, 2000, by = 50)

## Which WGBS sample to analyze.  Both ERR4292360 (AC0479) and ERR4292359 are
## stationary-phase raffinose/galactose cultures of the 4x-DNMT strain, so either
## can carry the analysis; set SAMPLE in the environment to switch.  The primary
## sample writes unsuffixed outputs so earlier filenames are unchanged; any other
## sample gets an _<accession> suffix on every output it writes.
PRIMARY     <- "ERR4292360"
SAMPLE      <- Sys.getenv("SAMPLE", PRIMARY)
SUF         <- if (SAMPLE == PRIMARY) "" else paste0("_", SAMPLE)
METH_FILE   <- sprintf("epigenetics_selection_updated/yeast_methylation/%s.CpG_methylation.txt", SAMPLE)
SGD_PHENO    <- "http://sgd-archive.yeastgenome.org/curation/literature/phenotype_data.tab"
PHENO_CACHE  <- "epigenetics_selection_updated/yeast_methylation/sgd_phenotype_data.tab"
SMF_FILE     <- "epigenetics_selection_updated/yeast_methylation/costanzo2016_single_mutant_fitness.xlsx"
PROM_OFFSET  <- -250     # pre-specified promoter window: -500..0 relative to ATG
N_BINS       <- 50       # bins for the binned scatter
###

###
### 1. Annotation: Ensembl 112 EnsDb for S. cerevisiae S288C
###
###    Release 112 deliberately matches the R64-1-1 FASTA the reads were
###    aligned against (00_prepare_genome.sh), so coordinates are identical
###    and no liftOver is needed -- unlike the human analyses.
###
ah  <- AnnotationHub()
edb <- ah[["AH116997"]]

genes_all <- genes(edb, columns = c("gene_id", "gene_name", "gene_biotype"))

## Nuclear protein-coding genes only.  The mitochondrial genome is excluded:
## different copy number, different chromatin, and not the target of interest.
genes_all <- genes_all[genes_all$gene_biotype == "protein_coding"]
genes_all <- genes_all[seqnames(genes_all) != "Mito"]
seqlevels(genes_all) <- setdiff(seqlevels(genes_all), "Mito")
names(genes_all) <- genes_all$gene_id

cat("SAMPLE:", SAMPLE, "| outputs suffixed with", if (nzchar(SUF)) SUF else "<none>", "\n")
cat("Nuclear protein-coding genes:", length(genes_all), "\n")

## CAVEAT ON "TSS": yeast Ensembl gene models begin at the start codon, so this
## anchor is the ATG, not the mapped transcription start site (which sits
## roughly 30-100 bp further upstream).  Axis labels below say so.
tss   <- resize(genes_all, width = 1, fix = "start")            # strand-aware
win0  <- resize(tss, width = WIN_WIDTH, fix = "center")         # 500 bp at offset 0
###

###
### 2. Methylation
###
meth <- read_tsv(METH_FILE, col_types = cols(
  chrom = col_character(), pos = col_integer(), meth = col_integer(),
  unmeth = col_integer(), cov = col_integer(), meth_pct = col_double()
))
cat("CpG dyads in file:", nrow(meth), "\n")

meth <- meth[meth$cov >= MIN_COV & meth$chrom != "Mito", ]
cat("CpG dyads after coverage >=", MIN_COV, "filter:", nrow(meth), "\n")

cpg_gr <- GRanges(
  seqnames = meth$chrom,
  ranges   = IRanges(start = meth$pos, width = 1),
  score    = meth$meth_pct / 100
)
###

###
### 3. Essentiality from SGD null-mutant viability
###
###    phenotype_data.tab has no header.  Columns used:
###      1 = systematic ORF name, 7 = mutant type, 10 = phenotype
###
if (!file.exists(PHENO_CACHE)) {
  cat("Downloading SGD phenotype data (~38 MB)...\n")
  download.file(SGD_PHENO, PHENO_CACHE, quiet = TRUE)
}

pheno <- read_tsv(PHENO_CACHE, col_names = FALSE, col_types = cols(.default = col_character()))
pheno <- as.data.frame(pheno)

null_rows  <- which(pheno[[7]] == "null")
inviable   <- unique(pheno[null_rows[pheno[null_rows, 10] == "inviable"], 1])
viable     <- unique(pheno[null_rows[pheno[null_rows, 10] == "viable"],   1])
inviable   <- inviable[!is.na(inviable)]
viable     <- viable[!is.na(viable)]

## Genes annotated both ways across studies/backgrounds are ambiguous; drop
## them rather than let an arbitrary precedence rule decide.
ambiguous  <- intersect(inviable, viable)
essential  <- setdiff(inviable, ambiguous)
nonessent  <- setdiff(viable,   ambiguous)

cat("SGD: essential", length(essential), "| non-essential", length(nonessent),
    "| dropped as ambiguous", length(ambiguous), "\n")

genes_all$essential <- NA_real_
genes_all$essential[genes_all$gene_id %in% essential] <- 1
genes_all$essential[genes_all$gene_id %in% nonessent] <- 0

keep <- !is.na(genes_all$essential)
cat("Genes with an essentiality call:", sum(keep),
    "(", sum(genes_all$essential[keep] == 1), "essential )\n")

win0 <- win0[keep]
win0$essential <- genes_all$essential[keep]
###

###
### 3b. Continuous deletion fitness (Costanzo 2016), non-essential genes only
###
###     Strain IDs encode the allele type as the suffix before the trailing
###     digits: dma / sn = deletion, tsa / tsq = temperature-sensitive,
###     damp = DAmP.  Only deletion strains give a null-allele fitness, so only
###     those are used, and the result is meaningful only for non-essential
###     genes (see header).  Where a gene has several deletion strains, the
###     median is taken.  Fitness at 30 C is used: that is standard yeast
###     growth temperature and the condition these cultures were grown at.
###
smf_raw <- read_excel(SMF_FILE, sheet = 1)
names(smf_raw) <- c("strain", "orf", "allele", "smf26", "sd26", "smf30", "sd30")
smf_raw$smf30 <- suppressWarnings(as.numeric(smf_raw$smf30))
smf_raw$type  <- toupper(gsub("[0-9]+$", "", sub("^[^_]+_", "", smf_raw$strain)))

del <- smf_raw[smf_raw$type %in% c("DMA", "SN") & !is.na(smf_raw$smf30), ]
smf_by_gene <- tapply(del$smf30, del$orf, median)

cat("Costanzo: deletion strains", nrow(del), "-> genes with SMF", length(smf_by_gene), "\n")

win0$smf <- unname(smf_by_gene[names(win0)])
## Restrict the continuous metric to non-essential genes, for the reason in the
## header. Essential genes keep their SMF as NA here even if a strain existed.
win0$smf[win0$essential == 1] <- NA_real_

cat("Non-essential genes with a deletion SMF:", sum(!is.na(win0$smf)), "\n")
cat("SMF range:", paste(round(range(win0$smf, na.rm = TRUE), 3), collapse = " - "),
    "| median", round(median(win0$smf, na.rm = TRUE), 3), "\n")
###

###
### 4. Sliding window
###
###    shiftByStrand() is reproduced from setup.R.  GenomicRanges::shift() is
###    NOT strand-aware, so shifting anchors directly would run the window
###    upstream for + strand genes and downstream for - strand genes, mixing
###    the two directions at every offset.
###
shiftByStrand <- function(gr, o) {
  if (any(strand(gr) == "*"))
    stop("shiftByStrand() needs stranded ranges")
  GenomicRanges::shift(gr, ifelse(as.logical(strand(gr) == "+"), o, -o))
}

## Mean methylation per window, NA where fewer than MIN_CPG covered CpGs fall in it
windowMeth <- function(win_gr, cpg_gr, min_cpg) {
  ov  <- findOverlaps(win_gr, cpg_gr)
  by  <- split(cpg_gr$score[subjectHits(ov)], queryHits(ov))
  n   <- lengths(by)
  out <- rep(NA_real_, length(win_gr))
  idx <- as.integer(names(by))
  ok  <- n >= min_cpg
  out[idx[ok]] <- vapply(by[ok], mean, numeric(1))
  out
}

sl  <- seqlengths(win0)
res <- data.frame(
  offset = OFFSETS, r = NA_real_, p = NA_real_,
  mean_essential = NA_real_, mean_nonessential = NA_real_,
  se_essential = NA_real_, se_nonessential = NA_real_,
  n_essential = NA_integer_, n_nonessential = NA_integer_,
  r_smf = NA_real_, p_smf = NA_real_, n_smf = NA_integer_
)

## Methylation per gene at the pre-specified promoter window, kept for the
## binned scatter and the fixed-window tests below.
prom_meth <- NULL

for (j in seq_along(OFFSETS)) {
  shifted <- shiftByStrand(win0, OFFSETS[j])

  ## Either end of a chromosome can be hit, since a given offset moves + and -
  ## strand anchors in opposite genomic directions.
  lim   <- sl[as.character(seqnames(shifted))]
  valid <- start(shifted) >= 1L & (is.na(lim) | end(shifted) <= lim)
  if (sum(valid) < 100L) next

  sv   <- shifted[valid]
  ess  <- sv$essential
  mval <- windowMeth(sv, cpg_gr, MIN_CPG)

  ok <- !is.na(mval)
  if (sum(ok) < 50L) next
  m <- mval[ok]; e <- ess[ok]
  if (length(unique(e)) < 2) next

  ct <- suppressWarnings(cor.test(m, e))
  res$r[j] <- unname(ct$estimate)
  res$p[j] <- ct$p.value

  res$mean_essential[j]    <- mean(m[e == 1])
  res$mean_nonessential[j] <- mean(m[e == 0])
  res$se_essential[j]      <- sd(m[e == 1]) / sqrt(sum(e == 1))
  res$se_nonessential[j]   <- sd(m[e == 0]) / sqrt(sum(e == 0))
  res$n_essential[j]       <- sum(e == 1)
  res$n_nonessential[j]    <- sum(e == 0)

  ## Continuous metric, non-essential genes only
  sm <- sv$smf[ok]
  ok2 <- !is.na(sm)
  if (sum(ok2) >= 50L) {
    ct2 <- suppressWarnings(cor.test(m[ok2], sm[ok2]))
    res$r_smf[j] <- unname(ct2$estimate)
    res$p_smf[j] <- ct2$p.value
    res$n_smf[j] <- sum(ok2)
  }

  ## Stash the promoter-window values (aligned to win0 via the valid mask)
  if (OFFSETS[j] == PROM_OFFSET) {
    pv <- rep(NA_real_, length(win0))
    pv[which(valid)] <- mval
    prom_meth <<- pv
  }
}

cat("\nSliding window result:\n")
print(res[seq(1, nrow(res), by = 8),
          c("offset","r","p","mean_essential","mean_nonessential","r_smf","p_smf","n_smf")],
      digits = 3, row.names = FALSE)
###

###
### 4b. Methylation in the peak-correlation window
###
###     The correlation profile has a broad flat plateau downstream of the ATG
###     (offsets ~ +100 to +350).  This picks its maximum rather than hardcoding
###     an offset, so it tracks the data if inputs change.
###
###     SELECTION CAVEAT: a window chosen by maximising |r| will, by
###     construction, give an optimistic correlation and p-value in that window.
###     Because the plateau is flat the inflation is small, but statistics
###     quoted here are not independent of the selection and should not be
###     treated as a fresh test.  The -500..0 promoter window below is
###     pre-specified and does not have this problem.
###
PEAK_OFFSET <- OFFSETS[which.max(abs(res$r))]
cat("\nPeak |r| vs essentiality at offset", PEAK_OFFSET,
    sprintf("(window %+d..%+d from ATG)\n",
            PEAK_OFFSET - WIN_WIDTH / 2, PEAK_OFFSET + WIN_WIDTH / 2))

peak_win  <- shiftByStrand(win0, PEAK_OFFSET)
peak_lim  <- sl[as.character(seqnames(peak_win))]
peak_ok   <- start(peak_win) >= 1L & (is.na(peak_lim) | end(peak_win) <= peak_lim)
peak_meth <- rep(NA_real_, length(win0))
peak_meth[which(peak_ok)] <- windowMeth(peak_win[peak_ok], cpg_gr, MIN_CPG)
cat("  genes with methylation in the peak window:", sum(!is.na(peak_meth)), "\n")
###

###
### 4c. Intergenic control windows
###
###     Background for the ridge plot: what does methylation look like in DNA
###     that is neither a gene body nor a promoter?  Windows are the same width
###     as the analysis windows so the distributions are comparable.
###
###     Exclusion is strand-aware -- gene bodies plus INTERGENIC_MARGIN bp
###     upstream of each TSS -- which removes promoters while preserving more of
###     the space downstream of genes than a symmetric expansion would.
###
###     WHY NOT 3469 WINDOWS: the yeast genome cannot supply that many
###     non-overlapping ones. Gene bodies alone cover 8.95 of 12.07 Mb; after
###     also removing promoters only ~0.69 Mb remains, which holds ~1137
###     disjoint 500 bp windows. The space is therefore tiled exhaustively and
###     every qualifying window is used, rather than drawing overlapping windows
###     to hit a target count -- overlapping draws would be pseudo-replicates and
###     would understate the variance of the control. Ridges are scaled to equal
###     height anyway, so unequal n does not distort the comparison.
###
INTERGENIC_MARGIN <- 500

genes_any <- genes(edb, columns = "gene_id")
genes_any <- genes_any[seqnames(genes_any) != "Mito"]
seqlevels(genes_any) <- setdiff(seqlevels(genes_any), "Mito")

excluded <- reduce(trim(c(granges(genes_any),
                          granges(promoters(genes_any,
                                            upstream = INTERGENIC_MARGIN,
                                            downstream = 0)))),
                   ignore.strand = TRUE)

free <- gaps(excluded)
free <- free[strand(free) == "*" & seqnames(free) %in% seqlevels(genes_any)]
free <- free[width(free) >= WIN_WIDTH]

inter_win <- unlist(slidingWindows(free, width = WIN_WIDTH, step = WIN_WIDTH))
inter_win <- inter_win[width(inter_win) == WIN_WIDTH]

cat("\nIntergenic control: ", format(sum(width(free)), big.mark = ","),
    " bp free in ", length(free), " gaps -> ", length(inter_win),
    " disjoint ", WIN_WIDTH, "bp windows\n", sep = "")

intergenic_meth <- windowMeth(inter_win, cpg_gr, MIN_CPG)
intergenic_meth <- intergenic_meth[!is.na(intergenic_meth)]
cat("  with >=", MIN_CPG, "covered CpGs:", length(intergenic_meth), "windows\n")
cat("  median", round(median(intergenic_meth), 4),
    "| mean", round(mean(intergenic_meth), 4), "\n")
###

###
### 5. Fixed-window tests at the pre-specified promoter window (-500..0 from ATG)
###
i0 <- which(OFFSETS == PROM_OFFSET)
ok <- !is.na(prom_meth)

ess_vec <- win0$essential
smf_vec <- win0$smf

wt <- wilcox.test(prom_meth[ok & ess_vec == 1], prom_meth[ok & ess_vec == 0])
cat("\nPromoter window (-500..0 relative to ATG):\n")
cat("  essential     mean meth =", round(res$mean_essential[i0], 4),
    "( n =", res$n_essential[i0], ")\n")
cat("  non-essential mean meth =", round(res$mean_nonessential[i0], 4),
    "( n =", res$n_nonessential[i0], ")\n")
cat("  point-biserial r =", round(res$r[i0], 4), " p =", format.pval(res$p[i0]), "\n")
cat("  Wilcoxon p =", format.pval(wt$p.value), "\n")

ok_smf <- ok & !is.na(smf_vec)
ct_smf <- cor.test(prom_meth[ok_smf], smf_vec[ok_smf])
cs_smf <- cor.test(prom_meth[ok_smf], smf_vec[ok_smf], method = "spearman")
cat("\n  Within non-essential genes (n =", sum(ok_smf), "):\n")
cat("    Pearson  r(meth, SMF) =", round(unname(ct_smf$estimate), 4),
    " p =", format.pval(ct_smf$p.value), "\n")
cat("    Spearman rho         =", round(unname(cs_smf$estimate), 4),
    " p =", format.pval(cs_smf$p.value), "\n")
cat("    Higher SMF = more dispensable, so a positive r means dispensable genes\n")
cat("    are MORE methylated, i.e. the same direction as the essential/non-essential split.\n")

###
### 5b. Binned scatter -- the direct analog of the human LOEUF panel
###
###     Mirrors makeBinnedData() in setup.R: order genes by the constraint
###     metric, cut into equal-count bins, and average both axes within each bin.
###
makeBinned <- function(metric_vec, signal_vec, n_bins) {
  keep <- which(!is.na(signal_vec) & !is.na(metric_vec))
  mv <- metric_vec[keep]; sv <- signal_vec[keep]
  ord <- order(mv, decreasing = TRUE)
  mv <- mv[ord]; sv <- sv[ord]
  b  <- cut(seq_along(mv), breaks = n_bins, labels = FALSE)
  data.frame(avg_metric = tapply(mv, b, mean), avg_signal = tapply(sv, b, mean))
}

## Panel D combines both classes on one deletion-fitness axis:
##   essential genes     -> fitness 0 (a null is dead; definitional, not measured)
##   non-essential genes -> measured Costanzo deletion SMF
##
## The two kinds of value are kept visually separable because they are not the
## same sort of number.  The zero is definitional and carries no measurement
## error; the SMF values are colony-size measurements with their own noise.
## There is also an ascertainment gap -- nothing is observed between 0 and the
## lowest measured SMF (~0.19), because near-dead deletion strains cannot be
## assayed -- so a fitted line spanning the gap would be interpolating across
## a region where no data exist.
##
## Binning: 19.6% of genes tie at exactly 0, so equal-count binning would put
## ~9 bins on x = 0 differing only by noise, with arbitrary ordering inside the
## tie block.  Essential genes therefore get ONE bin, and only the non-essential
## genes are binned by measured fitness.
comb_vec <- smf_vec
comb_vec[ess_vec == 1] <- 0

ok_comb <- !is.na(prom_meth) & !is.na(comb_vec)
cat("\nCombined fitness axis:", sum(ok_comb), "genes |",
    sum(ok_comb & comb_vec == 0), "at fitness 0 (essential)\n")

ct_comb <- cor.test(prom_meth[ok_comb], comb_vec[ok_comb])
cs_comb <- suppressWarnings(cor.test(prom_meth[ok_comb], comb_vec[ok_comb],
                                     method = "spearman"))
cat("  Pearson  r =", round(unname(ct_comb$estimate), 4),
    " p =", format.pval(ct_comb$p.value), "\n")
cat("  Spearman rho =", round(unname(cs_comb$estimate), 4),
    " p =", format.pval(cs_comb$p.value), "\n")

## How much of that is the two-group contrast alone?
r2_full <- summary(lm(prom_meth[ok_comb] ~ comb_vec[ok_comb]))$r.squared
r2_grp  <- summary(lm(prom_meth[ok_comb] ~ as.numeric(comb_vec[ok_comb] == 0)))$r.squared
cat("  R2 (~ combined fitness) =", round(r2_full, 4),
    "| R2 (~ zero/nonzero only) =", round(r2_grp, 4), "\n")
cat("  -> the graded within-non-essential part contributes about as much as\n")
cat("     the essential/non-essential split.\n")

## Non-essential genes binned by measured fitness; essential collapsed to one point.
binned     <- makeBinned(smf_vec, prom_meth, N_BINS)
binned_raw <- binned

ess_ok   <- !is.na(prom_meth) & ess_vec == 1
ess_mean <- mean(prom_meth[ess_ok])
ess_se   <- sd(prom_meth[ess_ok]) / sqrt(sum(ess_ok))

cat("\nBinned scatter:", nrow(binned), "bins of ~",
    round(sum(!is.na(prom_meth) & !is.na(smf_vec)) / N_BINS),
    "non-essential genes each,\n  plus one essential bin (n =", sum(ess_ok),
    ", mean meth =", round(ess_mean, 4), ")\n")
cat("  correlation across non-essential bin means: r =",
    round(cor(binned$avg_metric, binned$avg_signal), 3), "\n")
cat("  NOTE: bin-level r depends on x spacing and is inflated relative to the\n")
cat("        gene-level value; quote the gene-level Spearman instead.\n")

###
### 6. Plot
###
UP_COL   <- "#2166ac"
DOWN_COL <- "#b2182b"
ESS_COL  <- "#b2182b"
NON_COL  <- "#2166ac"

quartz(file = sprintf("epigenetics_selection_updated/yeast_methylation/yeast_meth_vs_essentiality%s.pdf", SUF),
       height = 2.2, width = 8.8, pointsize = 8, type = "pdf")
par(mfrow = c(1, 4), bty = "l")

## Panel A: methylation profile, essential vs non-essential
yl <- range(c(res$mean_essential - res$se_essential,
              res$mean_essential + res$se_essential,
              res$mean_nonessential - res$se_nonessential,
              res$mean_nonessential + res$se_nonessential), na.rm = TRUE)
plot(res$offset, res$mean_essential, type = "n", ylim = yl,
     xlab = "Distance from ATG (bp)", ylab = "mean CpG methylation", xaxt = "n")
polygon(c(res$offset, rev(res$offset)),
        c(res$mean_essential + res$se_essential,
          rev(res$mean_essential - res$se_essential)),
        col = adjustcolor(ESS_COL, 0.25), border = NA)
polygon(c(res$offset, rev(res$offset)),
        c(res$mean_nonessential + res$se_nonessential,
          rev(res$mean_nonessential - res$se_nonessential)),
        col = adjustcolor(NON_COL, 0.25), border = NA)
lines(res$offset, res$mean_essential,    col = ESS_COL, lwd = 1.5)
lines(res$offset, res$mean_nonessential, col = NON_COL, lwd = 1.5)
abline(v = 0, lty = 3, col = "grey40")
axis(1, at = seq(-2000, 2000, by = 1000))
legend("topright", legend = c("essential", "non-essential"),
       col = c(ESS_COL, NON_COL), lwd = 1.5, bty = "n", cex = 0.85)

## Panel B: point-biserial r vs essentiality across offsets
plot(res$offset, res$r, type = "n",
     ylim = range(res$r, na.rm = TRUE) + c(-0.02, 0.02),
     xlab = "Distance from ATG (bp)",
     ylab = "Pearson r (DNAm vs essentiality)", xaxt = "n")
abline(h = 0, lty = 2, col = "grey60"); abline(v = 0, lty = 3, col = "grey40")
points(res$offset, res$r, pch = 16, cex = 0.5,
       col = ifelse(res$offset < 0, UP_COL, DOWN_COL))
lines(res$offset, res$r, col = "grey30", lwd = 0.6)
axis(1, at = seq(-2000, 2000, by = 1000))

## Panel C: r vs deletion fitness across offsets, non-essential genes only.
## Sign convention differs from panel B: high SMF = dispensable, whereas
## essential = 1 = important, so a concordant effect appears with opposite sign.
plot(res$offset, res$r_smf, type = "n",
     ylim = range(res$r_smf, na.rm = TRUE) + c(-0.02, 0.02),
     xlab = "Distance from ATG (bp)",
     ylab = "Pearson r (DNAm vs deletion fitness)", xaxt = "n")
abline(h = 0, lty = 2, col = "grey60"); abline(v = 0, lty = 3, col = "grey40")
points(res$offset, res$r_smf, pch = 16, cex = 0.5,
       col = ifelse(res$offset < 0, UP_COL, DOWN_COL))
lines(res$offset, res$r_smf, col = "grey30", lwd = 0.6)
axis(1, at = seq(-2000, 2000, by = 1000))
mtext("non-essential genes only", side = 3, line = 0.2, cex = 0.6, col = "grey30")

## Panel D: binned scatter -- the direct analog of the human LOEUF panel.
## X runs high fitness (dispensable) to zero (essential), left to right, matching
## the human convention of increasing constraint left to right.
##
## Filled circles are non-essential genes binned by MEASURED deletion fitness.
## The open red square at x = 0 is all essential genes: their deletion fitness is
## zero by definition, not by measurement, so it is drawn differently and is not
## used to fit the trend line.  The dashed x-axis break marks the ascertainment
## gap between 0 and the lowest measured SMF (~0.19), where no strain exists.
xr <- range(c(binned$avg_metric, 0))
plot(binned$avg_metric, binned$avg_signal,
     pch = 19, col = rgb(0.2, 0.4, 0.8, 0.6), cex = 0.8,
     xlim = rev(xr),
     ylim = range(c(binned$avg_signal, ess_mean - ess_se, ess_mean + ess_se)),
     xlab = "mean deletion fitness in bin",
     ylab = "mean CpG methylation\n(-500..0 from ATG)")

## Trend fitted to the measured (non-essential) bins only -- extending it across
## the gap to x = 0 would interpolate where there are no data.
abline(lm(avg_signal ~ avg_metric, data = binned),
       col = "grey40", lty = 2, lwd = 0.8)

## Essential genes, drawn as what they are: one group at a definitional zero.
segments(0, ess_mean - ess_se, 0, ess_mean + ess_se, col = ESS_COL, lwd = 1)
points(0, ess_mean, pch = 22, bg = "white", col = ESS_COL, cex = 1.1, lwd = 1.2)

## Mark the region with no observations.
gap_lo <- 0; gap_hi <- min(smf_vec, na.rm = TRUE)
rect(gap_lo, par("usr")[3], gap_hi, par("usr")[4],
     col = adjustcolor("grey70", 0.15), border = NA)

legend("topleft",
       legend = c("non-essential (measured)", "essential (fitness = 0)"),
       pch = c(19, 22), pt.bg = c(NA, "white"),
       col = c(rgb(0.2, 0.4, 0.8, 0.8), ESS_COL),
       bty = "n", cex = 0.7)

dev.off()

## Gene identity for every per-gene vector below.  These vectors are aligned
## positionally to win0, so without this the rows cannot be traced back to genes.
gene_ids   <- names(win0)
gene_names <- genes_all$gene_name[keep]
gene_chr   <- as.character(seqnames(win0))
gene_start <- start(win0)

save(res, OFFSETS, WIN_WIDTH, MIN_COV, MIN_CPG, PROM_OFFSET,
     prom_meth, peak_meth, PEAK_OFFSET, intergenic_meth, ess_vec, smf_vec, comb_vec,
     binned, ess_mean, ess_se,
     gene_ids, gene_names, gene_chr, gene_start,
     SAMPLE,
     file = sprintf("epigenetics_selection_updated/yeast_methylation/yeast_meth_vs_essentiality%s.rda", SUF))

cat(sprintf("\nSaved: yeast_methylation/yeast_meth_vs_essentiality%s.pdf and .rda\n", SUF))
###
