###
### Density comparison: one yeast group vs the matched human fraction
###
### GROUP = "essential"  yeast essential genes (19.63% of the gene set) against
###                      the TOP 19.63% of human genes by s_het
### GROUP = "neutral"    yeast non-essential, deletion fitness > 0.9 (65.80%)
###                      against the BOTTOM 65.80% of human genes by s_het
###
### Matching the percentage matters: the yeast group sizes are set by biology
### (SGD essentiality, then a fitness cut), so comparing them to fixed human
### deciles would confound constraint with how much of each distribution the
### group spans.  s_het runs HIGH = constrained, so the constrained yeast group
### maps to the upper s_het tail and the dispensable one to the lower tail.
###
### X axis is the log odds ratio of CpG methylation against each species' own
### INTERGENIC average, so 0 = that species' gene-free background.  That
### reference is the PER-CpG mean over all intergenic CpGs (intergenic_cpg_reference.R),
### not the mean of intergenic window means: it weights each CpG equally rather
### than each window, and applies no minimum-CpG filter, so CpG-poor intergenic
### sequence is represented.  The scale is
### unbounded, so plain kernel density needs no boundary correction -- unlike
### the raw methylation scale, which piles up against 0.
###

suppressMessages(library(readr))

DIR    <- "epigenetics_selection_updated"
OUTDIR <- file.path(DIR, "yeast_methylation")
EPS    <- 1e-3
GROUP  <- Sys.getenv("GROUP", "neutral")
## Yeast sample, as in yeast_meth_vs_essentiality.R.  The primary sample reads
## and writes unsuffixed filenames; any other sample reads its own _<accession>
## inputs and writes an _<accession> output.  The human side is sample-independent.
PRIMARY <- "ERR4292360"
SAMPLE  <- Sys.getenv("SAMPLE", PRIMARY)
SUF     <- if (SAMPLE == PRIMARY) "" else paste0("_", SAMPLE)
lgt <- function(x) { x <- pmin(pmax(x, EPS), 1 - EPS); log(x / (1 - x)) }

y <- new.env(); load(file.path(OUTDIR, sprintf("yeast_meth_vs_essentiality%s.rda", SUF)), envir = y)
h <- new.env(); load(file.path(OUTDIR, "human_meth_ridge.rda"), envir = h)

## ---- yeast: essential genes, peak-correlation window ----
## Apply the not-missing filter to every per-gene vector before combining them;
## they are positionally aligned but of full length until subset.
ok       <- !is.na(y$peak_meth)
meth_all <- y$peak_meth[ok]
ess_all  <- y$ess_vec[ok]
smf_all  <- y$smf_vec[ok]

n_groups <- sum(ess_all == 1 | !is.na(smf_all))   # the three plotted groups
if (GROUP == "essential") {
  ygrp   <- meth_all[ess_all == 1]
  y_lab  <- "yeast essential"
} else {
  ygrp   <- meth_all[ess_all == 0 & !is.na(smf_all) & smf_all > 0.9]
  y_lab  <- "yeast non-ess., fitness > 0.9"
}
frac <- length(ygrp) / n_groups
load(file.path(OUTDIR, sprintf("intergenic_cpg_reference%s.rda", SUF)))   # ref_cpg_yeast / ref_cpg_human
ref_y <- ref_cpg_yeast

## ---- human: matched top fraction by s_het ----
load(file.path(DIR, "methylation_at_promoters_hg38.rda"))
load(file.path(DIR, "shet_vs_loeuf.rda"))
hm <- meth_matrix[["E003_WGBS_FractionalMethylation.bigwig"]]
hs <- as.numeric(shet_by_tx[rownames(meth_matrix)])
k  <- !is.na(hm) & !is.na(hs); hm <- hm[k]; hs <- hs[k]
if (GROUP == "essential") {
  hgrp  <- hm[hs >= quantile(hs, 1 - frac)]
  h_lab <- sprintf("human top %.1f%% s_het", 100 * frac)
} else {
  hgrp  <- hm[hs <= quantile(hs, frac)]
  h_lab <- sprintf("human bottom %.1f%% s_het", 100 * frac)
}
ref_h <- ref_cpg_human

vy <- lgt(ygrp) - lgt(ref_y)
vh <- lgt(hgrp) - lgt(ref_h)

cat(sprintf("yeast sample: %s | group: %s\n", SAMPLE, GROUP))
cat(sprintf("matched fraction: %.2f%%\n", 100 * frac))
cat(sprintf("  %-32s n = %5d  median log-odds %+.2f\n", y_lab, length(vy), median(vy)))
cat(sprintf("  %-32s n = %5d  median log-odds %+.2f\n", h_lab, length(vh), median(vh)))
cat(sprintf("  references: yeast intergenic %.4f | human intergenic %.4f\n", ref_y, ref_h))

dy <- density(vy); dh <- density(vh)
xl <- range(c(dy$x, dh$x)); yl <- c(0, max(dy$y, dh$y) * 1.26)   # headroom so the legend clears the peaks

COL_Y <- "#b2182b"   # yeast
COL_H <- "#2166ac"   # human

quartz(file = file.path(OUTDIR, sprintf("cross_species_density_%s%s.pdf", GROUP, SUF)),
       width = 2.2, height = 2.2, pointsize = 8, type = "pdf")
par(mar = c(3.2, 3.2, 0.6, 0.6), mgp = c(1.9, 0.5, 0), bty = "l", tcl = -0.3)

plot(NA, xlim = xl, ylim = yl, xlab = "log odds ratio vs intergenic average",
     ylab = "density", cex.axis = 0.85, cex.lab = 0.9)
abline(v = 0, lty = 3, col = "grey55", lwd = 0.8)
lines(dy, col = COL_Y, lwd = 2.2)
lines(dh, col = COL_H, lwd = 2.2)

legend("topleft",
       legend = c(sprintf("%s (%d)", y_lab, length(vy)),
                  sprintf("%s (%d)", h_lab, length(vh))),
       col = c(COL_Y, COL_H), lwd = 2.2, bty = "n", cex = 0.7,
       seg.len = 1.4, inset = c(-0.04, -0.02))

dev.off()
cat(sprintf("\nSaved: yeast_methylation/cross_species_density_%s%s.pdf\n", GROUP, SUF))
