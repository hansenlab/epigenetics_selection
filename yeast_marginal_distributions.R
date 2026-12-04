###
### Marginal genome-wide distribution of CpG methylation in yeast, by region type
###
###   promoters     -500..0 relative to the ATG (the pre-specified window)
###   intergenic    neither gene body nor promoter (>= 500 bp from any gene start)
###   gene bodies   ATG+500 to the gene end, tiled
###
### All three use 500 bp windows and the same >= 3 covered-CpG rule, so the
### distributions are comparable. Densities are computed on data reflected about
### 0 and 1 and doubled, because methylation is bounded and piles up against both
### ends -- a plain kernel estimate would leak mass outside [0,1] and understate
### the density at the boundaries.
###

suppressMessages({
  library(AnnotationHub); library(ensembldb)
  library(GenomicRanges); library(readr)
})

DIR    <- "epigenetics_selection_updated"
OUTDIR <- file.path(DIR, "yeast_methylation")
MIN_CPG <- 3; MIN_COV <- 10; WIN <- 500; PROM_HALF <- 500

y <- new.env(); load(file.path(OUTDIR, "yeast_meth_vs_essentiality.rda"), envir = y)

m <- read_tsv(file.path(OUTDIR, "ERR4292360.CpG_methylation.txt"),
              col_types = cols(chrom = col_character(), pos = col_integer(),
                               meth = col_integer(), unmeth = col_integer(),
                               cov = col_integer(), meth_pct = col_double()))
m <- m[m$cov >= MIN_COV & m$chrom != "Mito", ]
cg <- GRanges(m$chrom, IRanges(m$pos, width = 1), score = m$meth_pct / 100)

winMeth <- function(win) {
  ov <- findOverlaps(win, cg); by <- split(cg$score[subjectHits(ov)], queryHits(ov))
  n <- lengths(by); out <- rep(NA_real_, length(win))
  out[as.integer(names(by))[n >= MIN_CPG]] <- vapply(by[n >= MIN_CPG], mean, numeric(1))
  out[!is.na(out)]
}

ah <- AnnotationHub(); edb <- ah[["AH116997"]]
g <- genes(edb, columns = c("gene_id", "gene_biotype"))
g <- g[g$gene_biotype == "protein_coding"]
g <- g[seqnames(g) != "Mito"]; seqlevels(g) <- setdiff(seqlevels(g), "Mito")

## promoters: 500 bp ending at the ATG
tss   <- resize(g, 1, fix = "start")
w0    <- resize(tss, WIN, fix = "center")
prom  <- GenomicRanges::shift(w0, ifelse(as.logical(strand(w0) == "+"), -250, 250))

## gene bodies: from ATG+500 to the gene end, tiled at WIN; skips genes too short
body <- g[width(g) > PROM_HALF + WIN]
body <- narrow(body, start = ifelse(as.logical(strand(body) == "+"), PROM_HALF + 1, 1),
                     end   = ifelse(as.logical(strand(body) == "+"), width(body), width(body) - PROM_HALF))
bt <- unlist(slidingWindows(body, width = WIN, step = WIN))
bt <- bt[width(bt) == WIN]

v <- list(promoter   = winMeth(trim(prom)),
          intergenic = as.numeric(y$intergenic_meth),
          `gene body` = winMeth(bt))

cat("region                 n      mean   median      IQR\n")
for (nm in names(v))
  cat(sprintf("%-14s %7d   %.4f   %.4f   %.3f-%.3f\n", nm, length(v[[nm]]),
              mean(v[[nm]]), median(v[[nm]]), quantile(v[[nm]], .25), quantile(v[[nm]], .75)))
cat("\npairwise Wilcoxon:\n")
cb <- combn(names(v), 2)
for (j in seq_len(ncol(cb)))
  cat(sprintf("   %-11s vs %-11s p = %s\n", cb[1, j], cb[2, j],
      format.pval(suppressWarnings(wilcox.test(v[[cb[1,j]]], v[[cb[2,j]]]))$p.value, digits = 3)))

## reflection-corrected density on [0, 1]
dens01 <- function(x, n = 512) {
  d <- density(c(x, -x, 2 - x), from = 0, to = 1, n = n)
  d$y <- d$y * 3; d
}
dl <- lapply(v, dens01)
COL <- c(promoter = "#b2182b", intergenic = "#525252", `gene body` = "#2166ac")

quartz(file = file.path(OUTDIR, "yeast_marginal_distributions.pdf"),
       width = 2.8, height = 2.4, pointsize = 8, type = "pdf")
par(mar = c(3.2, 3.3, 0.6, 0.6), mgp = c(2.0, 0.5, 0), bty = "l", tcl = -0.3)
plot(NA, xlim = c(0, 1), ylim = c(0, max(vapply(dl, function(d) max(d$y), numeric(1))) * 1.05),
     xlab = "mean CpG methylation (500 bp windows)", ylab = "density",
     cex.axis = 0.85, cex.lab = 0.9)
for (nm in names(dl)) lines(dl[[nm]], col = COL[nm], lwd = 2.2)
legend("topright", legend = sprintf("%s (%d)", names(v), vapply(v, length, integer(1))),
       col = COL[names(v)], lwd = 2.2, bty = "n", cex = 0.7, seg.len = 1.4)
dev.off()

save(v, file = file.path(OUTDIR, "yeast_marginal_distributions.rda"))
cat("\nSaved: yeast_methylation/yeast_marginal_distributions.pdf\n")
