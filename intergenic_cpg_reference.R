###
### Per-CpG intergenic methylation reference, both species
###
### Differs from the earlier reference (mean of intergenic WINDOW means) in two
### ways that both matter:
###   - averages over CpGs, not over windows, so a CpG-dense stretch contributes
###     in proportion to its CpG content rather than counting once;
###   - applies NO >=3 CpG filter, so CpG-poor intergenic sequence is included.
###     That filter was dropping ~28% of drawn human intergenic windows, biasing
###     the old reference toward CpG-dense regions.
###
### Both species are computed exactly, over every intergenic CpG -- yeast
### including those in sub-500 bp stretches that could never host a window, human
### by streaming the BigWig one chromosome at a time and accumulating a running
### sum rather than holding ~9 M records in memory.  No sampling in either.
###

suppressMessages({
  library(AnnotationHub); library(ensembldb)
  library(GenomicRanges); library(rtracklayer); library(readr)
})
set.seed(1)

OUTDIR <- "epigenetics_selection_updated/yeast_methylation"
## Yeast sample, as in yeast_meth_vs_essentiality.R: the primary sample writes
## unsuffixed outputs, any other gets an _<accession> suffix.
PRIMARY <- "ERR4292360"
SAMPLE  <- Sys.getenv("SAMPLE", PRIMARY)
SUF     <- if (SAMPLE == PRIMARY) "" else paste0("_", SAMPLE)
## The human reference does not depend on the yeast sample, and recomputing it
## means streaming the Roadmap BigWig over 22 chromosomes.  REUSE_HUMAN=1 takes
## ref_cpg_human from the existing unsuffixed rda instead of recomputing it;
## the value is identical either way.
REUSE_HUMAN <- Sys.getenv("REUSE_HUMAN", "0") == "1"
MARGIN_H <- 10000     # human: intergenic = >= this far from any annotated gene
MARGIN_Y <- 500       # yeast: exclude gene bodies + this much upstream
ah <- AnnotationHub()

### ---- yeast: exact ----
m <- read_tsv(file.path(OUTDIR, sprintf("%s.CpG_methylation.txt", SAMPLE)),
              col_types = cols(chrom = col_character(), pos = col_integer(),
                               meth = col_integer(), unmeth = col_integer(),
                               cov = col_integer(), meth_pct = col_double()))
m <- m[m$cov >= 10 & m$chrom != "Mito", ]
cg <- GRanges(m$chrom, IRanges(m$pos, width = 1), frac = m$meth_pct / 100)

edb_y <- ah[["AH116997"]]
gy <- genes(edb_y, columns = "gene_id")
gy <- gy[seqnames(gy) != "Mito"]; seqlevels(gy) <- setdiff(seqlevels(gy), "Mito")
excl_y <- reduce(trim(c(granges(gy),
                        granges(promoters(gy, upstream = MARGIN_Y, downstream = 0)))),
                 ignore.strand = TRUE)
free_y <- gaps(excl_y)
free_y <- free_y[strand(free_y) == "*" & seqnames(free_y) %in% seqlevels(gy)]
cg_y <- cg$frac[queryHits(findOverlaps(cg, free_y))]      # no width or CpG-count filter
ref_cpg_yeast <- mean(cg_y)
cat(sprintf("YEAST  intergenic sequence %s bp | CpGs %s | per-CpG mean %.4f (exact, SE %.5f)\n",
            format(sum(width(free_y)), big.mark = ","), format(length(cg_y), big.mark = ","),
            ref_cpg_yeast, sd(cg_y) / sqrt(length(cg_y))))

### ---- human: exhaustive over every intergenic CpG ----
###
### 836 Mb is too much to hold in memory as a GRanges, so the BigWig is read one
### chromosome at a time and only a running sum and count are kept.  No sampling.
###
if (REUSE_HUMAN) {
  hr <- new.env(); load(file.path(OUTDIR, "intergenic_cpg_reference.rda"), envir = hr)
  ref_cpg_human <- hr$ref_cpg_human
  cat(sprintf("HUMAN  reused from intergenic_cpg_reference.rda: per-CpG mean %.4f\n",
              ref_cpg_human))
} else {
  edb_h <- ah[["AH98047"]]
  gh <- genes(edb_h, columns = "gene_id")
  seqlevelsStyle(gh) <- "UCSC"; chrs <- paste0("chr", 1:22)
  gh <- gh[seqnames(gh) %in% chrs]; seqlevels(gh) <- chrs; genome(gh) <- "hg38"
  excl_h <- reduce(trim(gh + MARGIN_H), ignore.strand = TRUE)
  free_h <- gaps(excl_h)
  free_h <- free_h[strand(free_h) == "*" & seqnames(free_h) %in% chrs]
  cat(sprintf("HUMAN  intergenic sequence %s bp in %d stretches\n",
              format(sum(width(free_h)), big.mark = ","), length(free_h)))

  liftTo <- function(gr, chain, to) {
    seqlevelsStyle(gr) <- "UCSC"; out <- unlist(liftOver(gr, chain)); genome(out) <- to; out
  }
  chain38to19 <- ah[["AH14108"]]
  bwf <- BigWigFile(unname(AnnotationHub::cache(ah["AH49492"])))

  tot_sum <- 0; tot_n <- 0; tot_bp <- 0
  for (ch in chrs) {
    fr <- free_h[seqnames(free_h) == ch]
    if (!length(fr)) next
    f19 <- reduce(liftTo(fr, chain38to19, "hg19"))
    seqinfo(f19) <- Seqinfo(seqnames = seqlevels(f19))
    cp <- import(bwf, which = f19)
    tot_sum <- tot_sum + sum(cp$score); tot_n <- tot_n + length(cp)
    tot_bp  <- tot_bp + sum(width(f19))
    cat(sprintf("   %-6s %9s bp -> %8s CpGs  running mean %.4f\n",
                ch, format(sum(width(f19)), big.mark = ","),
                format(length(cp), big.mark = ","), tot_sum / tot_n))
    rm(cp, f19); gc(verbose = FALSE)
  }
  ref_cpg_human <- tot_sum / tot_n
  cat(sprintf("HUMAN  EXHAUSTIVE: %s bp (hg19) | %s CpGs | per-CpG mean %.4f\n",
              format(tot_bp, big.mark = ","), format(tot_n, big.mark = ","), ref_cpg_human))
}

cat(sprintf("\nfor comparison, the window-mean references used previously:\n"))
y <- new.env(); load(file.path(OUTDIR, sprintf("yeast_meth_vs_essentiality%s.rda", SUF)), envir = y)
h <- new.env(); load(file.path(OUTDIR, "human_meth_ridge.rda"), envir = h)
cat(sprintf("  yeast %.4f -> %.4f  (logit %+.3f -> %+.3f, shift %+.3f)\n",
            mean(as.numeric(y$intergenic_meth)), ref_cpg_yeast,
            qlogis(mean(as.numeric(y$intergenic_meth))), qlogis(ref_cpg_yeast),
            qlogis(ref_cpg_yeast) - qlogis(mean(as.numeric(y$intergenic_meth)))))
cat(sprintf("  human %.4f -> %.4f  (logit %+.3f -> %+.3f, shift %+.3f)\n",
            mean(as.numeric(h$vals$intergenic)), ref_cpg_human,
            qlogis(mean(as.numeric(h$vals$intergenic))), qlogis(ref_cpg_human),
            qlogis(ref_cpg_human) - qlogis(mean(as.numeric(h$vals$intergenic)))))

save(ref_cpg_yeast, ref_cpg_human, MARGIN_Y, MARGIN_H, SAMPLE,
     file = file.path(OUTDIR, sprintf("intergenic_cpg_reference%s.rda", SUF)))
cat(sprintf("\nSaved: intergenic_cpg_reference%s.rda\n", SUF))
