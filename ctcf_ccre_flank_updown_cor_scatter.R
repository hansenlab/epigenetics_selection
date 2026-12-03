#!/usr/bin/env Rscript
###
### Upstream vs downstream CTCF-LOEUF correlation, one point per biosample,
### from the TSS-flanking cCREs (+/-500 bp).
###
### Per gene, per biosample:
###   up   = mean z over that gene's cCREs with midpoint in [-500, 0)
###   down = mean z over its cCREs with midpoint in [   0, 500)
### The -10 sentinel is masked first, so a mean is over MEASURED cCREs only and
### is NA when none of them is measured in that biosample.
###
### The correlation with LOEUF is then taken ACROSS GENES, separately for each
### of the 170 biosamples -- a single gene has one LOEUF value, so a within-gene
### correlation does not exist.  That is what makes each point a biosample.
###
### (a) ALL cCREs.  Restricted to the 13,824 genes that have at least one cCRE
###     on BOTH sides, so the two axes rest on the identical gene set and any
###     up-vs-down difference cannot be a compositional artefact.
###
### (b) MOTIF-BEARING cCREs ONLY, split by orientation.  Each of the four
###     (side x orientation) groups uses only the genes that have a cCRE of that
###     class on that side:
###       upstream convergent   975 genes     downstream convergent  459
###       upstream divergent    720           downstream divergent   408
###     These n are ~15x smaller than in (a) and differ between groups, so the
###     four correlations are less precise and not paired across sides.  They
###     measure strength within motif-bearing promoters, not presence.
###
### Output, in CTCF/other:
###   data/ctcf_ccre_flank_updown_cor_scatter.rda
###   plot/ctcf_ccre_flank_updown_cor_scatter.pdf
###

source("epigenetics_selection_updated/setup.R")
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(data.table)
  library(ggplot2)
  library(ggridges)
})

###
### 0. Parameters
###
OTHER    <- "epigenetics_selection_updated/CTCF/other"
DATA_DIR <- file.path(OTHER, "data")
PLOT_DIR <- file.path(OTHER, "plot")
# Must match the MOTIF_PVALUE used to build the flanking object.
MOTIF_PVALUE <- 1e-6
PTAG     <- sprintf("%.0e", MOTIF_PVALUE)  # must match the builder
GR_RDS   <- file.path(DATA_DIR, sprintf("ctcf_ccre_tss_flanking_granges_p%s.rds", PTAG))
META     <- file.path(DATA_DIR, "human_ctcf_core_collection_zscores",
                      "ctcf-biosamples-metadata-core-collection-columns.txt")
### Constraint metric the z-scores are correlated against.
### "loeuf" -- gnomAD v4.1.1, all 15,716 genes.
### "shet"  -- log10(s_het), Sunyaev 2026, missing for 340 genes.
### The sign FLIPS between them (they correlate -0.83 on the log scale), so the
### ridge x-limits and breaks are set per metric rather than shared.
### LOEUF output names are deliberately left UNTAGGED so that
### ctcf_motif_strata_threshold_boxplot.R, which reads them by name, keeps working.
METRIC   <- "shet"
MTAG     <- if (METRIC == "loeuf") "" else paste0("_", METRIC)
SHET_RDA <- "epigenetics_selection_updated/shet_vs_loeuf.rda"

STEM     <- sprintf("ctcf_ccre_flank_updown_cor_scatter_p%s%s", PTAG, MTAG)
OUT_RDA  <- file.path(DATA_DIR, paste0(STEM, ".rda"))
OUT_PDF  <- file.path(PLOT_DIR, paste0(STEM, ".pdf"))          # (a) up-vs-down scatter

# (b) spans all three motif thresholds, so it carries no threshold tag and is
# built from the PERMISSIVE object: at p < 1e-4 every motif we might want is
# already annotated, and stricter tiers are recovered by cutting motif_score.
# That works because score is a strictly monotone function of the FIMO p-value
# for a fixed PWM, so the highest-scoring motif in a cCRE is also its most
# significant -- the cutoffs below are computed from the catalogue, not guessed.
RIDGE_GR    <- file.path(DATA_DIR, "ctcf_ccre_tss_flanking_granges_p1e-04.rds")
OUT_PDF_B   <- file.path(PLOT_DIR, sprintf("ctcf_ccre_flank_motif_ridges%s.pdf", MTAG))
# (c) same ridges with convergent and divergent POOLED -- side only
OUT_PDF_C   <- file.path(PLOT_DIR, sprintf("ctcf_ccre_flank_motif_ridges_byside%s.pdf", MTAG))
# Spearman counterparts of the two above
OUT_PDF_BS  <- file.path(PLOT_DIR, sprintf("ctcf_ccre_flank_motif_ridges_spearman%s.pdf", MTAG))
OUT_PDF_CS  <- file.path(PLOT_DIR, sprintf("ctcf_ccre_flank_motif_ridges_byside_spearman%s.pdf", MTAG))
MOTIF_AH_ID <- "AH104729"
RIDGE_P     <- c(1e-4, 1e-5, 1e-6)
### Full rendered density support per metric (wider than the raw data range,
### since the ridges smooth past the extremes).  Verified at runtime below.
MSPEC <- switch(METRIC,
  loeuf = list(xlim = c(-0.25, 0.42), breaks = c(-0.15, 0, 0.15, 0.3),
               lab = "Pearson r with LOEUF",
               sticks = c(-0.2, -0.1, 0, 0.1)),        # plot (a) axis ticks
  shet  = list(xlim = c(-0.44, 0.28), breaks = c(-0.3, -0.15, 0, 0.15),
               lab = expression("Pearson r with " * log[10] * "(" * s[het] * ")"),
               sticks = c(-0.1, 0, 0.1, 0.2)),         # plot (a) axis ticks
  stop("METRIC must be 'loeuf' or 'shet'"))
RIDGE_XLIM  <- MSPEC$xlim

SENTINEL <- -10
stopifnot(file.exists(GR_RDS), file.exists(META))
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)
###

###
### 1. Load and split by gene
###
if (METRIC == "shet") {
  e <- new.env(); load(SHET_RDA, envir = e)
  stopifnot(identical(names(e$shet_by_tx), names(proms)))
  cvec <- log10(as.numeric(e$shet_by_tx))   # s_het is severely right-skewed
} else {
  cvec <- proms$loeuf
}
names(cvec) <- names(proms)
have <- !is.na(cvec)
cat(sprintf("metric: %s | genes with a value: %d of %d\n",
            METRIC, sum(have), length(proms)))
proms <- proms[have]; cvec <- cvec[have]

gr <- readRDS(GR_RDS)
# drop elements of genes with no metric, so every gene reaching a correlation
# has one and the stopifnot below stays meaningful
gr <- gr[gr$tx_id %in% names(cvec)]
meta <- fread(META, header = FALSE, sep = "\t", showProgress = FALSE)
bios_names <- colnames(gr$z)
n_bio <- length(bios_names)
stopifnot(n_bio == nrow(meta), !anyDuplicated(bios_names))

grl <- split(gr, gr$tx_id)
n_gene <- length(grl)
gene_ids <- names(grl)
loeuf <- cvec[match(gene_ids, names(cvec))]   # the constraint vector throughout
stopifnot(!anyNA(loeuf))
cat("ranges:", format(length(gr), big.mark = ","),
    "| genes after split():", format(n_gene, big.mark = ","),
    "| biosamples:", n_bio, "\n")
###

###
### 2. Per-gene mean z, for each of the six element sets
###
###    Six gene x biosample matrices.  NA means "this gene has no cCRE of that
###    class, or none of them is measured in that biosample" -- the two are kept
###    indistinguishable here because both make the gene uninformative for that
###    correlation, and the gene sets are fixed structurally below.
###
SETS <- c("up", "down", "up_conv", "up_div", "down_conv", "down_div")
M <- setNames(lapply(SETS, function(s)
  matrix(NA_real_, n_gene, n_bio, dimnames = list(gene_ids, bios_names))), SETS)

# structural membership: does the gene have >=1 cCRE of this class at all?
has <- setNames(lapply(SETS, function(s) logical(n_gene)), SETS)

for (i in seq_len(n_gene)) {
  g  <- grl[[i]]
  zz <- g$z
  zz[zz == SENTINEL] <- NA_real_          # mask before any averaging
  isup <- g$side == "upstream"
  mo   <- g$has_motif
  cv   <- !is.na(g$orientation) & g$orientation == "convergent"
  dv   <- !is.na(g$orientation) & g$orientation == "divergent"

  sel <- list(up = isup, down = !isup,
              up_conv = isup & mo & cv, up_div = isup & mo & dv,
              down_conv = !isup & mo & cv, down_div = !isup & mo & dv)
  for (s in SETS) {
    k <- sel[[s]]
    has[[s]][i] <- any(k)
    if (any(k)) {
      v <- colMeans(zz[k, , drop = FALSE], na.rm = TRUE)
      v[is.nan(v)] <- NA_real_            # all-sentinel in that biosample
      M[[s]][i, ] <- v
    }
  }
  if (i %% 5000 == 0) cat("  gene", i, "/", n_gene, "\n")
}

cat("\ngenes per element set:\n")
print(vapply(has, sum, integer(1)))
###

###
### 3. Correlations, one per biosample per set
###
###    (a) both sides on the SAME genes; (b) each motif group on its own genes.
###
both_genes <- has$up & has$down
cat("\n(a) genes with cCREs on both sides:", sum(both_genes), "\n")

corSet <- function(mat, keep) {
  # keep: structural gene set; within it, drop per-biosample NAs
  data.table(rbindlist(lapply(seq_len(n_bio), function(b) {
    v <- mat[keep, b]; l <- loeuf[keep]
    ok <- !is.na(v)
    data.table(biosample = bios_names[b], organ = meta$V9[b], n_genes = sum(ok),
               r_pearson  = if (sum(ok) > 2L && sd(v[ok]) > 0) cor(v[ok], l[ok]) else NA_real_,
               r_spearman = if (sum(ok) > 2L && sd(v[ok]) > 0)
                              cor(rank(v[ok]), rank(l[ok])) else NA_real_)
  })))
}

res <- rbindlist(list(
  cbind(set = "up",        corSet(M$up,        both_genes)),
  cbind(set = "down",      corSet(M$down,      both_genes)),
  cbind(set = "up_conv",   corSet(M$up_conv,   has$up_conv)),
  cbind(set = "up_div",    corSet(M$up_div,    has$up_div)),
  cbind(set = "down_conv", corSet(M$down_conv, has$down_conv)),
  cbind(set = "down_div",  corSet(M$down_div,  has$down_div))))
res[, set := factor(set, levels = SETS)]

cat("\n--- median across", n_bio, "biosamples ---\n")
print(res[, .(median_n = median(n_genes),
              median_pearson  = round(median(r_pearson,  na.rm = TRUE), 4),
              median_spearman = round(median(r_spearman, na.rm = TRUE), 4),
              n_neg_pearson   = sum(r_pearson < 0, na.rm = TRUE)), by = set],
      row.names = FALSE)

wide <- dcast(res, biosample + organ ~ set, value.var = "r_pearson")
cat("\npaired up-vs-down (Pearson), across biosamples:\n")
cat(sprintf("  all cCREs   : down - up = %+.4f (median) | %d/%d biosamples with down < up | p = %s\n",
    median(wide$down - wide$up), sum(wide$down < wide$up), n_bio,
    format.pval(wilcox.test(wide$down, wide$up, paired = TRUE)$p.value, digits = 3)))
cat(sprintf("  convergent  : down - up = %+.4f\n", median(wide$down_conv - wide$up_conv, na.rm = TRUE)))
cat(sprintf("  divergent   : down - up = %+.4f\n", median(wide$down_div  - wide$up_div,  na.rm = TRUE)))
cat(sprintf("  upstream  , conv - div = %+.4f\n", median(wide$up_conv   - wide$up_div,   na.rm = TRUE)))
cat(sprintf("  downstream, conv - div = %+.4f\n", median(wide$down_conv - wide$down_div, na.rm = TRUE)))
###

###
### 4. Plot (a): upstream vs downstream, one point per biosample
###
###    House style, matching r2_scatterplots.R (the R^2 with/without expression
###    panels): pch 19, rgb(0.2, 0.4, 0.8, 0.5), cex 0.8, dashed y = x.
###
openDev <- function(file, width, height, pointsize = 8) {
  if (capabilities("aqua"))
    quartz(file = file, width = width, height = height, pointsize = pointsize, type = "pdf")
  else pdf(file = file, width = width, height = height, pointsize = pointsize)
}

openDev(OUT_PDF, width = 2.2, height = 2.2, pointsize = 8)
par(bty = "l", mar = c(3.4, 3.4, 1.4, 0.8), mgp = c(2.1, 0.7, 0))
lim <- range(c(wide$up, wide$down), na.rm = TRUE)
plot(wide$up, wide$down, xlim = lim, ylim = lim,
     pch = 19, col = rgb(0.2, 0.4, 0.8, 0.5), cex = 0.8,
     xlab = "r (upstream)", ylab = "r (downstream)",
     main = "", font.main = 1, bty = "l", xaxt = 'n', yaxt = 'n')
abline(0, 1, lty = "dashed", col = "black")
abline(v = 0, lty = "dashed", col = rgb(0,0,0,0.4))
## Same ticks on both axes so y = x reads at 45 degrees.  Metric-driven: the
## sign flips between LOEUF and s_het, so a shared set would be wrong for one.
stopifnot(all(MSPEC$sticks >= lim[1] & MSPEC$sticks <= lim[2]))   # none clipped
axis(1, at = MSPEC$sticks, labels = MSPEC$sticks)
axis(2, at = MSPEC$sticks, labels = MSPEC$sticks)
dev.off()
###

###
### 5. Plot (b): ridges by position x orientation x motif strength
###
###    STRENGTH TIERS ARE NESTED (p < 1e-4 contains p < 1e-5 contains p < 1e-6),
###    matching ctcf_motif_strata_threshold_boxplot.R so the two figures are
###    directly comparable.  The consequence is that the three ridges within a
###    facet are NOT independent samples -- the strict one is a subset of the
###    permissive one -- so a shift across tiers confounds motif strength with
###    the shrinking gene count.  Disjoint bins (1e-4..1e-5, 1e-5..1e-6, <1e-6)
###    would separate those two; say so and this becomes a one-line change.
###
###    Gene counts are printed on each ridge because they fall by ~an order of
###    magnitude across tiers, and a ridge over 58 genes is not comparable to one
###    over 3,530 however similar the two densities look.
###
g4 <- readRDS(RIDGE_GR)
g4 <- g4[g4$tx_id %in% names(cvec)]
mo <- ah[[MOTIF_AH_ID]]
stopifnot(max(mo$pvalue) < 1e-4, !is.unsorted(mo$pvalue[order(-mo$score)]))
CUTS <- vapply(RIDGE_P, function(p) min(mo$score[mo$pvalue < p]), numeric(1))
TIERS <- sprintf("p < %s", format(RIDGE_P, scientific = TRUE))
cat("\nmotif_score cutoffs implied by each p-value tier:\n")
for (i in seq_along(CUTS)) cat(sprintf("  %-10s score >= %.3f\n", TIERS[i], CUTS[i]))

grl4     <- split(g4, g4$tx_id)
n_gene4  <- length(grl4)
loeuf4   <- cvec[match(names(grl4), names(cvec))]
stopifnot(!anyNA(loeuf4))
### Six sets, not four: the last two POOL convergent and divergent so the
### ridges can be drawn by side alone.  Pooling is NOT the sum of the two
### orientation sets -- a gene with motifs of both orientations on one side
### contributes one averaged value here but appears in both split sets -- so it
### has to be computed, not derived.  Done in the same pass to avoid a fourth
### traversal of 15k genes.
RSETS <- c("upstream TSS-convergent motifs", "upstream TSS-divergent motifs",
           "downstream TSS-convergent motifs", "downstream TSS-divergent motifs",
           "upstream motifs (both orientations)",
           "downstream motifs (both orientations)")
RSETS_SPLIT  <- RSETS[1:4]
RSETS_POOLED <- RSETS[5:6]

ridge <- rbindlist(lapply(seq_along(CUTS), function(ti) {
  cut_i <- CUTS[ti]
  Mt <- setNames(lapply(RSETS, function(s)
    matrix(NA_real_, n_gene4, n_bio)), RSETS)
  hasT <- setNames(lapply(RSETS, function(s) logical(n_gene4)), RSETS)
  for (i in seq_len(n_gene4)) {
    g  <- grl4[[i]]
    zz <- g$z; zz[zz == SENTINEL] <- NA_real_
    isup <- g$side == "upstream"
    # the gene's best motif also passes the stricter cut iff its score does
    mo_i <- g$has_motif & g$motif_score >= cut_i
    cv <- !is.na(g$orientation) & g$orientation == "convergent"
    dv <- !is.na(g$orientation) & g$orientation == "divergent"
    sel <- list(isup & mo_i & cv, isup & mo_i & dv,
                !isup & mo_i & cv, !isup & mo_i & dv,
                isup & mo_i, !isup & mo_i)          # pooled over orientation
    for (s in seq_along(RSETS)) {
      k <- sel[[s]]
      if (any(k)) {
        hasT[[s]][i] <- TRUE
        v <- colMeans(zz[k, , drop = FALSE], na.rm = TRUE)
        v[is.nan(v)] <- NA_real_
        Mt[[s]][i, ] <- v
      }
    }
  }
  rbindlist(lapply(RSETS, function(s) {
    keep <- hasT[[s]]
    nu <- integer(n_bio)
    ## Pearson and Spearman from one pass.  SPEARMAN IS INVARIANT TO THE log10
    ## TRANSFORM of s_het -- rank(log10(x)) == rank(x) for x > 0 -- so the
    ## Spearman figures are identical whether or not s_het is logged, and do not
    ## depend on that modelling choice the way the Pearson ones do.
    rr <- vapply(seq_len(n_bio), function(b) {
      v <- Mt[[s]][keep, b]; l <- loeuf4[keep]; ok <- !is.na(v)
      nu[b] <<- sum(ok)
      if (sum(ok) > 2L && sd(v[ok]) > 0)
        c(cor(v[ok], l[ok]), cor(rank(v[ok]), rank(l[ok]))) else c(NA_real_, NA_real_)
    }, numeric(2))
    # median genes actually entering a correlation, not the structural set --
    # matches ctcf_motif_strata_threshold_boxplot.R so the two figures agree
    data.table(stratum = s, tier = TIERS[ti], n_genes = as.integer(round(median(nu))),
               r = rr[1, ], rho = rr[2, ])
  }))
}))
ridge[, stratum := factor(stratum, levels = RSETS)]
ridge[, tier    := factor(tier, levels = rev(TIERS))]   # strictest at the top

cat("\nridge summary (median r, gene count):\n")
print(dcast(ridge[, .(v = sprintf("%+.3f (n=%d)", median(r, na.rm = TRUE), n_genes[1])),
                  by = .(stratum, tier)], stratum ~ tier, value.var = "v"),
      row.names = FALSE)

lab <- unique(ridge[, .(stratum, tier, n_genes)])

## One builder, two figures: (b) the four side x orientation strata, (c) the
## two pooled-over-orientation strata.  Same scales and theme so they can be
## read against each other.
ridgeFig <- function(sets, vcol = "r", xlab = MSPEC$lab, brk = MSPEC$breaks,
                     xlim = RIDGE_XLIM) {
  dd <- ridge[stratum %in% sets]
  ll <- lab[stratum %in% sets]
  dd[, .val := get(vcol)]
  ggplot(dd, aes(x = .val, y = tier, fill = tier)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_density_ridges(scale = 1.35, rel_min_height = 0.01, alpha = 0.75,
                      linewidth = 0.25, colour = "grey25") +
  geom_text(data = ll, aes(x = Inf, y = tier, label = paste0("n=", n_genes)),
            inherit.aes = FALSE, hjust = 1.08, vjust = -0.9, size = 2.1, colour = "grey35") +
  facet_wrap(~ stratum, ncol = 1, strip.position = "top") +
  scale_fill_manual(values = c("#9ecae1", "#4292c6", "#08519c"), guide = "none") +
  scale_x_continuous(breaks = brk) +
  # -0.25 to 0.42 is the full rendered support of the kernel densities, which is
  # wider than the raw data range (-0.202 to 0.367) because the ridges smooth
  # past the extremes.  Nothing is clipped at these limits.  coord_cartesian
  # rather than scale limits so that, if the range is ever tightened again, the
  # densities stay estimated on all 170 values and only the VIEW changes --
  # scale_x_continuous(limits=) would drop points before estimation and redraw
  # different curves.  The check below reports anything falling outside.
  coord_cartesian(xlim = xlim) +
  labs(x = xlab, y = NULL) +
  theme_ridges(font_size = 8, grid = FALSE, center_axis_labels = TRUE) +
  theme(strip.text = element_text(size = 8, face = "bold", hjust = 0),
        axis.text.y = element_text(size = 7),
        axis.text.x = element_text(size = 7),
        panel.spacing = unit(4, "pt"),
        plot.margin = margin(4, 8, 4, 4))
}
pB <- ridgeFig(RSETS_SPLIT)
pC <- ridgeFig(RSETS_POOLED)

## Spearman limits are derived from the data rather than hard-coded: rho has a
## different spread from r, and reusing the Pearson window would clip it.
sl   <- range(ridge$rho, na.rm = TRUE)
sl   <- sl + c(-1, 1) * 0.14 * diff(sl)            # room for the kernel tails
sbrk <- pretty(range(ridge$rho, na.rm = TRUE), n = 4)
SLAB <- if (METRIC == "loeuf") "Spearman rho with LOEUF" else
          expression("Spearman " * rho * " with " * s[het])
pBs <- ridgeFig(RSETS_SPLIT,  "rho", SLAB, sbrk, sl)
pCs <- ridgeFig(RSETS_POOLED, "rho", SLAB, sbrk, sl)

cat("\nridge summary, Spearman (median rho, gene count):\n")
print(dcast(ridge[, .(v = sprintf("%+.3f (n=%d)", median(rho, na.rm = TRUE), n_genes[1])),
                  by = .(stratum, tier)], stratum ~ tier, value.var = "v"),
      row.names = FALSE)

## Check the RENDERED density support, not the raw values: geom_density_ridges
## smooths past the extremes, so a range that contains every data point can
## still clip the drawn curve.  Layer 1 is the geom_vline, not the ridges --
## pick the layer with the most rows rather than assuming an index.
supportOf <- function(pp) {
  bl <- ggplot_build(pp)$data
  range(bl[[which.max(vapply(bl, nrow, integer(1)))]]$x)
}
FIGS <- list(list(p = pB,  f = OUT_PDF_B,  h = 6.2, lim = RIDGE_XLIM, nm = "b  Pearson, split"),
             list(p = pC,  f = OUT_PDF_C,  h = 3.3, lim = RIDGE_XLIM, nm = "c  Pearson, by side"),
             list(p = pBs, f = OUT_PDF_BS, h = 6.2, lim = sl,         nm = "b' Spearman, split"),
             list(p = pCs, f = OUT_PDF_CS, h = 3.3, lim = sl,         nm = "c' Spearman, by side"))
for (fg in FIGS) {
  supp <- supportOf(fg$p)
  ok <- supp[1] >= fg$lim[1] && supp[2] <= fg$lim[2]
  cat(sprintf("%-22s support %.4f to %.4f | view [%.3f, %.3f] -> %s\n",
              fg$nm, supp[1], supp[2], fg$lim[1], fg$lim[2],
              if (ok) "nothing clipped" else "CLIPPED"))
  if (!ok) warning(sprintf("ridge (%s) clips the drawn densities", fg$nm), call. = FALSE)
  openDev(fg$f, width = 4.4, height = fg$h, pointsize = 8)
  print(fg$p)
  dev.off()
  cat("Saved:", fg$f, "\n")
}
###

###
### 6. Save
###
save(res, wide, M, has, both_genes, gene_ids, loeuf, bios_names, ridge, file = OUT_RDA)
cat("Saved:", OUT_RDA, "\n")
###
