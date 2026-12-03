source("epigenetics_selection_updated/setup.R")

###
### Supplementary figure (d), s_het version
###
### Germline methylation against gene constraint across six species, binned by
### log10(s_het) instead of LOEUF.  Two region sets, matching the LOEUF
### figures:
###   proximal promoters   (proms,          TSS +/- 500 bp)   red points
###   promoter boundaries  (proms_boundary, proms_no_bidir +/- 3 kb)  blue
###
### Layout follows the two printed PDFs rather than how
### supp_fig_d_germline_meth_constraint_bins.R writes them: the printed figures
### are 2 rows x 3 species with capitalised species names, one shared y label
### in the outer margin and x labels only on the bottom row.  That script still
### draws 1 row x 6 species with a y label per panel and ylim = c(0, 1).
###
### THE X AXIS REVERSES relative to the LOEUF figures.  Constrained genes have
### LOW LOEUF but HIGH s_het, so the rising methylation trend that ran left to
### right there runs right to left here: methylation is LOWEST at the
### constrained (high s_het) end.  That is the sign convention, not a
### discrepancy.
###
### log10 as everywhere else in this project - s_het spans 3e-5 to 11.4 with a
### median near 0.011, so on the raw scale ~90 of the 100 bins crush against
### the left edge.  No pseudocount; s_het has no zeros.
###
### The per-species methylation vectors are read from the cache written by
### supp_fig_d_germline_meth_constraint_bins.rda - the twelve BigWig imports
### are the slow part and are not repeated here.
###

SUPP_RDA <- "epigenetics_selection_updated/supp_figures/supp_fig_d_germline_meth_constraint_bins.rda"
SHET_RDA <- "epigenetics_selection_updated/shet_vs_loeuf.rda"
OUT_DIR  <- "epigenetics_selection_updated/supp_figures"

if (!file.exists(SUPP_RDA))
  stop("Missing ", SUPP_RDA,
       " - run supp_fig_d_germline_meth_constraint_bins.R first.")

###
### 1. Cached per-species methylation
###
###    prox_meth_list and bound_meth_list each hold one numeric vector per
###    species, positionally aligned to proms and proms_boundary respectively
###    as loaded from methylation_at_promoters_hg38.rda.
###
e <- new.env(); load(SUPP_RDA, envir = e)
prox_meth_list  <- e$prox_meth_list
bound_meth_list <- e$bound_meth_list

cat("Species cached:", paste(names(prox_meth_list), collapse = ", "), "\n")
###

###
### 2. log10(s_het), aligned to each region set
###
###    methylation_at_promoters_hg38.rda overwrites proms, so s_het is matched
###    by transcript name AFTER that load rather than relying on the setup.R
###    ordering surviving it.  proms_boundary is a different and smaller set
###    (bidirectional promoters are excluded), so it needs its own alignment -
###    the proximal vector cannot be reused.
###
load("epigenetics_selection_updated/methylation_at_promoters_hg38.rda")
# -> proms, proms_no_bidir, proms_boundary, meth_matrix, ...

s <- new.env(); load(SHET_RDA, envir = s)
log_shet_prox  <- log10(as.numeric(s$shet_by_tx[names(proms)]))
log_shet_bound <- log10(as.numeric(s$shet_by_tx[names(proms_boundary)]))

stopifnot(length(log_shet_prox)  == length(proms),
          length(log_shet_bound) == length(proms_boundary),
          all(lengths(prox_meth_list)  == length(proms)),
          all(lengths(bound_meth_list) == length(proms_boundary)))

cat("Proximal promoters:", length(proms),
    "| with s_het:", sum(!is.na(log_shet_prox)), "\n")
cat("Promoter boundaries:", length(proms_boundary),
    "| with s_het:", sum(!is.na(log_shet_bound)), "\n")
###

###
### 3. Bin by log10(s_het) and plot, one panel per species
###
###    makeBinnedData() averages within 100 equal-count bins.  Transcripts
###    without s_het are dropped first - the function screens NA signal but not
###    NA x, and an NA x would land a bin mean at NA.
###
###    Axes are shared across panels so the six species are read off the same
###    scale.  Both limits are data driven: the tick positions are the round
###    numbers wanted on the page, but the limit is the span of those ticks AND
###    the observed range, so a bin can never be clipped off the top the way a
###    hard ylim did (three species exceed 0.50 at the proximal promoter).
###
SPECIES_LABELS <- c(human = "Human", chimp = "Chimp", rhesus = "Rhesus",
                    mouse = "Mouse", rat = "Rat", dog = "Dog")

CEX_MAIN <- 1.4; CEX_LAB <- 1.2; CEX_AX <- 1.0
XTICKS   <- c(-3, -2, -1, 0)

plotBinnedBySpeciesShet <- function(meth_list, shet_vec, ylab_txt, pt_col,
                                    yticks, outfile) {
  ok <- !is.na(shet_vec)

  plot_df <- do.call(rbind, lapply(names(meth_list), function(sp)
    makeBinnedData(shet_vec[ok], meth_list[[sp]][ok], sp)))

  ylim_all <- range(c(yticks, plot_df$avg_signal),  na.rm = TRUE)
  xlim_all <- range(c(XTICKS, plot_df$avg_loeuf),   na.rm = TRUE)

  quartz(file = outfile, height = 3.8, width = 7.2, pointsize = 8, type = "pdf")
  par(mfrow = c(2, 3), bty = "l", oma = c(0, 3.0, 0, 0),
      mar = c(4, 3.4, 2.5, 1), mgp = c(2.4, 0.7, 0))

  sp_names <- names(meth_list)
  for (i in seq_along(sp_names)) {
    sp <- sp_names[i]
    d  <- plot_df[plot_df$tissue == sp, ]

    plot(d$avg_loeuf, d$avg_signal,
         pch = 19, col = pt_col, cex = 0.6,
         xlab = if (i > 3)
                  expression("mean " * log[10] * "(" * s[het] * ") in bin") else "",
         ylab = "",
         main = SPECIES_LABELS[[sp]], font.main = 1, cex.main = CEX_MAIN,
         cex.axis = CEX_AX, cex.lab = CEX_LAB,
         xlim = xlim_all, ylim = ylim_all, xaxt = "n", yaxt = "n")
    axis(1, at = XTICKS, cex.axis = CEX_AX)
    axis(2, at = yticks, labels = sprintf("%.1f", yticks), cex.axis = CEX_AX)
  }

  mtext(ylab_txt, side = 2, outer = TRUE, line = 0.2,
        cex = CEX_LAB * par("cex"))

  dev.off()
  cat("Saved:", outfile, "\n")
  plot_df
}

plot_df_prox_shet <- plotBinnedBySpeciesShet(
  prox_meth_list, log_shet_prox,
  "mean DNA methylation level\n(proximal promoter)",
  rgb(0.8, 0.2, 0.2, 0.6), c(0, 0.2, 0.4),
  file.path(OUT_DIR, "supp_fig_d_germline_meth_proximal_binned_shet.pdf"))

plot_df_bound_shet <- plotBinnedBySpeciesShet(
  bound_meth_list, log_shet_bound,
  "mean DNA methylation level\n(promoter boundary)",
  rgb(0.2, 0.4, 0.8, 0.6), c(0, 0.2, 0.4, 0.6),
  file.path(OUT_DIR, "supp_fig_d_germline_meth_boundary_binned_shet.pdf"))
###

###
### 4. Save
###
save(plot_df_prox_shet, plot_df_bound_shet, log_shet_prox, log_shet_bound,
     file = file.path(OUT_DIR, "supp_fig_d_germline_meth_shet_bins.rda"))
###
