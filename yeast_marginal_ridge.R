###
### Marginal distribution of yeast CpG methylation by region type -- ridge version
###
### Same data as yeast_marginal_distributions.pdf, drawn as histogram ridges
### instead of overlaid densities. Histograms need no boundary correction: the
### density version had to reflect about 0 and 1 because methylation is bounded
### and piles against both ends.
###
###   promoters     -500..0 relative to the ATG
###   intergenic    neither gene body nor promoter (exhaustive tiling, not sampled)
###   gene bodies   ATG+500 to the gene end, tiled
###
### All 500 bp windows, all requiring >= 3 CpGs at >= 10x. Ridges are scaled to
### equal peak height, so the panel compares shape and location rather than n
### (which differs ~8-fold).
###
### TWO CAVEATS CARRIED OVER (see the overlap check in the session notes):
###   - 65.9% of promoter windows overlap a DIFFERENT gene's body, median 128 bp
###     of 500. Yeast is dense enough that upstream of an ATG is usually partly
###     inside the neighbour. This dilutes promoters toward gene bodies, so the
###     separation shown is an UNDERSTATEMENT. Intergenic overlaps neither (0%).
###   - The ATG..ATG+500 zone (3.15 Mb, 26% of the genome) is in no category,
###     and it is where the methylation trough is deepest.
###

suppressMessages({ library(ggplot2); library(ggridges) })

OUTDIR <- "epigenetics_selection_updated/yeast_methylation"
load(file.path(OUTDIR, "yeast_marginal_distributions.rda"))    # v

NBIN <- 90        # matches the finer resolution used in the other ridge figures

lv  <- c("promoter", "intergenic", "gene body")   # bottom -> top, least to most methylated
col <- c(promoter = "#b2182b", intergenic = "#525252", `gene body` = "#2166ac")

df <- do.call(rbind, lapply(lv, function(k) data.frame(group = k, value = v[[k]])))
df$group <- factor(df$group, levels = lv)

meds <- data.frame(group = factor(lv, levels = lv),
                   median = vapply(v[lv], median, numeric(1)),
                   n = vapply(v[lv], length, integer(1)))
ylabs <- sprintf("%s\nn = %d, med %.3f", lv, meds$n, meds$median)

p <- ggplot(df, aes(x = value, y = group, height = after_stat(ndensity),
                    fill = group, colour = group)) +
  stat_binline(bins = NBIN, boundary = 0, scale = 1.4,
               alpha = 0.55, linewidth = 0.25) +
  geom_segment(data = meds,
               aes(x = median, xend = median,
                   y = as.numeric(group), yend = as.numeric(group) + 0.6),
               inherit.aes = FALSE, colour = "grey20", linewidth = 0.4) +
  scale_fill_manual(values = col, guide = "none") +
  scale_colour_manual(values = col, guide = "none") +
  scale_y_discrete(labels = ylabs, expand = expansion(add = c(0.15, 1.5))) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = "mean CpG methylation (500 bp windows)", y = NULL) +
  theme_ridges(font_size = 8, grid = FALSE, center_axis_labels = TRUE) +
  theme(axis.text.y  = element_text(size = 6.5, vjust = 0),
        axis.title.x = element_text(size = 8),
        plot.margin  = margin(4, 8, 4, 4))

quartz(file = file.path(OUTDIR, "yeast_marginal_ridge.pdf"),
       width = 3.4, height = 2.6, pointsize = 8, type = "pdf")
print(p); dev.off()

for (k in lv)
  cat(sprintf("%-11s n = %5d  mean %.4f  median %.4f  IQR %.3f-%.3f\n", k, length(v[[k]]),
              mean(v[[k]]), median(v[[k]]), quantile(v[[k]], .25), quantile(v[[k]], .75)))
cat("\nSaved: yeast_methylation/yeast_marginal_ridge.pdf\n")
