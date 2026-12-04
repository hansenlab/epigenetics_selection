###
### Two-panel summary: least-constrained genes against their own intergenic
### background, and the fraction of each attributable to that background.
###
###   a) ridges -- human bottom s_het + human intergenic (top pair)
###                yeast non-essential fitness > 0.9 + yeast intergenic (bottom pair)
###      X is log odds vs each species' intergenic average, so 0 = that species'
###      background and the two pairs are directly comparable.  The reference is
###      the PER-CpG mean over all intergenic CpGs (intergenic_cpg_reference.R):
###      yeast 0.3137 exactly, including sub-500 bp stretches that cannot host a
###      window; human 0.8331 over all 9.27 M intergenic CpGs.  Each CpG is
###      weighted equally and no minimum-CpG filter is applied, unlike the
###      earlier mean-of-window-means reference.
###
###   b) background fraction pi_bg from the fixed-component mixture
###      (mixtools::normalmixEM, component 1 pinned to the intergenic reference),
###      with bootstrap 95% CI.
###
### READ PANEL b WITH THE CAVEAT IN MIND.  pi_bg answers "what fraction is drawn
### from a distribution identical to intergenic".  A posterior-predictive check
### of the upper tail (see background_mixture.R) shows that model FITS in yeast
### -- predicted/observed 1.00, 0.97, 0.97, 0.89 across cuts -1 to +0.5 -- but is
### REFUTED in human, where it over-predicts progressively (0.93, 0.82, 0.62,
### 0.25).  Human's hypermethylated mode is real and well separated but sits
### ~0.3 log-odds BELOW intergenic, so it is not the background distribution.
### The human bar is therefore an upper bound on a population that is
### background-LIKE rather than background.
###

suppressMessages({
  library(ggplot2); library(ggridges); library(mixtools); library(patchwork)
})
set.seed(1)

DIR    <- "epigenetics_selection_updated"
OUTDIR <- file.path(DIR, "yeast_methylation")
EPS    <- 1e-3
lgt <- function(x) { x <- pmin(pmax(x, EPS), 1 - EPS); log(x / (1 - x)) }

## Yeast sample, as in yeast_meth_vs_essentiality.R.  The primary sample reads
## and writes unsuffixed filenames; any other sample reads its own _<accession>
## inputs and writes an _<accession> output.  The human side is sample-independent.
PRIMARY <- "ERR4292360"
SAMPLE  <- Sys.getenv("SAMPLE", PRIMARY)
SUF     <- if (SAMPLE == PRIMARY) "" else paste0("_", SAMPLE)

## Histogram resolution for panel a. 90 bins over [-9, 3] is a bin width of 0.13
## log-odds units; the smallest group (yeast intergenic, n = 1050) still averages
## ~12 observations per occupied bin.
NBIN <- 90

y <- new.env(); load(file.path(OUTDIR, sprintf("yeast_meth_vs_essentiality%s.rda", SUF)), envir = y)
h <- new.env(); load(file.path(OUTDIR, "human_meth_ridge.rda"), envir = h)

## ---- groups ----
ok <- !is.na(y$peak_meth)
m <- y$peak_meth[ok]; e <- y$ess_vec[ok]; s <- y$smf_vec[ok]
y_grp <- m[e == 0 & !is.na(s) & s > 0.9]
y_ref <- as.numeric(y$intergenic_meth)

load(file.path(DIR, "methylation_at_promoters_hg38.rda"))
load(file.path(DIR, "shet_vs_loeuf.rda"))
hm <- meth_matrix[["E003_WGBS_FractionalMethylation.bigwig"]]
hs <- as.numeric(shet_by_tx[rownames(meth_matrix)])
k <- !is.na(hm) & !is.na(hs); hm <- hm[k]; hs <- hs[k]
frac <- length(y_grp) / sum(e == 1 | !is.na(s))          # yeast proportion, matched
h_grp <- hm[hs <= quantile(hs, frac)]
h_ref <- as.numeric(h$vals$intergenic)

## log-odds against each species' own per-CpG intergenic average
load(file.path(OUTDIR, sprintf("intergenic_cpg_reference%s.rda", SUF)))   # ref_cpg_yeast / ref_cpg_human
loY <- function(v) lgt(v) - lgt(ref_cpg_yeast)
loH <- function(v) lgt(v) - lgt(ref_cpg_human)

lv <- c("y_ref", "y_grp", "h_ref", "h_grp")              # bottom -> top
lab <- c(y_ref = "yeast intergenic",
         y_grp = sprintf("yeast non-ess.\nfitness > 0.9 (%d)", length(y_grp)),
         h_ref = "human intergenic",
         h_grp = sprintf("human bottom %.0f%% s_het (%d)", 100 * frac, length(h_grp)))
col <- c(y_ref = "#525252", y_grp = "#b2182b",
         h_ref = "#525252", h_grp = "#2166ac")

df <- rbind(data.frame(g = "y_ref", v = loY(y_ref)),
            data.frame(g = "y_grp", v = loY(y_grp)),
            data.frame(g = "h_ref", v = loH(h_ref)),
            data.frame(g = "h_grp", v = loH(h_grp)))
df$g <- factor(df$g, levels = lv)

pa <- ggplot(df, aes(x = v, y = g, height = after_stat(ndensity),
                     fill = g, colour = g)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.35, colour = "grey45") +
  stat_binline(bins = NBIN, scale = 1.35, alpha = 0.55, linewidth = 0.25) +
  scale_fill_manual(values = col, guide = "none") +
  scale_colour_manual(values = col, guide = "none") +
  scale_y_discrete(labels = lab, expand = expansion(add = c(0.15, 1.55))) +
  scale_x_continuous(limits = c(-9, 3), breaks = seq(-8, 2, 2), expand = c(0, 0)) +
  labs(x = "log odds ratio vs intergenic average", y = NULL, title = "a") +
  theme_ridges(font_size = 8, grid = FALSE, center_axis_labels = TRUE) +
  theme(axis.text.y = element_text(size = 6.2, vjust = 0),
        axis.title.x = element_text(size = 8),
        plot.title = element_text(size = 10, face = "bold", hjust = 0))

## ---- panel b: fixed-background mixture weight ----
fitPi <- function(v, ref, ref_cpg, seed = 1) {
  if (!is.null(seed)) set.seed(seed)
  ## axis is anchored on the per-CpG reference; the background component still
  ## describes the distribution of intergenic WINDOW values, shifted onto it
  mu_ref <- lgt(ref_cpg); lr <- lgt(ref)
  bg_mu <- mean(lr) - mu_ref; bg_sd <- sd(lr)
  x <- lgt(v) - mu_ref
  f <- normalmixEM(x, k = 2, mean.constr = c(bg_mu, NA), sd.constr = c(bg_sd, NA),
                   lambda = c(0.2, 0.8), mu = c(bg_mu, mean(x) - 1),
                   sigma = c(bg_sd, sd(x)), epsilon = 1e-10, maxit = 5000)
  unname(f$lambda[1])
}
boot <- function(v, ref, ref_cpg, B = 200)
  replicate(B, tryCatch(fitPi(sample(v, length(v), TRUE), ref, ref_cpg, seed = NULL),
                        error = function(e) NA_real_))

cat(sprintf("yeast sample: %s\n", SAMPLE))
pi_y <- fitPi(y_grp, y_ref, ref_cpg_yeast); pi_h <- fitPi(h_grp, h_ref, ref_cpg_human)
by <- boot(y_grp, y_ref, ref_cpg_yeast);    bh <- boot(h_grp, h_ref, ref_cpg_human)
cat(sprintf("yeast pi_bg %.3f  95%% CI %.3f - %.3f\n", pi_y,
            quantile(by, .025, na.rm = TRUE), quantile(by, .975, na.rm = TRUE)))
cat(sprintf("human pi_bg %.3f  95%% CI %.3f - %.3f\n", pi_h,
            quantile(bh, .025, na.rm = TRUE), quantile(bh, .975, na.rm = TRUE)))
cat("(CIs printed but deliberately NOT drawn: they capture sampling noise only,\n")
cat(" and would imply a precision the human estimate does not have -- see the\n")
cat(" posterior-predictive check in background_mixture.R)\n")

bar <- data.frame(
  sp  = factor(c("yeast", "human"), levels = c("yeast", "human")),
  pi  = 100 * c(pi_y, pi_h),
  lo  = 100 * c(quantile(by, .025, na.rm = TRUE), quantile(bh, .025, na.rm = TRUE)),
  hi  = 100 * c(quantile(by, .975, na.rm = TRUE), quantile(bh, .975, na.rm = TRUE)))

pb <- ggplot(bar, aes(x = sp, y = pi, fill = sp)) +
  geom_col(width = 0.62, alpha = 0.8) +
  geom_text(aes(label = sprintf("%.1f%%", pi)), vjust = -0.6, size = 2.4) +
  scale_fill_manual(values = c(yeast = "#b2182b", human = "#2166ac"), guide = "none") +
  scale_y_continuous(limits = c(0, 40), expand = c(0, 0)) +
  labs(x = NULL, y = "% from intergenic background", title = "b") +
  theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 10, face = "bold", hjust = 0),
        axis.text = element_text(size = 7.5))

quartz(file = file.path(OUTDIR, sprintf("background_fraction_figure%s.pdf", SUF)),
       width = 6.4, height = 2.6, pointsize = 8, type = "pdf")
print(pa + pb + plot_layout(widths = c(3, 1)))
dev.off()
cat(sprintf("\nSaved: yeast_methylation/background_fraction_figure%s.pdf\n", SUF))
