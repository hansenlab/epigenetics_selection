source("epigenetics_selection_updated/setup.R")

###
### Is promoter methylation in neurons associated with a phenotype when the
### gene's expression is perturbed?
###
### Screens from CRISPRbrain (https://crisprbrain.org), glutamatergic neurons,
### survival, standard antioxidant-containing condition:
###
###   https://crisprbrain.org/simple-screen/?screen=Glutamatergic%20Neuron-Survival-CRISPRa
###
###   CRISPRa (overexpression) -> neuron_crispra_overexpression.csv
###   CRISPRi (knockdown), matched CRISPRi arm of the same series
###                            -> neuron_crispri.csv
###
###   Standard neuronal culture medium contains antioxidants (vitamin E and
###   its acetate, superoxide dismutase, catalase, glutathione), so this is the
###   default condition; the "No Antioxidants" variant is a separate, labelled
###   pair of screens and is not what is used here.
###
###   NB the exact query string above is unverified - CRISPRbrain renders
###   client-side, so screen names never appear in the served HTML.
###
### "Gene Score" combines effect size and significance; negative = perturbing
### the gene depletes cells, positive = enriches them.
###
###   CRISPRa negative hit -> forcing the gene on is detrimental
###   CRISPRi negative hit -> the gene is required for survival
###
### Promoter methylation comes from the Roadmap WGBS matrix built by
### dna_methylation_at_promoters_hg38.R, in a neuronal context.  Promoter
### methylation is strongly bimodal in E071 (78% below 0.2, 18% above 0.5,
### only 4% between), so genes are split at those cutoffs and the ambiguous
### middle is dropped.
###
### Both screens are analysed identically, and CRISPRi serves as a reference
### for reading CRISPRa.  A methylated promoter means the gene is already
### silent, so a CRISPRi knockdown should do nothing for straightforward
### biological reasons; the depletion of hits that produces in CRISPRi is the
### baseline against which the CRISPRa depletion should be judged.  Note this
### design cannot separate "CRISPRa fails to activate closed chromatin" from
### "these genes are irrelevant in neurons" - both predict fewer hits in both
### directions, and the screen tables carry no induction measurements.
###
### When reading the direction-of-effect test (section 5b): hits at methylated
### promoters sit systematically closer to the calling threshold (CRISPRi
### median |Gene Score| 4.8 vs 7.5, 92% below 10).  Since false positives are
### roughly symmetric in direction while true survival hits are negative-
### skewed, a group with few true depleting hits will show a higher proportion
### of positives for purely statistical reasons.
###

###
### 1. Parameters
###
CRISPRA_FILE <- path.expand("~/Downloads/neuron_crispra_overexpression.csv")
CRISPRI_FILE <- path.expand("~/Downloads/neuron_crispri.csv")

# Neuronal WGBS samples in meth_matrix: E053 cortex-derived neurospheres,
# E054 ganglion eminence neurospheres, E070 brain germinal matrix,
# E071 brain hippocampus middle.  E071 is primary (it is the "Brain" sample
# in the existing binned plots); the mean of all four is a sensitivity check.
NEURONAL_PRIMARY <- "E071_WGBS_FractionalMethylation.bigwig"
NEURONAL_ALL     <- c("E053_WGBS_FractionalMethylation.bigwig",
                      "E054_WGBS_FractionalMethylation.bigwig",
                      "E070_WGBS_FractionalMethylation.bigwig",
                      "E071_WGBS_FractionalMethylation.bigwig")

METH_HI <- 0.5    # methylated:     mean promoter methylation >= METH_HI
METH_LO <- 0.2    # hypomethylated: mean promoter methylation <  METH_LO
###

###
### 2. Helper: read a CRISPRbrain screen table
###
###    The Gene column is a markdown link, e.g. "[HNRNPAB](/gene/?gene=HNRNPAB)".
###    Genes may appear more than once (one row per targeted TSS); the entry
###    with the largest |Gene Score| is kept as that gene's phenotype.
###
readScreen <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  x$gene_symbol <- sub("^\\[([^]]+)\\].*$", "\\1", x[[1]])
  x <- x[order(-abs(x$`Gene Score`)), ]
  x <- x[!duplicated(x$gene_symbol), ]
  data.frame(
    gene_symbol = x$gene_symbol,
    gene_score  = x$`Gene Score`,
    phenotype   = x$Phenotype,
    p_value     = x$`P Value`,
    hit_class   = x$`Hit Class`,
    stringsAsFactors = FALSE
  )
}

crispra_df <- readScreen(CRISPRA_FILE)
crispri_df <- readScreen(CRISPRI_FILE)
###

###
### 3. Neuronal promoter methylation, aggregated to gene symbol
###
load("epigenetics_selection_updated/methylation_at_promoters_hg38.rda")

tx_to_symbol <- setNames(proms$gene_name, names(proms))

methBySymbol <- function(cols) {
  v   <- if (length(cols) == 1) meth_matrix[, cols]
         else rowMeans(meth_matrix[, cols, drop = FALSE], na.rm = TRUE)
  sym <- tx_to_symbol[rownames(meth_matrix)]
  ok  <- !is.na(sym) & !is.na(v)
  tapply(v[ok], sym[ok], mean)      # a few symbols map to >1 transcript
}

meth_primary  <- methBySymbol(NEURONAL_PRIMARY)
meth_allneuro <- methBySymbol(intersect(NEURONAL_ALL, colnames(meth_matrix)))
###

###
### 4. Helper: attach methylation and run the comparisons for one screen
###
analyseScreen <- function(screen_df) {
  d <- screen_df
  d$meth           <- unname(meth_primary[d$gene_symbol])
  d$meth_neuro_avg <- unname(meth_allneuro[d$gene_symbol])

  d$meth_group <- ifelse(d$meth >= METH_HI, "methylated",
                  ifelse(d$meth <  METH_LO, "hypomethylated", NA))
  d$meth_group <- factor(d$meth_group, levels = c("hypomethylated", "methylated"))

  hypo <- d$gene_score[which(d$meth_group == "hypomethylated")]
  meth <- d$gene_score[which(d$meth_group == "methylated")]

  # Gene Score distribution
  wt <- wilcox.test(meth, hypo)

  # Hit rates in each direction
  hit_tab <- table(meth_group = d$meth_group,
                   negative_hit = d$hit_class == "Negative Hit")
  pos_tab <- table(meth_group = d$meth_group,
                   positive_hit = d$hit_class == "Positive Hit")
  ft_neg <- if (all(dim(hit_tab) == c(2, 2))) fisher.test(hit_tab) else NULL
  ft_pos <- if (all(dim(pos_tab) == c(2, 2))) fisher.test(pos_tab) else NULL

  # Direction of effect among genes that responded at all.  This separates
  # "does the perturbation do anything" from "is what it does detrimental",
  # which the hit-rate tests above confound.
  resp <- d[!is.na(d$meth_group) & d$hit_class != "Non-Hit", ]
  dir_tab <- table(meth_group = droplevels(resp$meth_group),
                   direction  = resp$hit_class)
  ft_dir <- if (all(dim(dir_tab) == c(2, 2))) fisher.test(dir_tab) else NULL

  # How far above the calling threshold the hits in each group sit; a group
  # whose hits cluster at the threshold is more likely to be noise-dominated.
  abs_hi <- abs(resp$gene_score[resp$meth_group == "hypomethylated"])
  abs_me <- abs(resp$gene_score[resp$meth_group == "methylated"])
  wt_abs <- if (length(abs_me) > 0 && length(abs_hi) > 0)
              wilcox.test(abs_me, abs_hi) else NULL

  # Sensitivity: mean across all four neuronal samples
  grp_avg <- ifelse(d$meth_neuro_avg >= METH_HI, "methylated",
             ifelse(d$meth_neuro_avg <  METH_LO, "hypomethylated", NA))
  wt_avg <- wilcox.test(d$gene_score[which(grp_avg == "methylated")],
                        d$gene_score[which(grp_avg == "hypomethylated")])

  list(
    df           = d,
    wt           = wt,
    wt_avg       = wt_avg,
    hit_tab      = hit_tab,
    pos_tab      = pos_tab,
    dir_tab      = dir_tab,
    ft_neg       = ft_neg,
    ft_pos       = ft_pos,
    ft_dir       = ft_dir,
    wt_abs       = wt_abs,
    n_hypo       = length(hypo),
    n_meth       = length(meth),
    med_hypo     = median(hypo),
    med_meth     = median(meth),
    med_abs_hypo = if (length(abs_hi) > 0) median(abs_hi) else NA_real_,
    med_abs_meth = if (length(abs_me) > 0) median(abs_me) else NA_real_
  )
}

res_crispra <- analyseScreen(crispra_df)
res_crispri <- analyseScreen(crispri_df)
###

###
### 5. Combined summary table
###
summariseScreen <- function(r, screen) {
  data.frame(
    screen               = screen,
    n_hypomethylated     = r$n_hypo,
    n_methylated         = r$n_meth,
    median_hypo          = r$med_hypo,
    median_meth          = r$med_meth,
    p_genescore          = r$wt$p.value,
    p_genescore_neuroavg = r$wt_avg$p.value,
    pct_neg_hypo         = 100 * r$hit_tab["hypomethylated", "TRUE"] /
                                  sum(r$hit_tab["hypomethylated", ]),
    pct_neg_meth         = 100 * r$hit_tab["methylated", "TRUE"] /
                                  sum(r$hit_tab["methylated", ]),
    pct_pos_hypo         = 100 * r$pos_tab["hypomethylated", "TRUE"] /
                                  sum(r$pos_tab["hypomethylated", ]),
    pct_pos_meth         = 100 * r$pos_tab["methylated", "TRUE"] /
                                  sum(r$pos_tab["methylated", ]),
    or_neg               = if (!is.null(r$ft_neg)) unname(r$ft_neg$estimate) else NA,
    p_neg                = if (!is.null(r$ft_neg)) r$ft_neg$p.value else NA,
    or_pos               = if (!is.null(r$ft_pos)) unname(r$ft_pos$estimate) else NA,
    p_pos                = if (!is.null(r$ft_pos)) r$ft_pos$p.value else NA,
    or_direction         = if (!is.null(r$ft_dir)) unname(r$ft_dir$estimate) else NA,
    p_direction          = if (!is.null(r$ft_dir)) r$ft_dir$p.value else NA,
    med_abs_hypo         = r$med_abs_hypo,
    med_abs_meth         = r$med_abs_meth,
    p_abs                = if (!is.null(r$wt_abs)) r$wt_abs$p.value else NA,
    row.names            = NULL,
    stringsAsFactors     = FALSE
  )
}

screen_summary <- rbind(summariseScreen(res_crispra, "CRISPRa"),
                        summariseScreen(res_crispri, "CRISPRi"))
###

###
### 6. Plots: one row per screen
###
# Boxes share one colour: the axis labels say which group is which, so colour
# carries no extra information here.
box_col  <- "skyblue"
dir_cols <- c(depleting = "darkred", enriching = "orange")

quartz(file = "epigenetics_selection_updated/crispr_gene_score_by_promoter_meth.pdf",
       height = 5.0, width = 4.4, pointsize = 8, type = "pdf")
par(mfrow = c(2, 2), bty = "l", mar = c(4, 4, 2.5, 1))

for (s in list(list(r = res_crispra, nm = "CRISPRa"),
               list(r = res_crispri, nm = "CRISPRi"))) {
  r <- s$r

  boxplot(gene_score ~ meth_group,
          data    = r$df[!is.na(r$df$meth_group), ],
          col     = box_col,
          outline = FALSE,
          ylab    = "Gene Score",
          xlab    = "Neuronal promoter",
          main    = sprintf("%s\np = %.3g", s$nm, r$wt$p.value),
          font.main = 1, cex.main = 0.7,
          cex.axis = 0.6, cex.lab = 0.75)
  abline(h = 0, lty = "dashed", col = "grey40", lwd = 0.8)

  rates <- rbind(
    depleting = 100 * r$hit_tab[, "TRUE"] / rowSums(r$hit_tab),
    enriching = 100 * r$pos_tab[, "TRUE"] / rowSums(r$pos_tab))

  barplot(rates, beside = TRUE,
          col       = dir_cols,
          ylab      = "% of significant hits",
          xlab      = "Neuronal promoter",
          main      = "",
          cex.axis  = 0.6, cex.lab = 0.75, cex.names = 0.6)
  legend("topright",
         legend = c("negative hit (target sgRNA depleted)",
                    "positive hit (target sgRNA enriched)"),
         fill = dir_cols, bty = "n", cex = 0.55)
}

dev.off()
###

###
### 7. Save
###
crispra_analysis_df <- res_crispra$df
crispri_analysis_df <- res_crispri$df

save(crispra_analysis_df, crispri_analysis_df,
     res_crispra, res_crispri, screen_summary,
     file = "epigenetics_selection_updated/crispra_neuron_promoter_methylation.rda")
###
