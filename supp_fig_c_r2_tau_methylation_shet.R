source("epigenetics_selection_updated/setup.R")

###
### Supplementary figure (c), s_het version
###
### Variance in promoter methylation explained by expression specificity (Tau)
### alone versus Tau + log10(s_het), for proximal promoter and promoter
### boundary methylation.  Same layout, type sizes and Tau definitions as
### supp_fig_c_r2_tau_methylation.R; only the constraint measure changes.
###
### Tau asks whether the constraint association survives controlling for how
### tissue-restricted a gene is, rather than for how highly it is expressed:
### constrained genes are typically broadly expressed, so tissue specificity is
### the more targeted covariate of the two.
###
### computeR2comparison(signal, expr, loeuf) fits signal ~ expr and
### signal ~ expr + loeuf.  Its third slot is generic, so passing Tau in the
### expr slot and log10(s_het) in the loeuf slot gives R^2(Tau) and
### R^2(Tau + log10 s_het).
###
### s_het is log transformed, as everywhere else in this project: it spans
### 3e-5 to 11.4 with a median near 0.011, so on the raw scale a handful of
### extreme genes dominate the fit.  No pseudocount - s_het has no zeros.
###
### THE SIGN OF THE ASSOCIATION IS OPPOSITE to the LOEUF version (constrained
### genes have HIGH s_het but LOW LOEUF), but R^2 is sign free, so the panels
### are directly comparable with supp_fig_c_r2_tau_methylation.pdf.
###
### Tau is pre-computed (expression_properties_df_gene_level.rda) and gene
### level, mapped to transcripts through proms$gene_id.
###

TAU_FILE <- path.expand("~/Desktop/expression_properties_df_gene_level.rda")
SHET_RDA <- "epigenetics_selection_updated/shet_vs_loeuf.rda"

###
### 1. Tau per transcript
###
load(TAU_FILE)   # expr_properties_df: gene-level, rownames = Ensembl gene IDs

tau_by_gene <- setNames(expr_properties_df$tissue_specificity,
                        rownames(expr_properties_df))
tau_by_tx   <- setNames(tau_by_gene[proms$gene_id], names(proms))

cat("Transcripts with Tau:", sum(!is.na(tau_by_tx)), "of", length(proms), "\n")
###

###
### 1b. The two alternative Tau definitions
###
###     Roadmap Tau (57 epigenomes) and dGTEx Tau (36 developmental tissues)
###     are computed in supp_fig_g_loeuf_vs_tau_definitions.R and reused here -
###     the dGTEx version in particular requires reading a 75738 x 332 TPM
###     matrix, which is not worth repeating.  All three vectors are keyed by
###     transcript ID.
###
TAU_DEFS_RDA <- "epigenetics_selection_updated/supp_figures/supp_fig_g_loeuf_vs_tau_definitions.rda"

if (!file.exists(TAU_DEFS_RDA))
  stop("Missing ", TAU_DEFS_RDA,
       " - run supp_fig_g_loeuf_vs_tau_definitions.R first.")

g <- new.env(); load(TAU_DEFS_RDA, envir = g)

tau_defs <- list(
  "Tau: GTEx v7"  = tau_by_tx,
  "Tau: Roadmap"  = g$tau_roadmap[names(proms)],
  "Tau: dGTEx"    = g$tau_dgtex[names(proms)]
)
tau_defs <- lapply(tau_defs, function(x) setNames(as.numeric(x), names(proms)))

for (nm in names(tau_defs))
  cat(sprintf("  %-16s %5d transcripts with Tau\n",
              nm, sum(!is.na(tau_defs[[nm]]))))
###

###
### 1c. log10(s_het) per transcript
###
###     Unlike LOEUF, s_het is not carried as a column on the methylation
###     matrices, so it is loaded separately and aligned by transcript name.
###
e <- new.env(); load(SHET_RDA, envir = e)
stopifnot(identical(names(e$shet_by_tx), names(proms)))
log_shet_by_tx <- setNames(log10(as.numeric(e$shet_by_tx)), names(proms))

cat("Transcripts with s_het:", sum(!is.na(log_shet_by_tx)), "of", length(proms), "\n")
###

###
### 2. Load the two methylation matrices
###
load("epigenetics_selection_updated/methylation_at_promoters_hg38.rda")   # meth_matrix
load("epigenetics_selection_updated/boundary_meth_at_promoters_hg38.rda") # boundary_meth_hypo
###

###
### 3. R^2 per sample: methylation ~ Tau  vs  ~ Tau + log10(s_het)
###
r2TauForMatrix <- function(mat, tau_vec) {
  signal_cols <- setdiff(colnames(mat), c("loeuf", "lof_exp"))
  eids        <- extractEID(signal_cols)
  keep        <- which(eids %in% rna_eids)

  shared_tx <- Reduce(intersect, list(
    rownames(mat),
    names(tau_vec)[!is.na(tau_vec)],
    names(log_shet_by_tx)[!is.na(log_shet_by_tx)]))

  res <- lapply(keep, function(i) {
    computeR2comparison(
      signal_vec = mat[shared_tx, signal_cols[i]],
      expr_vec   = tau_vec[shared_tx],
      loeuf_vec  = log_shet_by_tx[shared_tx])
  })

  data.frame(
    sample      = signal_cols[keep],
    eid         = eids[keep],
    r2_tau      = sapply(res, `[[`, "r2_expr"),
    r2_tau_shet = sapply(res, `[[`, "r2_expr_loeuf"),
    delta_r2    = sapply(res, `[[`, "delta_r2"),
    n_tx        = length(shared_tx),
    stringsAsFactors = FALSE)
}

regions <- list(
  "Proximal promoter methylation" = meth_matrix,
  "Promoter boundary methylation" = boundary_meth_hypo)

# One result table per (Tau definition, region) pair
r2_tau_shet_results <- list()
for (tn in names(tau_defs))
  for (rn in names(regions))
    r2_tau_shet_results[[paste(tn, rn, sep = " | ")]] <-
      r2TauForMatrix(regions[[rn]], tau_defs[[tn]])

cat("\n=== delta R^2 from adding log10(s_het) ===\n")
for (k in names(r2_tau_shet_results)) {
  d <- r2_tau_shet_results[[k]]
  cat(sprintf("%-46s n=%2d tx=%5d  median delta=%.4f  improved %d/%d\n",
              k, nrow(d), d$n_tx[1], median(d$delta_r2),
              sum(d$delta_r2 > 0), nrow(d)))
}

r2_tau_shet_proximal <- r2_tau_shet_results[["Tau: GTEx v7 | Proximal promoter methylation"]]
r2_tau_shet_boundary <- r2_tau_shet_results[["Tau: GTEx v7 | Promoter boundary methylation"]]
###

###
### 4. Plot
###
###    Six panels: row 1 proximal promoter, row 2 promoter boundary, with the
###    three Tau definitions across each row so they are compared side by side
###    within a region.
###
###    Layout follows supp_fig_c_r2_tau_methylation.pdf AS PRINTED rather than
###    as that script writes it: the printed figure carries a banner naming the
###    region above each row (with a rule beneath it) and panel titles that are
###    just the Tau definition, and it labels the x axis only on the bottom row.
###    Each banner is its own thin layout cell spanning all three columns.
###
###    lab = c(4, 4, 7) keeps the tick labels sparse (3-4 per axis); the default
###    c(5, 5, 7) crowds them on these narrow panels.
###
quartz(file = "epigenetics_selection_updated/supp_figures/supp_fig_c_r2_tau_methylation_shet.pdf",
       height = 5.0, width = 7.2, pointsize = 8, type = "pdf")

layout(matrix(c(1, 1, 1,
                2, 3, 4,
                5, 5, 5,
                6, 7, 8), nrow = 4, byrow = TRUE),
       heights = c(0.22, 1, 0.22, 1.12))
par(bty = "l", lab = c(4, 4, 7))

drawBanner <- function(txt) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(0.5, 0.40, txt, cex = 1.6, font = 1)
  segments(0.0, 0.12, 1.0, 0.12, lwd = 0.75)
}

region_labels <- c("Proximal promoter methylation" = "Proximal promoter DNA methylation",
                   "Promoter boundary methylation" = "Promoter boundary DNA methylation")

for (rn in names(regions)) {
  drawBanner(region_labels[[rn]])

  bottom_row <- rn == names(regions)[length(regions)]
  par(mar = c(if (bottom_row) 5 else 3.0, 5.2, 2.6, 1))

  for (tn in names(tau_defs)) {
    d   <- r2_tau_shet_results[[paste(tn, rn, sep = " | ")]]
    x   <- d$r2_tau
    y   <- d$r2_tau_shet
    lim <- range(c(x, y), na.rm = TRUE)

    plot(x, y,
         pch = 19, col = rgb(0.2, 0.4, 0.8, 0.5), cex = 0.8,
         xlim = lim, ylim = lim,
         xlab = if (bottom_row) expression(R^2 ~ "(Tau only)") else "",
         ylab = expression(R^2 ~ "(Tau + " * log[10] * "(" * s[het] * "))"),
         main = tn,
         font.main = 1, cex.main = 1.4,
         cex.axis = 1.0, cex.lab = 1.4)
    abline(0, 1, lty = "dashed", col = "black")
  }
}

dev.off()
###

###
### 5. Save
###
save(tau_defs, r2_tau_shet_results, log_shet_by_tx,
     r2_tau_shet_proximal, r2_tau_shet_boundary,
     file = "epigenetics_selection_updated/supp_figures/supp_fig_c_r2_tau_methylation_shet.rda")
###
