###
### recount_meth_population_variation_shet.R
###
### s_het version of the recount methylation population-variation analysis:
### per-individual correlation between promoter methylation and constraint,
### across the recountmethylation 450k cohort.  Supplies panel C of
### fig1_panel_shet.pdf, which is currently omitted.
###
### THIS DOES NOT REPEAT THE EXPENSIVE STEP.  The HDF5 load and probe-to-
### transcript aggregation in recount_meth_population_variation.R already
### produced prom_matrix, saved at
###   /dcs04/hansen/data/recount_meth/prom_matrix_gnomad_v4.1.1.rda
### so this script only re-correlates that matrix against a different
### constraint vector.  It should run in seconds once the matrix is loaded.
###
### NOTE the saved matrix is 14,078 transcripts x 48,517 individuals: it was
### written before the tissue-of-origin filter was added to that script, so it
### is NOT the 37,818-sample set the LOEUF correlations were computed on.  The
### filter is restored below from names(loeuf_cors).
###
### BEFORE RUNNING, copy to the cluster:
###   epigenetics_selection_updated/shet_vs_loeuf.rda   (provides shet_by_tx)
###
### Constraint is log10(s_het), as everywhere else in this project:
### s_het spans 3e-5 to 11.4 with a median near 0.011, so Pearson on the raw
### scale would be driven by a handful of extreme genes.
###
### THE SIGN FLIPS relative to the LOEUF version.  Constrained genes have HIGH
### s_het but LOW LOEUF, so where loeuf_cors sits around +0.27, shet_cors will
### sit around -0.3.  That is the sign convention, not a discrepancy.
###

### ─────────────────────────────────────────────────────────────────────────
### CLUSTER SECTION
### ─────────────────────────────────────────────────────────────────────────

RECOUNT_DIR <- "/dcs04/hansen/data/recount_meth"
PROM_RDA    <- file.path(RECOUNT_DIR, "prom_matrix_gnomad_v4.1.1.rda")
LOEUF_RDA   <- file.path(RECOUNT_DIR, "loeuf_cors_meth_recount.rda")
SHET_RDA    <- file.path(RECOUNT_DIR, "shet_vs_loeuf.rda")   # copy this over
OUT_RDA     <- file.path(RECOUNT_DIR, "shet_cors_meth_recount.rda")

stopifnot(file.exists(PROM_RDA), file.exists(LOEUF_RDA), file.exists(SHET_RDA))

load(PROM_RDA)   # prom_matrix: rows = tx_id, cols = individuals
load(SHET_RDA)   # shet_by_tx (raw s_het, keyed by transcript), among others

n_before <- ncol(prom_matrix)
cat("prom_matrix as saved:", nrow(prom_matrix), "transcripts x",
    n_before, "individuals\n")

### THE SAVED MATRIX IS NOT TISSUE-FILTERED.
###
### recount_meth_population_variation.R drops samples with no tissue of origin
###   exclude <- which(is.na(remeth.md$tissue) | remeth.md$tissue == "NA")
### and its LOEUF correlations are computed on the 37,818 that survive.  The
### prom_matrix .rda on disk, however, was written before that step was added
### and still holds all 48,517 columns.  Correlating it directly would silently
### score ~10,700 samples the LOEUF analysis excluded, so the two panels would
### not be comparable.
###
### The surviving sample set is recovered from names(loeuf_cors) rather than by
### re-deriving it from pData(), which would mean reloading the HDF5.
lc_env <- new.env(); load(LOEUF_RDA, envir = lc_env)
keep_samples <- names(lc_env$loeuf_cors)
stopifnot(!is.null(keep_samples), all(keep_samples %in% colnames(prom_matrix)))

prom_matrix <- prom_matrix[, keep_samples, drop = FALSE]
cat("after restoring the tissue filter:", ncol(prom_matrix), "individuals",
    sprintf("(%d dropped)\n", n_before - ncol(prom_matrix)))

### Align the constraint vector to the matrix rows.  prom_matrix carries one
### row per transcript with 450k probes in its promoter; s_het is missing for a
### couple of hundred of those, and those rows are dropped so the correlation
### is computed on one consistent transcript set.
shet_raw <- shet_by_tx[rownames(prom_matrix)]
keep_tx  <- !is.na(shet_raw)

cat("transcripts with s_het:", sum(keep_tx), "of", nrow(prom_matrix),
    sprintf(" (%d dropped)\n", sum(!keep_tx)))

prom_matrix_shet <- prom_matrix[keep_tx, , drop = FALSE]
shets <- log10(as.numeric(shet_raw[keep_tx]))
names(shets) <- rownames(prom_matrix_shet)

### Per-individual Pearson r(promoter methylation, log10 s_het) across
### transcripts.  No use = "complete.obs", matching the LOEUF version: some
### columns have missing probes, and those individuals return NA rather than
### being silently computed on a different transcript subset.
shet_cors <- apply(prom_matrix_shet, 2, function(col) cor(col, shets))

cat("individuals:", length(shet_cors),
    "| NA (incomplete columns):", sum(is.na(shet_cors)), "\n")
cat("median r:", round(median(shet_cors, na.rm = TRUE), 4),
    "| IQR:", paste(round(quantile(shet_cors, c(.25, .75), na.rm = TRUE), 4),
                    collapse = " to "), "\n")

### The two correlation vectors must cover the same individuals in the same
### order, or panel C would not be comparable with its LOEUF counterpart.
stopifnot(identical(names(shet_cors), names(lc_env$loeuf_cors)))
cat("sample set matches the LOEUF run:", length(shet_cors), "individuals\n")

save(shets, shet_cors, file = OUT_RDA)
cat("Saved:", OUT_RDA, "\n")

### Copy shet_cors_meth_recount.rda back to
###   ~/Desktop/epigenetics_selection_updated/
### then the local section below reproduces panel C.


### ─────────────────────────────────────────────────────────────────────────
### LOCAL SECTION — panel C for fig1_panel_shet.pdf
### Run after copying shet_cors_meth_recount.rda back.
### ─────────────────────────────────────────────────────────────────────────
if (FALSE) {

  load("epigenetics_selection_updated/shet_cors_meth_recount.rda")   # shets, shet_cors

  quartz(file = "epigenetics_selection_updated/recount_meth_vs_shet_collective.pdf",
         height = 2.2, width = 2.2, pointsize = 8, type = "pdf")
  hist(shet_cors, breaks = 40, freq = FALSE,
       xlab = expression("correlation with " * log[10] * "(" * s[het] * ")"),
       main = sprintf("%d samples", sum(!is.na(shet_cors))), font.main = 1,
       col = rgb(0.2, 0.4, 0.8, 0.5), border = rgb(0, 0, 0, 0.75))
  dev.off()

  ### To fold this into fig1_panel_shet.R as panel C, restore the sixth cell of
  ### the layout() matrix (currently a plot.new() placeholder) and draw the same
  ### histogram there, with the figure-level cex settings.
}
###
