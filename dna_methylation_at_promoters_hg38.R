source("epigenetics_selection_updated/setup.R")

###
### 1. Query Roadmap Epigenomics WGBS DNA methylation datasets
###
meth_files <- query(epiFiles, "methylation")

# restrict to WGBS samples only
wgbs_idx <- grep("WGBS", meth_files$title)
meth_files <- meth_files[wgbs_idx]

cat("Number of Roadmap WGBS methylation BigWig datasets:", length(meth_files), "\n")
cat("Dataset titles:\n")
print(meth_files$title)
###

###
### 2. Define boundary regions (needed here so both matrices are built in one loop)
###
### NEIGHBOURING-PROMOTER EXCLUSION.
###
### A focal gene is dropped if any OTHER protein-coding gene has a promoter
### (its own TSS +/- 500 bp) overlapping the focal gene's boundary window
### (TSS +/- 3.5 kb) - i.e. another coding gene's TSS within 4 kb, on EITHER
### strand.  The boundary arms of such a promoter run through a neighbour's
### promoter, so the methylation measured there is not attributable to the
### focal gene.
###
### STRAND-AGNOSTIC.  An earlier version restricted this to OPPOSITE-strand
### (divergent) neighbours, on the argument that only divergent pairs share a
### promoter.  The data contradict that: promoters whose only disqualifying
### neighbour was a tandem (same-strand) coding gene carry a badly degraded
### constraint signal (delta R^2 0.044, rho -0.15, vs 0.17 / -0.39 for the
### clean core), i.e. they are contaminated just as divergent pairs are.
### See boundary_neighbor_filter_variants.R for the full comparison.
###
### PROTEIN-CODING NEIGHBOURS ONLY, AT GENE LEVEL.  Comparing against all
### 237,667 annotated promoters counts lncRNA, retained_intron and pseudogene
### TSSs as disqualifying.  Those promoters are not contaminated - they carry
### the STRONGEST constraint signal in the set (delta R^2 0.226) - and
### excluding them discarded 3,025 informative promoters for no measurement
### reason.  A neighbour therefore counts only if its gene has at least one
### protein_coding transcript; this is taken at gene level so that
### retained_intron / NMD / processed_transcript alternative transcripts of a
### coding gene still count as that gene's promoters.
###
### THE COMPARISON IS AGAINST ALL ANNOTATED PROMOTERS OF SUCH GENES, not the
### MANE analysis set: a non-MANE coding transcript's promoter inside the
### window contaminates it exactly as a MANE one does.  The original version
### built the comparison set as
###   proms_all_other <- proms_all[-which(proms_all$gene_name %in% proms$gene_name)]
### i.e. only genes NOT in the analysis set, which made two ANALYSIS genes
### sharing a bidirectional promoter structurally invisible to the filter -
### DEAF1/TMEM80 and PURG/WRN are both MANE-select and both slipped through.
### Self-matches (other transcripts of the same gene) are removed by gene name.
boundary_candidate <- proms + 3000

# genes with at least one protein_coding transcript, then ALL their promoters
pc_genes <- unique(proms_all$gene_name[proms_all$tx_biotype == "protein_coding"])
proms_neighbor <- proms_all[proms_all$gene_name %in% pc_genes]

hits <- findOverlaps(boundary_candidate, proms_neighbor, ignore.strand = TRUE)
q <- queryHits(hits); s <- subjectHits(hits)
contaminated <- proms$gene_name[q] != proms_neighbor$gene_name[s]
bidir_hits <- unique(q[contaminated])

proms_no_bidir <- proms[-bidir_hits]
proms_boundary <- proms_no_bidir + 3000
proximal_proms <- proms

cat("Promoters after neighbouring-promoter exclusion:", length(proms_no_bidir),
    "(removed", length(bidir_hits),
    "with another coding gene's TSS within 4 kb, either strand)\n")
###

###
### 3. Build summary matrices: download each WGBS sample once, compute both
###    proximal promoter methylation and boundary methylation
###    rows = tx_ids, columns = loeuf, lof_exp, mean_meth per sample
###
meth_matrix <- data.frame(
  loeuf = proms$loeuf,
  lof_exp = proms$lof_exp,
  row.names = names(proms),
  stringsAsFactors = FALSE
)

boundary_meth_matrix <- data.frame(
  loeuf = proms_no_bidir$loeuf,
  lof_exp = proms_no_bidir$lof_exp,
  row.names = names(proms_no_bidir),
  stringsAsFactors = FALSE
)
cpg_count_matrix <- data.frame(row.names = names(proms_no_bidir))

# Compute query regions in hg19 once, before the loop.
# The BigWig files are in hg19; importing only the relevant regions avoids
# loading the entire genome into memory for each sample.
# query_regions covers proms_boundary (which already encloses proms, since
# proms_boundary = proms_no_bidir +/- 3000bp and proms_no_bidir ⊂ proms).
# We include proms directly to capture the small fraction of proms excluded
# from proms_no_bidir (bidirectional promoters) for the proximal meth matrix.
query_regions_hg38 <- reduce(c(proms, proms_boundary))
query_regions_hg19 <- liftOverToHg19(query_regions_hg38, chain_hg38_to_hg19)
# Drop seqinfo so it doesn't conflict with the BigWig's seqinfo on import
seqinfo(query_regions_hg19) <- Seqinfo(seqnames = seqlevels(query_regions_hg19))

for (i in seq_along(names(meth_files))) {
  id <- names(meth_files)[i]
  nm <- meth_files$title[i]
  cat("Downloading and processing:", nm, "\n")

  # meth_files[[id]] caches the file locally and returns the local path.
  # We pass format = "BigWig" explicitly because the cached file lacks an
  # extension, and which= restricts loading to our query regions only.
  local_bw <- meth_files[[id]]
  cpg_gr <- import(local_bw, format = "BigWig", which = query_regions_hg19)
  cpg_gr <- liftOverToHg38(cpg_gr, chain)

  # proximal promoter methylation
  overlaps_prox <- findOverlaps(proms, cpg_gr)
  cpgs_by_prox <- split(cpg_gr$score[subjectHits(overlaps_prox)], queryHits(overlaps_prox))
  prox_meth <- rep(NA_real_, length(proms))
  prox_meth[unique(queryHits(overlaps_prox))] <- sapply(cpgs_by_prox, mean, na.rm = TRUE)
  meth_matrix[[nm]] <- prox_meth

  # boundary methylation (excluding CpGs in proximal promoters)
  proximal_hits <- queryHits(findOverlaps(cpg_gr, proximal_proms))
  cpg_gr_boundary <- if (length(proximal_hits) > 0) cpg_gr[-proximal_hits] else cpg_gr

  overlaps_bound <- findOverlaps(proms_boundary, cpg_gr_boundary)
  cpgs_by_bound <- split(cpg_gr_boundary$score[subjectHits(overlaps_bound)], queryHits(overlaps_bound))
  bound_meth <- rep(NA_real_, length(proms_no_bidir))
  bound_meth[unique(queryHits(overlaps_bound))] <- sapply(cpgs_by_bound, mean, na.rm = TRUE)
  boundary_meth_matrix[[nm]] <- bound_meth

  bound_count <- rep(0L, length(proms_no_bidir))
  bound_count[unique(queryHits(overlaps_bound))] <- sapply(cpgs_by_bound, length)
  cpg_count_matrix[[nm]] <- bound_count

  rm(local_bw, cpg_gr, cpg_gr_boundary,
     overlaps_prox, cpgs_by_prox, prox_meth,
     overlaps_bound, cpgs_by_bound, bound_meth, bound_count)
  gc()
}
###

###
### 4. R^2 analysis: variance in methylation explained by expression vs expression + LOEUF
###
signal_cols <- setdiff(colnames(meth_matrix), c("loeuf", "lof_exp"))

# Extract EID from WGBS titles (e.g. "E003_WGBS_FractionalMethylation.bigwig" -> "E003")
sample_eids <- extractEID(signal_cols)

# Keep only samples with matched RNA-seq
matched_idx <- which(sample_eids %in% rna_eids)
matched_signal_cols <- signal_cols[matched_idx]
matched_eids <- sample_eids[matched_idx]

cat("WGBS samples with matched RNA-seq:", length(matched_signal_cols), "\n")

# Shared transcripts
shared_tx <- intersect(rownames(meth_matrix), rownames(expr_matrix))

r2_results_proximal_meth <- data.frame(
  sample = matched_signal_cols,
  eid = matched_eids,
  r2_expr = NA,
  r2_expr_loeuf = NA,
  delta_r2 = NA,
  beta_loeuf_alone = NA,
  beta_loeuf_with_expr = NA,
  cor_loeuf = NA,
  p_loeuf_alone = NA,
  p_loeuf_with_expr = NA,
  stringsAsFactors = FALSE
)

for (i in seq_along(matched_signal_cols)) {
  nm <- matched_signal_cols[i]
  eid <- matched_eids[i]
  res <- computeR2comparison(
    signal_vec = meth_matrix[shared_tx, nm],
    expr_vec   = expr_matrix[shared_tx, eid],
    loeuf_vec  = meth_matrix[shared_tx, "loeuf"]
  )
  r2_results_proximal_meth$r2_expr[i]             <- res$r2_expr
  r2_results_proximal_meth$r2_expr_loeuf[i]       <- res$r2_expr_loeuf
  r2_results_proximal_meth$delta_r2[i]            <- res$delta_r2
  r2_results_proximal_meth$beta_loeuf_alone[i]    <- res$beta_loeuf_alone
  r2_results_proximal_meth$beta_loeuf_with_expr[i] <- res$beta_loeuf_with_expr
  r2_results_proximal_meth$cor_loeuf[i]           <- res$cor_loeuf
  r2_results_proximal_meth$p_loeuf_alone[i]       <- res$p_loeuf_alone
  r2_results_proximal_meth$p_loeuf_with_expr[i]   <- res$p_loeuf_with_expr
}

# R^2 histograms
pdf("epigenetics_selection_updated/methylation_r2_comparison_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_proximal_meth$r2_expr, breaks = 30, col = rgb(0.2, 0.6, 0.4, 0.6), border = "white",
     xlab = expression(R^2 ~ "(expression only)"), ylab = "Number of samples",
     main = "Methylation ~ expression", font.main = 1)
hist(r2_results_proximal_meth$delta_r2, breaks = 30, col = rgb(0.4, 0.4, 0.8, 0.6), border = "white",
     xlab = expression(Delta ~ R^2 ~ "(adding LOEUF)"), ylab = "Number of samples",
     main = "Methylation ~ expression + LOEUF", font.main = 1)
dev.off()

# LOEUF coefficient histograms: alone vs controlling for expression
pdf("epigenetics_selection_updated/methylation_loeuf_beta_histogram.pdf", height = 5, width = 10)
par(mfrow = c(1, 2))
hist(r2_results_proximal_meth$beta_loeuf_alone, breaks = 30, col = rgb(0.8, 0.4, 0.2, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "Methylation ~ LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
hist(r2_results_proximal_meth$beta_loeuf_with_expr, breaks = 30, col = rgb(0.6, 0.2, 0.6, 0.6), border = "white",
     xlab = "LOEUF coefficient", ylab = "Number of samples",
     main = "Methylation ~ LOEUF + expression", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 5. Plot: average methylation vs average LOEUF in 100 bins (3 selected samples)
###
samples_for_plot <- c(ESC = "E003_WGBS_FractionalMethylation.bigwig",
                      Brain = "E071_WGBS_FractionalMethylation.bigwig",
                      Skeletal_Muscle = "E100_WGBS_FractionalMethylation.bigwig")

plot_df <- do.call(rbind, lapply(names(samples_for_plot), function(tissue) {
  makeBinnedData(meth_matrix$loeuf,
                 meth_matrix[[samples_for_plot[tissue]]], tissue)
}))

pdf("epigenetics_selection_updated/methylation_vs_loeuf_binned.pdf", height = 4, width = 5)
par(mfrow = c(1, 3))
plot(plot_df$avg_loeuf[plot_df$tissue == "ESC"],
     plot_df$avg_signal[plot_df$tissue == "ESC"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average methylation",
     bty = 'l', main = "hESC")
plot(plot_df$avg_loeuf[plot_df$tissue == "Brain"],
     plot_df$avg_signal[plot_df$tissue == "Brain"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average methylation",
     bty = 'l', main = "Brain (Hippocampus)")
plot(plot_df$avg_loeuf[plot_df$tissue == "Skeletal_Muscle"],
     plot_df$avg_signal[plot_df$tissue == "Skeletal_Muscle"],
     pch = 19, col = rgb(0.8, 0.2, 0.2, 0.6), cex = 0.8,
     xlab = "Average LOEUF", ylab = "Average methylation",
     bty = 'l', main = "Skeletal Muscle (Psoas)")
dev.off()
###

###
### 6. Correlation between proximal promoter methylation and LOEUF across samples
###
pdf("epigenetics_selection_updated/methylation_cor_loeuf_histogram.pdf", height = 5, width = 5)
hist(r2_results_proximal_meth$cor_loeuf, breaks = 30, col = rgb(0.2, 0.6, 0.8, 0.6), border = "white",
     xlab = "Pearson r (methylation vs LOEUF)", ylab = "Number of samples",
     main = "Proximal promoter methylation\nvs LOEUF", font.main = 1)
abline(v = 0, lty = "dashed", col = "black")
dev.off()
###

###
### 7. Save results
###
save(proms, meth_matrix,
     proms_no_bidir, proms_boundary, boundary_meth_matrix, cpg_count_matrix,
     file = "epigenetics_selection_updated/methylation_at_promoters_hg38.rda")
###
