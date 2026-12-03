source("epigenetics_selection_updated/setup.R")

###
### Agreement between s_het and LOEUF, per gene.
###
### s_het (Sunyaev lab, 2026) is the posterior mean selection coefficient
### against heterozygous loss of function; LOEUF (gnomAD v4.1.1, via setup.R)
### is the upper bound of the observed/expected LoF ratio.  The two run in
### opposite directions: constrained genes have HIGH s_het and LOW LOEUF, so
### the correlation is expected to be negative.
###
### s_het is severely right-skewed (median 0.011, mean 0.056, max 11.4), so
### Spearman is the meaningful summary; Pearson on the raw scale is dominated
### by a handful of extreme genes.  Log-transforming s_het leaves Spearman
### unchanged, the transform being monotonic.
###
### s_het is gene level (Ensembl gene ID) and is mapped to transcripts through
### proms$gene_id.
###

SHET_FILE <- path.expand("~/Downloads/shet_2026_sunyaev.csv")

###
### 1. Load s_het and align to the promoter transcripts
###
sh <- read_csv(SHET_FILE, show_col_types = FALSE, progress = FALSE)
cat("s_het file:", nrow(sh), "genes |", length(unique(sh$gene_id)),
    "unique gene_ids\n")
print(summary(sh$Posterior_mean))

shet_by_gene <- setNames(sh$Posterior_mean, sh$gene_id)

loeuf_by_tx <- setNames(proms$loeuf, names(proms))
shet_by_tx  <- setNames(shet_by_gene[proms$gene_id], names(proms))

ok <- !is.na(loeuf_by_tx) & !is.na(shet_by_tx)
cat("\nPromoter transcripts:", length(proms),
    "| with both LOEUF and s_het:", sum(ok),
    "| s_het genes absent from proms:", sum(!sh$gene_id %in% proms$gene_id), "\n")
###

###
### 2. Correlation
###
l <- loeuf_by_tx[ok]
s <- shet_by_tx[ok]

shet_loeuf_cor <- list(
  n            = sum(ok),
  spearman     = cor(l, s, method = "spearman"),
  pearson      = cor(l, s),
  pearson_log  = cor(l, log10(s))
)

cat("\n=== per-gene correlation, LOEUF vs s_het ===\n")
cat(sprintf("  Spearman             : %+.4f\n", shet_loeuf_cor$spearman))
cat(sprintf("  Pearson              : %+.4f\n", shet_loeuf_cor$pearson))
cat(sprintf("  Pearson, log10(s_het): %+.4f\n", shet_loeuf_cor$pearson_log))
###

###
### 3. Median s_het by LOEUF decile
###
dec <- cut(l, breaks = quantile(l, seq(0, 1, 0.1)),
           include.lowest = TRUE, labels = 1:10)

shet_by_loeuf_decile <- data.frame(
  decile       = 1:10,
  median_loeuf = as.numeric(tapply(l, dec, median)),
  median_shet  = as.numeric(tapply(s, dec, median)),
  n            = as.numeric(table(dec)),
  row.names    = NULL
)

cat("\n=== median s_het by LOEUF decile (1 = most constrained) ===\n")
print(shet_by_loeuf_decile, digits = 4)
###

###
### 4. Save
###
save(shet_by_tx, shet_by_gene, shet_loeuf_cor, shet_by_loeuf_decile,
     file = "epigenetics_selection_updated/shet_vs_loeuf.rda")
###
