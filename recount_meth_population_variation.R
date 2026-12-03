###
### recount_meth_population_variation.R
###
### Analyses the relationship between promoter methylation population
### variation (50,401 individuals from recountmethylation) and gene
### constraint (LOEUF, gnomAD v4.1.1).
###
### Three-part workflow:
###   LOCAL (1)  — load 450k annotation, liftover to hg38, overlap with proms,
###                save cpg_in_proms (probe IDs + loeuf + tx_id).
###   CLUSTER    — load HDF5, aggregate to per-transcript matrix, compute
###                per-individual LOEUF correlations, save.
###   LOCAL (2)  — load saved objects, bin and plot.
###

### ─────────────────────────────────────────────────────────────────────────
### LOCAL SECTION 1
### ─────────────────────────────────────────────────────────────────────────

source("epigenetics_selection_updated/setup.R")

library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

# 450k CpG annotation (hg19) — available locally via annotation package
an <- minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
colnames(an)[2] <- "start"
an$end <- an$start

cpg_positions <- makeGRangesFromDataFrame(
  as.data.frame(an)[, c("chr", "start", "end", "strand")])

# Liftover CpG positions from hg19 to hg38
seqlevelsStyle(cpg_positions) <- "UCSC"
cpg_positions_hg38 <- unlist(liftOver(cpg_positions, chain_hg19_to_hg38))
genome(cpg_positions_hg38) <- "hg38"

# Overlap with promoters; attach loeuf and tx_id per probe
overlaps     <- findOverlaps(cpg_positions_hg38, proms)
cpg_in_proms <- cpg_positions_hg38[queryHits(overlaps)]
cpg_in_proms$loeuf <- proms[subjectHits(overlaps)]$loeuf
cpg_in_proms$tx_id <- proms[subjectHits(overlaps)]$tx_id

cat("CpG probes overlapping promoters:", length(cpg_in_proms), "\n")

# Save — copy to cluster before running the CLUSTER section
save(cpg_in_proms,
     file = "epigenetics_selection_updated/cpg_in_proms_450k_hg38_gnomad_v4.1.1.rda")


### ─────────────────────────────────────────────────────────────────────────
### CLUSTER SECTION
### Copy cpg_in_proms_450k_hg38_gnomad_v4.1.1.rda to cluster first.
### Output: prom_matrix_gnomad_v4.1.1.rda — copy back to Desktop.
### ─────────────────────────────────────────────────────────────────────────

library(HDF5Array)
library(minfi)

db     <- "/dcs04/hansen/data/recount_meth/recountmethylation"
remeth <- loadHDF5SummarizedExperiment(db)

remeth.bm           <- minfi::getBeta(remeth)
colnames(remeth.bm) <- remeth$gsm

load(file = "/dcs04/hansen/data/recount_meth/cpg_in_proms_450k_hg38_gnomad_v4.1.1.rda")   # cpg_in_proms

# Aggregate from probe level to per-transcript mean methylation (rows = tx_id, cols = individuals)
cpgs_by_tx  <- split(cpg_in_proms, cpg_in_proms$tx_id)
prom_matrix <- matrix(NA_real_, nrow = length(cpgs_by_tx), ncol = ncol(remeth.bm))
for (i in seq_along(cpgs_by_tx))
  prom_matrix[i, ] <- colMeans(
    as.matrix(remeth.bm[names(cpgs_by_tx[[i]]), , drop = FALSE]), na.rm = TRUE)
rownames(prom_matrix) <- names(cpgs_by_tx)
colnames(prom_matrix) <- colnames(remeth.bm)

# Excludes samples without info about tissue of origin
remeth.md <- minfi::pData(remeth)
exclude <- which(is.na(remeth.md$tissue) | remeth.md$tissue == "NA")
prom_matrix <- prom_matrix[, -exclude]

# Per-transcript LOEUF values (one value per row of prom_matrix)
loeufs <- sapply(cpgs_by_tx, function(xx) unique(xx$loeuf))

# Per-individual Pearson r(promoter methylation, LOEUF) across transcripts

loeuf_cors <- apply(prom_matrix, 2, function(col)
  cor(col, loeufs))

save(prom_matrix, 
     file = "/dcs04/hansen/data/recount_meth/prom_matrix_gnomad_v4.1.1.rda")
save(loeufs, loeuf_cors,
     file = "/dcs04/hansen/data/recount_meth/loeuf_cors_meth_recount.rda")


### ─────────────────────────────────────────────────────────────────────────
### LOCAL SECTION 2
### Copy prom_matrix_gnomad_v4.1.1.rda and loeuf_cors_meth_recount.rda
### from cluster to Desktop first.
### ─────────────────────────────────────────────────────────────────────────

source("epigenetics_selection_updated/setup.R")

load("prom_matrix_gnomad_v4.1.1.rda")      # prom_matrix
load("~/Desktop/epigenetics_selection_updated/loeuf_cors_meth_recount.rda")         # loeufs, loeuf_cors

###
### 1. 50-bin averages per individual, ordered by LOEUF (tolerant → constrained)
###

BinAndAverage <- function(signal, loeuf, n_bins = 50) {
  ord     <- order(loeuf, decreasing = TRUE)
  bin_ids <- cut(seq_along(ord), breaks = n_bins, labels = FALSE)
  as.numeric(tapply(signal[ord], bin_ids, mean, na.rm = TRUE))
}

prom_matrix_binned <- matrix(NA, nrow = 50, ncol = ncol(prom_matrix))
for (i in seq_len(ncol(prom_matrix)))
  prom_matrix_binned[, i] <- BinAndAverage(prom_matrix[, i], loeufs)

###
### 2. Distribution of per-individual correlations with LOEUF
###
quartz(file = "epigenetics_selection_updated/recount_meth_vs_constraint_collective.pdf",
       height = 2.2, width = 2.2, pointsize = 8, type = "pdf")
hist(loeuf_cors, breaks = 40, freq = FALSE,
     xlab = "correlation with LOEUF", main = "37818 samples", font.main = 1,
     col = rgb(0.2, 0.4, 0.8, 0.5), border = rgb(0,0,0,0.75))
dev.off()

###
### 3. 12 randomly selected individual binned profiles
###
quartz(file = "epigenetics_selection_updated/recount_meth_vs_constraint_individual.pdf",
       height = 7, width = 9, pointsize = 8, type = "pdf")
par(mfrow = c(3, 4))
cols_to_plot <- sample(seq_len(ncol(prom_matrix_binned)), 12)
sapply(seq_len(12), function(xx)
  plot(prom_matrix_binned[, cols_to_plot[xx]],
       bty = "l", xlab = "LOEUF bin (tolerant → constrained)",
       ylab = "average promoter methylation", main = ""))
dev.off()

###
### 4. Fraction of individuals switching methylation state
###
meth_mean          <- rowMeans(prom_matrix, na.rm = TRUE)
hypometh_proms_idx <- which(meth_mean <= 0.2)
meth_proms_idx     <- which(meth_mean >= 0.8)

meth_prop_hypometh_proms <- apply(prom_matrix[hypometh_proms_idx, ], 1,
                                  function(xx) mean(xx >= 0.8, na.rm = TRUE))
hypometh_prop_meth_proms <- apply(prom_matrix[meth_proms_idx, ], 1,
                                  function(xx) mean(xx <= 0.2, na.rm = TRUE))

quartz(file = "epigenetics_selection_updated/meth_switch_proportion_recount.pdf",
       height = 2.2, width = 4.4, pointsize = 8, type = "pdf")
par(mfrow = c(1, 2))
hist(meth_prop_hypometh_proms, breaks = 40, freq = FALSE,
     xlab = "% individuals w/ high methylation",
     main = "Hypomethylated\npromoters", font.main = 1, xlim = c(0, 0.1),
     col = scales::alpha("red", 0.75), border = "gray", xaxt = "n")
axis(1, at = c(0, 0.1))
hist(hypometh_prop_meth_proms, breaks = 40, freq = FALSE,
     xlab = "% individuals w/ low methylation",
     main = "Methylated\npromoters", font.main = 1, xlim = c(0, 0.1),
     col = scales::alpha("red", 0.75), border = "gray", xaxt = "n")
axis(1, at = c(0, 0.1))
dev.off()
###
