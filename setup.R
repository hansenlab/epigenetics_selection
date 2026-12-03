library(AnnotationHub)
library(ensembldb)
library(GenomicRanges)
library(rtracklayer)
library(readr)

###
### 1. AnnotationHub and EnsDb
###
ah <- AnnotationHub()
query(ah, "EnsDb.Hsapiens.v105")
edb <- ah[["AH98047"]]
###

###
### 2. gnomAD v4 constraint data
###
constraint <- read_tsv('~/Desktop/constraint_metrics/gnomad.v4.1.1.constraint_metrics.tsv.bgz')
constraint <- as.data.frame(constraint)
rownames(constraint) <- constraint$transcript
mane_transcripts <- constraint$transcript[which(constraint$mane_select == TRUE)]
###

###
### 3. Promoter coordinates in hg38 (TSS +/- 500bp, autosomes, MANE Select, lof.exp >= 10)
###
proms_all <- promoters(edb, upstream = 500, downstream = 500,
                       columns = c("gene_name", "tx_id", "tx_biotype", "gene_id"))
genome(seqinfo(proms_all)) <- "hg38"
seqlevelsStyle(proms_all) <- "ucsc"

chrs <- paste0("chr", 1:22)
proms_all <- proms_all[which(seqnames(proms_all) %in% chrs)]
seqlevels(proms_all) <- chrs

proms <- proms_all[which(proms_all$tx_id %in% mane_transcripts)]
names(proms) <- proms$tx_id
proms$loeuf <- constraint[names(proms), "lof.oe_ci.upper"]
proms$lof_exp <- constraint[names(proms), "lof.exp"]
proms <- proms[which(proms$lof_exp >= 10)]
###

###
### 4. Coding exon coordinates in hg38 (autosomes, MANE Select, lof.exp >= 10)
###
all_coding_exons <- cdsBy(edb, filter = SeqNameFilter(c(1:22)), columns = "tx_id")
all_coding_exons <- unlist(all_coding_exons)
genome(seqinfo(all_coding_exons)) <- "hg38"
seqlevelsStyle(all_coding_exons) <- "ucsc"

exons <- all_coding_exons[which(all_coding_exons$tx_id %in% mane_transcripts)]
names(exons) <- exons$tx_id
exons$loeuf <- constraint[names(exons), "lof.oe_ci.upper"]
exons$lof_exp <- constraint[names(exons), "lof.exp"]
exons <- exons[which(exons$lof_exp >= 10)]
###

###
### 5. Roadmap Epigenomics query
###
epiFiles <- query(ah, "EpigenomeRoadMap")
###

###
### 6. LiftOver chains and helpers
###
chain_hg19_to_hg38 <- ah[["AH14150"]]
chain_hg38_to_hg19 <- ah[["AH14108"]]

liftOverToHg38 <- function(gr, chain) {
  seqlevelsStyle(gr) <- "UCSC"
  lifted <- liftOver(gr, chain)
  lifted <- unlist(lifted)
  genome(lifted) <- "hg38"
  lifted
}

liftOverToHg19 <- function(gr, chain) {
  seqlevelsStyle(gr) <- "UCSC"
  lifted <- liftOver(gr, chain)
  lifted <- unlist(lifted)
  genome(lifted) <- "hg19"
  lifted
}

# Keep 'chain' as an alias for the hg19->hg38 direction used throughout
chain <- chain_hg19_to_hg38
###

###
### 7. RNA-seq expression matrix (57 Roadmap epigenomes, protein-coding genes)
###
rpkm <- ah[["AH49019"]]  # 57epigenomes.RPKM.pc.gz

# Map gene-level RPKM to transcript-level using MANE Select transcripts
gene_to_tx <- setNames(proms$tx_id, proms$gene_id)
shared_genes <- intersect(rownames(rpkm), names(gene_to_tx))
rpkm_shared <- rpkm[shared_genes, ]
rpkm_tx_ids <- gene_to_tx[rownames(rpkm_shared)]
rownames(rpkm_shared) <- rpkm_tx_ids

# Build expression matrix: rows = tx_ids, columns = log2(RPKM + 1) per EID
expr_matrix <- data.frame(row.names = rpkm_tx_ids, stringsAsFactors = FALSE)
for (eid in colnames(rpkm_shared)) {
  expr_matrix[[eid]] <- log2(rpkm_shared[rpkm_tx_ids, eid] + 1)
}

cat("Expression matrix:", nrow(expr_matrix), "transcripts x", ncol(expr_matrix), "samples\n")
###

###
### 8. Helper functions
###

# Extract EID from Roadmap file titles (handles E003-H3K4me3..., E003_WGBS_..., UCSD.Tissue.Mark...)
extractEID <- function(titles) {
  eids <- sub("^(E[0-9]+)[-._].*", "\\1", titles)
  # For UCSD-style titles, try to extract from the title differently
  ucsd <- grep("^UCSD", titles)
  if (length(ucsd) > 0) {
    eids[ucsd] <- NA  # UCSD titles need manual EID mapping
  }
  eids
}

# Shift ranges by an offset expressed in the gene's OWN orientation, so a
# negative offset is upstream for every gene regardless of strand.
#
# GenomicRanges::shift() is not strand-aware: its method body is just
# `new_start <- start(x) + shift`, with no reference to strand (unlike flank(),
# resize() and promoters(), which are strand-aware).  Shifting anchors directly
# therefore runs the window upstream for + strand genes and downstream for -
# strand genes, mixing the two directions at every offset.
shiftByStrand <- function(gr, o) {
  if (any(strand(gr) == "*"))
    stop("shiftByStrand() needs stranded ranges; offsets are defined in the ",
         "gene's own orientation.")
  GenomicRanges::shift(gr, ifelse(as.logical(strand(gr) == "+"), o, -o))
}

# For narrowPeak ChIP-seq data: average signalValue across overlapping peaks
addSignalToGrange <- function(region_grange, signal_grange) {
  overlaps <- findOverlaps(region_grange, signal_grange)
  region_grange$signal_strength <- 0
  peak_by_region <- split(signal_grange$signalValue[subjectHits(overlaps)], queryHits(overlaps))
  region_grange$signal_strength[unique(queryHits(overlaps))] <- sapply(peak_by_region, mean)
  region_grange
}

# For BigWig methylation data: import, liftOver, average score per region
getRegionMethylation <- function(region_grange, bw_file, chain) {
  cpg_gr <- import(bw_file)
  cpg_gr <- liftOverToHg38(cpg_gr, chain)
  overlaps <- findOverlaps(region_grange, cpg_gr)
  cpgs_by_region <- split(cpg_gr$score[subjectHits(overlaps)], queryHits(overlaps))
  region_grange$mean_meth <- NA
  region_grange$mean_meth[unique(queryHits(overlaps))] <- sapply(cpgs_by_region, mean, na.rm = TRUE)
  region_grange
}

# Binned plot data: bin regions by LOEUF and compute average signal per bin
makeBinnedData <- function(loeuf_vec, signal_vec, tissue_label, n_bins = 100) {
  keep <- which(!is.na(signal_vec))
  loeuf_vec <- loeuf_vec[keep]
  signal_vec <- signal_vec[keep]

  ord <- order(loeuf_vec, decreasing = TRUE)
  loeuf_ordered <- loeuf_vec[ord]
  signal_ordered <- signal_vec[ord]

  bin_ids <- cut(seq_along(loeuf_ordered), breaks = n_bins, labels = FALSE)
  avg_loeuf <- tapply(loeuf_ordered, bin_ids, mean)
  avg_signal <- tapply(signal_ordered, bin_ids, mean)

  data.frame(avg_loeuf = avg_loeuf, avg_signal = avg_signal, tissue = tissue_label)
}

# Compute R^2, LOEUF regression coefficients, and correlation for:
#   Model A: signal ~ loeuf
#   Model B: signal ~ loeuf + expr
#   Model C: signal ~ expr
#   Model D: signal ~ expr + loeuf
# Returns: list(r2_expr, r2_expr_loeuf, delta_r2,
#               beta_loeuf_alone, beta_loeuf_with_expr, cor_loeuf)
computeR2comparison <- function(signal_vec, expr_vec, loeuf_vec) {
  keep <- which(!is.na(signal_vec) & !is.na(expr_vec) & !is.na(loeuf_vec))
  na_result <- list(r2_expr = NA, r2_expr_loeuf = NA, delta_r2 = NA,
                    beta_loeuf_alone = NA, beta_loeuf_with_expr = NA,
                    cor_loeuf = NA)
  if (length(keep) < 10) return(na_result)
  df <- data.frame(signal = signal_vec[keep], expr = expr_vec[keep], loeuf = loeuf_vec[keep])
  mA <- lm(signal ~ loeuf, data = df)
  mB <- lm(signal ~ loeuf + expr, data = df)
  mC <- lm(signal ~ expr, data = df)
  mD <- lm(signal ~ expr + loeuf, data = df)
  list(
    r2_expr       = summary(mC)$r.squared,
    r2_expr_loeuf = summary(mD)$r.squared,
    delta_r2      = summary(mD)$r.squared - summary(mC)$r.squared,
    beta_loeuf_alone     = coef(mA)[["loeuf"]],
    beta_loeuf_with_expr = coef(mB)[["loeuf"]],
    cor_loeuf            = cor(df$signal, df$loeuf, use = "complete.obs"),
    p_loeuf_alone        = summary(mA)$coefficients["loeuf", "Pr(>|t|)"],
    p_loeuf_with_expr    = summary(mD)$coefficients["loeuf", "Pr(>|t|)"]
  )
}

# EIDs with matched RNA-seq data (columns of expr_matrix)
rna_eids <- colnames(expr_matrix)
###
