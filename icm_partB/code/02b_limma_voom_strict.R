# Part B: pseudobulk differential expression, ICM vs NF
# Follows Simonson et al. 2023 STAR Methods: per-patient pseudobulk, drop genes in
# <1% of nuclei (in both groups), filterByExpr, drop MT/ribosomal genes,
# DESeq2 size factors, limma-voom ~ disease + age + sex, BH FDR < 0.05,
# significant only if FDR < 0.05 with BOTH CellBender and CellRanger counts.

suppressPackageStartupMessages({
  library(limma); library(edgeR); library(DESeq2)
})

PB  <- "/scratch/varada.sr/icm_partB/results/pseudobulk"
OUT <- "/scratch/varada.sr/icm_partB/results/de_strict"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

meta <- read.csv(file.path(PB, "donor_metadata.csv"), row.names = 1)
meta$disease <- factor(meta$disease, levels = c("NF", "ICM"))
meta$sex     <- factor(meta$sex)
meta$age     <- as.numeric(meta$age)

summ <- read.csv(file.path(PB, "summary.csv"))
summ[is.na(summ)] <- 0
testable <- summ$cell_type[summ$n_ICM >= 3 & summ$n_NF >= 3]
cat("Testable cell types:\n"); print(testable)

tag_of <- function(ct) gsub("/", "-", gsub(" ", "_", ct))

read_mat <- function(f) {
  x <- read.csv(f, check.names = FALSE)
  m <- as.matrix(x[, -1, drop = FALSE])
  rownames(m) <- make.unique(as.character(x[[1]]))
  m
}

run_de <- function(ct, src) {
  tag    <- tag_of(ct)
  counts <- read_mat(file.path(PB, sprintf("%s__%s.csv.gz", tag, src)))
  pct    <- read_mat(file.path(PB, sprintf("%s__pct_expressed.csv.gz", tag)))
  md     <- meta[colnames(counts), ]
  
  # Paper filters: MT/ribosomal genes out; keep genes in >=1% of nuclei in either group
  keep <- !grepl("^MT-|^RP[SL][0-9]", rownames(counts)) &
    (pct[rownames(counts), "pct_ICM"] >= 0.01 & pct[rownames(counts), "pct_NF"] >= 0.01)
  y <- DGEList(counts[keep, ], group = md$disease)
  y <- y[filterByExpr(y, group = md$disease), , keep.lib.sizes = FALSE]
  
  # DESeq2 size factors, passed to voom as normalization factors
  sf <- DESeq2::estimateSizeFactorsForMatrix(y$counts)
  nf <- sf / y$samples$lib.size
  y$samples$norm.factors <- nf / exp(mean(log(nf)))
  
  design <- model.matrix(~ disease + age + sex, data = md)
  v   <- voom(y, design)
  fit <- eBayes(lmFit(v, design))
  tt  <- topTable(fit, coef = "diseaseICM", number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  write.csv(tt, file.path(OUT, sprintf("%s__%s__limma.csv", tag, src)), row.names = FALSE)
  tt
}

res <- list()
for (ct in testable) {
  cb <- run_de(ct, "cellbender")
  cr <- run_de(ct, "cellranger")
  m  <- merge(cb[, c("gene", "logFC", "adj.P.Val")],
              cr[, c("gene", "logFC", "adj.P.Val")],
              by = "gene", suffixes = c("_cb", "_cr"))
  m$sig <- m$adj.P.Val_cb < 0.05 & m$adj.P.Val_cr < 0.05
  write.csv(m, file.path(OUT, sprintf("%s__combined.csv", tag_of(ct))), row.names = FALSE)
  
  res[[ct]] <- data.frame(
    cell_type        = ct,
    n_donors         = ncol(read_mat(file.path(PB, sprintf("%s__cellbender.csv.gz", tag_of(ct))))),
    genes_tested     = nrow(m),
    sig_cellbender   = sum(cb$adj.P.Val < 0.05),
    sig_both         = sum(m$sig),
    up_in_ICM        = sum(m$sig & m$logFC_cb > 0),
    down_in_ICM      = sum(m$sig & m$logFC_cb < 0)
  )
  print(res[[ct]])
}

summary_df <- do.call(rbind, res)
write.csv(summary_df, file.path(OUT, "DEG_summary.csv"), row.names = FALSE)
print(summary_df)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
