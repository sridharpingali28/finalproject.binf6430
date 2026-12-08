# Compare our DEGs to Simonson et al. Table S4 (significant genes only)
suppressPackageStartupMessages(library(readxl))
DE  <- "/scratch/varada.sr/icm_partB/results/de"
S4F <- "/scratch/varada.sr/icm_partB/paper_tables/NIHMS1878882-supplement-9.xlsx"
OUT <- "/scratch/varada.sr/icm_partB/results/compare_S4"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

s4 <- as.data.frame(read_excel(S4F, skip = 1))
names(s4) <- c("gene","ensembl","gene_type","cell_type","bkg","bkg_flag","nNF","nICM",
               "nucNF","nucICM","pctNF","pctICM","avgNF","avgICM",
               "lfc_cb","p_cb","fdr_cb","lfc_cr","p_cr","fdr_cr")
s4 <- s4[!is.na(s4$cell_type) & s4$cell_type != "Pseudo-bulk", ]
s4$cell_type[s4$cell_type == "Vascular smooth muscle cell"] <- "VSMC"
s4$lfc_cb <- as.numeric(s4$lfc_cb)

cts <- trimws(read.csv(file.path(DE, "DEG_summary.csv"))$cell_type)

png(file.path(OUT, "logFC_ours_vs_paper.png"), width = 1600, height = 900, res = 130)
par(mfrow = c(2, 5), mar = c(4, 4, 2, 1))
rows <- list()
for (ct in cts) {
  ours    <- read.csv(file.path(DE, paste0("_", gsub(" ", "_", ct), "__combined.csv")))
  p       <- s4[s4$cell_type == ct, ]
  our_sig <- ours$gene[ours$sig]
  ov      <- intersect(our_sig, p$gene)
  shared  <- merge(p[, c("gene", "lfc_cb")], ours[, c("gene", "logFC_cb")], by = "gene")
  
  rows[[ct]] <- data.frame(
    cell_type          = ct,
    paper_sig          = nrow(p),
    paper_sig_noBkg    = sum(p$bkg_flag != "T"),
    our_sig            = length(our_sig),
    overlap            = length(ov),
    recall             = round(length(ov) / max(nrow(p), 1), 3),
    precision          = round(length(ov) / max(length(our_sig), 1), 3),
    paper_genes_tested = nrow(shared),
    same_direction     = if (nrow(shared)) round(mean(sign(shared$lfc_cb) == sign(shared$logFC_cb)), 3) else NA,
    logFC_r            = if (nrow(shared) > 2) round(cor(shared$lfc_cb, shared$logFC_cb), 3) else NA
  )
  if (nrow(shared)) {
    plot(shared$lfc_cb, shared$logFC_cb, pch = 16, cex = 0.4, col = rgb(0, 0, 1, 0.4),
         xlab = "Paper logFC", ylab = "Our logFC", main = ct)
    abline(0, 1, col = "red")
  } else plot.new()
}
dev.off()

res <- do.call(rbind, rows); rownames(res) <- NULL
write.csv(res, file.path(OUT, "S4_comparison.csv"), row.names = FALSE)
print(res)