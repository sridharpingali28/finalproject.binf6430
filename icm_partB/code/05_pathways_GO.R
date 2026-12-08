# Part B: GO biological process enrichment of ICM vs NF DEGs (clusterProfiler)
# Up- and down-regulated genes tested separately per cell type; universe = all genes
# tested in that cell type; GO terms with 15-500 genes (as in the paper); BH FDR < 0.05.
suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2)
})
DE  <- "/scratch/varada.sr/icm_partB/results/de"
OUT <- "/scratch/varada.sr/icm_partB/results/pathways"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cts <- trimws(read.csv(file.path(DE, "DEG_summary.csv"))$cell_type)

all_res <- list()
for (ct in cts) {
  ours <- read.csv(file.path(DE, paste0("_", gsub(" ", "_", ct), "__combined.csv")))
  sets <- list(up   = ours$gene[ours$sig & ours$logFC_cb > 0],
               down = ours$gene[ours$sig & ours$logFC_cb < 0])
  for (d in names(sets)) {
    g <- sets[[d]]
    if (length(g) < 10) { cat(sprintf("%-22s %-4s skipped (%d genes)\n", ct, d, length(g))); next }
    ego <- enrichGO(gene = g, universe = ours$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                    ont = "BP", minGSSize = 15, maxGSSize = 500,
                    pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1)
    df <- as.data.frame(ego)
    if (!nrow(df)) next
    df$cell_type <- ct; df$direction <- d
    all_res[[paste(ct, d)]] <- df
    cat(sprintf("%-22s %-4s genes=%4d  GO BP terms at FDR<0.05: %d\n",
                ct, d, length(g), sum(df$p.adjust < 0.05)))
  }
}
go  <- do.call(rbind, all_res); rownames(go) <- NULL
sig <- go[go$p.adjust < 0.05, ]
write.csv(go,  file.path(OUT, "GO_BP_enrichment_all.csv"),   row.names = FALSE)
write.csv(sig, file.path(OUT, "GO_BP_enrichment_FDR05.csv"), row.names = FALSE)

# Do the paper's themes reappear?
themes <- data.frame(
  cell_type = c("Fibroblast", "Fibroblast", "Cardiomyocyte I", "Cardiomyocyte I",
                "Endothelial I", "Endothelial I", "Endothelial II"),
  direction = c("up", "up", "up", "down", "up", "up", "up"),
  theme     = c("ECM organization", "Collagen", "Immune effector", "Metabolism",
                "Angiogenesis / proliferation", "VEGF / growth factor response",
                "Angiogenesis / proliferation"),
  pattern   = c("extracellular matrix|extracellular structure", "collagen",
                "immune effector|immune response",
                "metabolic process|mitochondri|oxidative|fatty acid|respiration",
                "angiogenesis|blood vessel|vasculature development|endothelial cell proliferation",
                "vascular endothelial growth factor|response to growth factor",
                "angiogenesis|blood vessel|vasculature development|endothelial cell proliferation"),
  stringsAsFactors = FALSE
)
themes$n_terms  <- NA; themes$best_term <- NA; themes$best_FDR <- NA
for (i in seq_len(nrow(themes))) {
  x <- sig[sig$cell_type == themes$cell_type[i] & sig$direction == themes$direction[i], ]
  x <- x[grepl(themes$pattern[i], x$Description, ignore.case = TRUE), ]
  themes$n_terms[i] <- nrow(x)
  if (nrow(x)) {
    b <- which.min(x$p.adjust)
    themes$best_term[i] <- x$Description[b]
    themes$best_FDR[i]  <- signif(x$p.adjust[b], 2)
  }
}
write.csv(themes[, -4], file.path(OUT, "paper_theme_check.csv"), row.names = FALSE)
print(themes[, -4], row.names = FALSE)

# Dot plot: top 5 terms per group for the key cell types
key <- sig[sig$cell_type %in% c("Fibroblast", "Cardiomyocyte I", "Endothelial I", "Macrophage"), ]
if (nrow(key)) {
  top <- do.call(rbind, lapply(split(key, paste(key$cell_type, key$direction)),
                               function(x) head(x[order(x$p.adjust), ], 5)))
  top$group <- paste(top$cell_type, top$direction, sep = " - ")
  top$term  <- ifelse(nchar(top$Description) > 60,
                      paste0(substr(top$Description, 1, 57), "..."), top$Description)
  p <- ggplot(top, aes(group, reorder(term, -log10(p.adjust)),
                       size = Count, colour = -log10(p.adjust))) +
    geom_point() + scale_colour_viridis_c() + theme_bw() +
    labs(x = NULL, y = NULL, colour = "-log10 FDR", size = "Genes",
         title = "GO biological processes enriched among ICM vs NF DEGs") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(OUT, "GO_BP_top_terms_dotplot.png"), p, width = 11, height = 9, dpi = 200)
}
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_pathways.txt"))