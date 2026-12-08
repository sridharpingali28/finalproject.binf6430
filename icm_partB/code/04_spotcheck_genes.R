# Spot-check genes named in Simonson et al. 2023 (DE results section)
suppressPackageStartupMessages(library(readxl))
DE  <- "/scratch/varada.sr/icm_partB/results/de"
S4F <- "/scratch/varada.sr/icm_partB/paper_tables/NIHMS1878882-supplement-9.xlsx"
OUT <- "/scratch/varada.sr/icm_partB/results/compare_S4"

check <- data.frame(
  cell_type = c(rep("Fibroblast", 6), rep("Cardiomyocyte I", 4), rep("Macrophage", 2)),
  gene      = c("NTM", "ANO1", "THBS4", "AEBP1", "COL14A1", "VCAN",
                "PLCE1", "AZGP1", "CALCOCO2", "ARHGAP1",
                "ABCA9", "CD163L1"),
  stringsAsFactors = FALSE
)

s4 <- as.data.frame(read_excel(S4F, skip = 1))
names(s4)[c(1, 4, 15, 17, 18, 20)] <- c("gene", "cell_type", "paper_logFC_cb", "paper_FDR_cb",
                                        "paper_logFC_cr", "paper_FDR_cr")
s4 <- s4[!is.na(s4$cell_type), ]

rows <- lapply(seq_len(nrow(check)), function(i) {
  ct <- check$cell_type[i]; g <- check$gene[i]
  ours <- read.csv(file.path(DE, paste0("_", gsub(" ", "_", ct), "__combined.csv")))
  o <- ours[ours$gene == g, ]
  p <- s4[s4$cell_type == ct & s4$gene == g, ]
  data.frame(
    cell_type     = ct,
    gene          = g,
    paper_logFC   = if (nrow(p)) round(as.numeric(p$paper_logFC_cb), 2) else NA,
    paper_FDR     = if (nrow(p)) signif(as.numeric(p$paper_FDR_cb), 2) else NA,
    our_logFC     = if (nrow(o)) round(o$logFC_cb, 2) else NA,
    our_FDR_cb    = if (nrow(o)) signif(o$adj.P.Val_cb, 2) else NA,
    our_FDR_cr    = if (nrow(o)) signif(o$adj.P.Val_cr, 2) else NA,
    sig_in_ours   = if (nrow(o)) o$sig else NA,
    direction     = if (nrow(o)) ifelse(o$logFC_cb > 0, "up in ICM", "down in ICM") else NA
  )
})
spot <- do.call(rbind, rows)
write.csv(spot, file.path(OUT, "spotcheck_named_genes.csv"), row.names = FALSE)
print(spot, row.names = FALSE)