# Differential expression with edgeR and DESeq2 on the same samples and genes.
suppressPackageStartupMessages({
  library(Biobase); library(edgeR); library(DESeq2); library(ggplot2)
})
load("data/modencodefly.eset.rda")
dir.create("results", showWarnings = FALSE)

# For each comparison the first level is the reference:
# a positive log2 fold change means higher in the second group.
comparisons <- list(
  embryo_late_vs_early = c("Embryos0002", "Embryos2022"),
  adult_male_vs_female = c("adultfemale5d", "adultmale5d")
)
alpha <- 0.01

run_comparison <- function(name, groups) {
  keep <- pData(modencodefly.eset)$stage %in% groups
  counts <- exprs(modencodefly.eset)[, keep]
  group <- factor(as.character(pData(modencodefly.eset)$stage[keep]), levels = groups)

  # Remove genes with too few reads to test; both tools then see the same genes
  counts <- counts[filterByExpr(counts, group = group), ]

  # edgeR quasi-likelihood pipeline with TMM normalisation
  design <- model.matrix(~ group)
  y <- calcNormFactors(DGEList(counts, group = group))
  y <- estimateDisp(y, design)
  er <- topTags(glmQLFTest(glmQLFit(y, design), coef = 2), n = Inf)$table

  # DESeq2 Wald test
  dds <- DESeqDataSetFromMatrix(counts, data.frame(group = group), ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  ds <- as.data.frame(results(dds, contrast = c("group", groups[2], groups[1]), alpha = alpha))

  er_sig <- rownames(er)[er$FDR < alpha]
  ds_sig <- rownames(ds)[which(ds$padj < alpha)]
  both <- intersect(er_sig, ds_sig)

  out <- data.frame(gene_id = rownames(ds),
                    edgeR_log2FC = er[rownames(ds), "logFC"],
                    edgeR_FDR = er[rownames(ds), "FDR"],
                    DESeq2_log2FC = ds$log2FoldChange,
                    DESeq2_padj = ds$padj)
  write.csv(out[order(out$DESeq2_padj), ], file.path("results", paste0(name, ".csv")), row.names = FALSE)

  out$call <- ifelse(out$gene_id %in% both & abs(out$DESeq2_log2FC) >= 1,
                     "significant in both, |log2FC| >= 1", "other")
  p <- ggplot(out[!is.na(out$DESeq2_padj), ],
              aes(DESeq2_log2FC, -log10(pmax(DESeq2_padj, 1e-300)), colour = call)) +
    geom_point(size = 0.6, alpha = 0.5) +
    scale_colour_manual(values = c("other" = "grey70", "significant in both, |log2FC| >= 1" = "#2166ac")) +
    labs(title = paste(groups[2], "vs", groups[1]), x = "log2 fold change (DESeq2)",
         y = "-log10 adjusted p-value (capped at 300)", colour = NULL) +
    theme_minimal() + theme(legend.position = "bottom")
  ggsave(file.path("results", paste0(name, "_volcano.png")), p, width = 7, height = 5, dpi = 150, bg = "white")

  data.frame(comparison = name, samples_per_group = paste(table(group), collapse = " / "),
             genes_tested = nrow(counts), edgeR = length(er_sig), DESeq2 = length(ds_sig),
             both = length(both),
             both_2fold = sum(out$call != "other", na.rm = TRUE),
             log2FC_correlation = round(cor(out$edgeR_log2FC, out$DESeq2_log2FC, use = "complete.obs"), 3))
}

summary_table <- do.call(rbind, Map(run_comparison, names(comparisons), comparisons))
write.csv(summary_table, "results/summary.csv", row.names = FALSE)
print(summary_table, row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
