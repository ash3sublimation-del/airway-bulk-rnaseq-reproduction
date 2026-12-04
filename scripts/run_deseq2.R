library(airway)
library(DESeq2)
library(ggplot2)

data("airway", package = "airway")
samples <- read.delim("metadata/samples.tsv", stringsAsFactors = FALSE)
sample_order <- match(colnames(airway), samples$run_accession)
stopifnot(
  ncol(airway) == nrow(samples),
  anyDuplicated(samples$run_accession) == 0L,
  !anyNA(sample_order),
  identical(as.character(airway$cell), samples$cell[sample_order]),
  identical(as.character(airway$dex), samples$dex[sample_order])
)

output <- "results/reproduced/deseq2"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
airway$dex <- factor(airway$dex, levels = c("untrt", "trt"))
dds <- DESeq(DESeqDataSet(airway, design = ~ cell + dex))
res <- results(dds, name = "dex_trt_vs_untrt", alpha = 0.05)

tab <- as.data.frame(res[order(res$padj), ])
tab <- data.frame(gene_id = rownames(tab), tab)
write.table(tab, file.path(output, "airway_dex_vs_untrt.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

gene <- "ENSG00000103196"
sig <- !is.na(res$padj) & res$padj < 0.05
metrics <- data.frame(
  metric = c("samples", "gene_rows", "nonzero_genes", "adjusted_pvalue_available",
             "independent_filter_threshold", "upregulated", "downregulated",
             "CRISPLD2_log2_fold_change", "CRISPLD2_adjusted_pvalue"),
  value = c(ncol(dds), nrow(dds), sum(res$baseMean > 0), sum(!is.na(res$padj)),
            S4Vectors::metadata(res)$filterThreshold,
            sum(sig & res$log2FoldChange > 0), sum(sig & res$log2FoldChange < 0),
            res[gene, "log2FoldChange"], res[gene, "padj"])
)
write.table(metrics, file.path(output, "summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(summary(res))

pdf(file.path(output, "airway_dex_MA.pdf"), width = 8, height = 6)
plotMA(res, alpha = 0.05, main = "Dexamethasone vs untreated")
invisible(dev.off())

paired <- data.frame(
  donor = dds$cell,
  treatment = dds$dex,
  count = as.numeric(counts(dds, normalized = TRUE)[gene, ])
)
write.table(paired, file.path(output, "CRISPLD2_normalized_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
plot <- ggplot(paired, aes(treatment, count, group = donor, color = donor)) +
  geom_line() +
  geom_point(size = 3) +
  labs(title = "CRISPLD2", x = NULL, y = "Normalized count", color = "Donor") +
  theme_minimal()
ggsave(file.path(output, "CRISPLD2_paired.pdf"), plot, width = 7, height = 5)
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
