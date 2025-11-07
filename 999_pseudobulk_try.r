library(Seurat)
library(scuttle)
library(SingleCellExperiment)

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(ggplot2)
  library(pheatmap)
  library(tidyr); library(dplyr)
  library(limma)
})


cond_2_1 <- readRDS("105_integrate_samples_within_conditions/105_seurat_integrated_condition_2_1_pipeline_complete.RDS")
cond_3_1 <- readRDS("105_integrate_samples_within_conditions/105_seurat_integrated_condition_3_1_pipeline_complete.RDS")


seu_all <- merge(cond_2_1, y = cond_3_1, project = "cond_2_1_vs_cond_3_1")
DefaultAssay(seu_all) <- "RNA"

seu_all$condition <- factor(seu_all$condition, levels = c("condition_2_1","condition_3_1"))
seu_all$cond_code <- plyr::mapvalues(seu_all$condition,
                                     from = c("condition_2_1","condition_3_1"),
                                     to   = c("C21","C31"))
seu_all$sample_id <- factor(
  seu_all$sample_id,
  levels = c("2_2_1","2_3_1","3_2_1","3_3_1","4_2_1","4_3_1","5_2_1","5_3_1")
)



pb <- AggregateExpression(
  seu_all,
  assays = "RNA",
  slot = "counts",
  group.by = c("cond_code","sample_id"),
  return.seurat = FALSE
)

mat <- pb$RNA

# --- Build sample table robustly (regex, not naive split on "_") ---
samp <- data.frame(sample = colnames(mat))
samp$cond_code  <- sub("^(C21|C31)_.*$", "\\1", samp$sample)
samp$sample_id  <- sub("^(C21|C31)_", "",  samp$sample)
samp$cond_code  <- factor(samp$cond_code, levels = c("C21","C31"))
samp$sample_id  <- factor(samp$sample_id)

print(table(samp$cond_code))
stopifnot(nlevels(samp$cond_code) == 2)

################################ DESEQ
# ---------------- DESeq2 core ----------------
# Keep DESeq2 happy: integers, sensible prefilter
dds <- DESeqDataSetFromMatrix(countData = round(mat),
                              colData   = samp,
                              design    = ~ cond_code)

# Prefilter low counts (light)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

dds <- DESeq(dds)  # fits size factors, dispersions, NB GLM

res <- results(dds, name = "cond_code_C31_vs_C21", alpha = 0.05)
res <- lfcShrink(dds, coef = "cond_code_C31_vs_C21", type = "apeglm")  # shrunk LFCs

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df |> arrange(padj, desc(abs(log2FoldChange)))

sig_deseq <- subset(res_df, !is.na(padj) & padj <= 0.05)

vsd <- vst(dds, blind = TRUE)  # blind ok for quick QC here
p <- plotPCA(vsd, intgroup = "sample_id") + ggtitle("PCA (VST)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top") +
  # Add the sample_id next to the points
  geom_text(aes(label = sample_id), hjust = 1.5, vjust = 0.5)
p <- plotPCA(vsd, intgroup = "cond_code") + ggtitle("PCA (VST)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top") +
  # Add the cond_code next to the points
  geom_text(aes(label = cond_code), hjust = 1.5, vjust = 0.5)

plotDispEsts(dds)

DESeq2::plotMA(res, ylim = c(-5,5))

dists <- dist(t(assay(vsd)))
dist_mat <- as.matrix(dists)
rownames(dist_mat) <- colnames(vsd)
colnames(dist_mat) <- colnames(vsd)
pheatmap(dist_mat, main="Sample distances (VST)")

vsn::meanSdPlot(assay(vsd))

vol <- res_df |>
  mutate(sig = !is.na(padj) & padj <= 0.05)

ggplot(vol, aes(x = log2FoldChange, y = -log10(padj), color = sig)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Volcano (DESeq2, shrunk LFC)",
       x = "log2FC (C31 vs C21)", y = "-log10(FDR)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

hist(res_df$pvalue, breaks = 50, main = "P-value histogram (DESeq2)", xlab = "p")

top_genes <- res_df |> filter(!is.na(padj))  |> arrange(padj) |> head(40) |> pull(gene)
mat_vst <- assay(vsd)[top_genes, , drop=FALSE]
ann <- data.frame(cond_code = colData(vsd)$cond_code)
rownames(ann) <- colnames(vsd)
pheatmap(mat_vst, scale="row", annotation_col=ann,
         show_rownames=TRUE, main="Top DE genes (VST, row-scaled)")

top6 <- head(top_genes, 6)
for(g in top6){
  print(plotCounts(dds, gene=g, intgroup="cond_code", returnData=FALSE))
}



