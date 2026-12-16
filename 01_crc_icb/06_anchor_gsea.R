# Test pathway enrichment for genes ranked against each anchor.

project_dir <- getwd()

# GSEA
library(Seurat)
library(dplyr)
library(tidyr)
library(clusterProfiler)
library(msigdbr)
library(ggplot2)

input_dir <- project_dir
gsea_result_dir <- file.path(project_dir, "03_results", "03_gsea")
dir.create(gsea_result_dir, recursive = TRUE, showWarnings = FALSE)

if (!exists("seurat_obj")) {
  seurat_obj <- readRDS(file.path(input_dir, "seurat_obj_with_CIITA_TSES.rds"))
}

# Restrict the analysis to epithelial cells in tumor samples.
tumor_epi_obj <- subset(seurat_obj, subset = Tissue == "Tumor" & MajorCellType == "Epi")

expr_sc <- LayerData(tumor_epi_obj, assay = "RNA", layer = "data")
min_cells <- ncol(expr_sc) *  0.039
genes_keep <- rownames(expr_sc)[rowSums(expr_sc > 0) >= min_cells]
expr_sc_filtered <- expr_sc[genes_keep, ]

# Average normalized expression within each eligible patient.
Ident_counts <- table(tumor_epi_obj$Ident)
valid_Idents <- names(Ident_counts[Ident_counts >= 20])

pb_list <- lapply(valid_Idents, function(p) {
  cells_p <- colnames(tumor_epi_obj)[tumor_epi_obj$Ident == p]
  rowMeans(expr_sc_filtered[, cells_p, drop = FALSE])
})

pb_matrix <- do.call(cbind, pb_list)
colnames(pb_matrix) <- valid_Idents

library(clusterProfiler)

gmt_path <- "h.all.v2026.1.Hs.symbols.gmt"
h_gene_sets <- read.gmt(gmt_path)

head(h_gene_sets)

# Run Hallmark enrichment separately for each anchor.
anchor_genes <- c("GBP4", "PARP14", "CIITA")

gsea_results_list <- list()

for (anchor in anchor_genes) {
  cat("Processing anchor gene", anchor, "...\n")

  anchor_expr <- as.numeric(pb_matrix[anchor, ])

  cor_vec <- apply(pb_matrix, 1, function(gene_expr) {
    cor(gene_expr, anchor_expr, method = "spearman")
  })

  cor_vec <- na.omit(cor_vec)
  cor_vec <- cor_vec[names(cor_vec) != anchor]

  gene_list <- sort(cor_vec, decreasing = TRUE)

  set.seed(123)
  gsea_res <- GSEA(
    geneList     = gene_list,
    TERM2GENE    = h_gene_sets,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose      = FALSE
  )

  if (nrow(gsea_res@result) > 0) {
    res_df <- as.data.frame(gsea_res@result) %>%
      mutate(Anchor = anchor)
    gsea_results_list[[anchor]] <- res_df
  }
}

combined_gsea_df <- do.call(rbind, gsea_results_list)

# Export the enrichment table and plot normalized enrichment scores.
write.csv(combined_gsea_df, file = file.path(gsea_result_dir, "anchor_GSEA_results_anchor_genes.csv"), row.names = FALSE)

plot_data <- combined_gsea_df %>%
  mutate(ID = gsub("HALLMARK_", "", ID)) %>%
  filter(p.adjust < 0.05)

top_pathways <- plot_data %>%
  group_by(ID) %>%
  summarise(max_abs_NES = max(abs(NES))) %>%
  arrange(desc(max_abs_NES)) %>%
  slice_head(n = 20) %>%
  pull(ID)

plot_data_sub <- plot_data %>% filter(ID %in% top_pathways)

plot_data_sub$Anchor <- factor(plot_data_sub$Anchor, levels = anchor_genes)

ggplot(plot_data_sub, aes(x = Anchor, y = reorder(ID, NES), size = -log10(p.adjust), color = NES)) +
  geom_point() +

  scale_color_gradient2(
    low = "#5353A9", mid = "white", high = "#DD6C6C", midpoint = 0,
    name = "GSEA NES"
  ) +

  scale_size_continuous(range = c(3, 8), name = expression(-log[10]("FDR"))) +

  labs(
    title = "Functional Profile Comparison: GBP4 vs PARP14 vs CIITA",
    subtitle = "GSEA based on Ident Pseudobulk Spearman Correlation",
    x = "Anchor Gene",
    y = "Hallmark Pathways"
  ) +

  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "grey30"),
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title = element_text(face = "bold", size = 12),
    panel.grid.major = element_line(color = "grey92")
  )

ggsave(file.path(gsea_result_dir, "anchor_GSEA_NES_Dotplot.pdf"), width = 6, height = 6, dpi = 300)
