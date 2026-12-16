# Compare cell-level and patient-level Spearman correlations with TSES.

project_dir <- getwd()
tses_modules <- readRDS("modules.rds")

input_dir <- project_dir
candidate_result_dir <- file.path(project_dir, "03_results", "04_candidate_genes")
correlation_result_dir <- file.path(project_dir, "03_results", "02_correlation")
dir.create(candidate_result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(correlation_result_dir, recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(Seurat)
library(patchwork)
outfn <- file.path(input_dir, "seurat_obj_with_CIITA_TSES.rds")
seurat_obj = readRDS(outfn)
library(Seurat)
library(dplyr)
library(pbapply)
library(tidyr)

# Keep tumor epithelial cells and apply the detection-frequency filter.
tumor_epi_obj <- subset(seurat_obj, subset = Tissue == "Tumor" & MajorCellType == "Epi")

expr_mat_sc <- GetAssayData(tumor_epi_obj, assay = "RNA", layer = "data")

tses_score_sc <- tumor_epi_obj$TSES_Score

min_cells_sc <- ncol(expr_mat_sc) * 0.039
genes_to_keep <- rownames(expr_mat_sc)[rowSums(expr_mat_sc > 0) >= min_cells_sc]

table(genes_to_keep == "CIITA")

expr_mat_sc_filtered <- expr_mat_sc[genes_to_keep, ]

# Compute Spearman correlations for individual cells.
calc_spearman_sc <- function(i) {
  gene_expr <- as.numeric(expr_mat_sc_filtered[i, ])
  res <- cor.test(gene_expr, tses_score_sc, method = "spearman", exact = FALSE)
  return(data.frame(Spearman_R_sc = unname(res$estimate), P_value_sc = res$p.value))
}

cat("Computing single-cell correlations...\n")
sc_cor_list <- pblapply(1:nrow(expr_mat_sc_filtered), calc_spearman_sc)

sc_cor_df <- do.call(rbind, sc_cor_list)
sc_cor_df$Gene <- rownames(expr_mat_sc_filtered)
sc_cor_df$FDR_sc <- p.adjust(sc_cor_df$P_value_sc, method = "BH")

# Apply the single-cell FDR and correlation thresholds.
candidate_genes_df <- sc_cor_df %>%
  filter(FDR_sc < 0.05 & abs(Spearman_R_sc) > 0.1)

cat("Single-cell screen retained", nrow(candidate_genes_df), "candidate genes.\n")

# Aggregate metadata and expression by patient for validation.
Ident_meta <- tumor_epi_obj@meta.data %>%
  group_by(Ident) %>%
  summarise(
    Mean_TSES_Score = mean(TSES_Score, na.rm = TRUE),
    n_cells = n()
  ) %>%
  filter(n_cells >= 20)

valid_Idents <- Ident_meta$Ident

candidate_genes <- candidate_genes_df$Gene

pseudobulk_expr_list <- lapply(valid_Idents, function(p) {
  cells_p <- colnames(tumor_epi_obj)[tumor_epi_obj$Ident == p]
  rowMeans(expr_mat_sc_filtered[candidate_genes, cells_p, drop = FALSE])
})

pb_expr_mat <- do.call(cbind, pseudobulk_expr_list)
colnames(pb_expr_mat) <- valid_Idents

Ident_meta <- Ident_meta[match(colnames(pb_expr_mat), Ident_meta$Ident), ]
tses_score_pb <- Ident_meta$Mean_TSES_Score

# Retest candidate genes in the pseudobulk profiles.
calc_spearman_pb <- function(i) {
  gene_expr_pb <- as.numeric(pb_expr_mat[i, ])
  res <- cor.test(gene_expr_pb, tses_score_pb, method = "spearman", exact = FALSE)
  return(data.frame(Spearman_R_pb = unname(res$estimate), P_value_pb = res$p.value))
}

cat("Validating correlations in pseudobulk profiles...\n")
pb_cor_list <- pblapply(1:nrow(pb_expr_mat), calc_spearman_pb)

pb_cor_df <- do.call(rbind, pb_cor_list)
pb_cor_df$Gene <- rownames(pb_expr_mat)

final_results <- merge(candidate_genes_df, pb_cor_df, by = "Gene")

robust_genes <- final_results %>%
  filter(P_value_pb < 0.05 & sign(Spearman_R_sc) == sign(Spearman_R_pb)) %>%
  arrange(desc(abs(Spearman_R_pb)))

cat("Pseudobulk validation retained", nrow(robust_genes), "robust genes.\n")

head(robust_genes, 10)

write.csv(final_results, file = file.path(candidate_result_dir, "TSES_Score_Robust_Genes_Results.csv"), row.names = FALSE)
write.csv(robust_genes, file = file.path(candidate_result_dir, "TSES_Score_Robust_Genes_Final.csv"), row.names = FALSE)

# Exclude scoring genes from the ranked candidates.
tses_modules_genes =  unique(unlist(tses_modules))

library(ggplot2)
library(ggrepel)
library(dplyr)

# Classify genes by concordance between cell and patient estimates.
plot_data <- final_results %>%
  mutate(
    Significance = case_when(
      P_value_pb < 0.05 & Spearman_R_sc > 0 & Spearman_R_pb > 0 ~ "Robust Positive",
      P_value_pb < 0.05 & Spearman_R_sc < 0 & Spearman_R_pb < 0 ~ "Robust Negative",
      TRUE ~ "Not Significant in PB"
    )
  )

plot_data =   plot_data[!plot_data$Gene %in% tses_modules_genes,]
saveRDS(plot_data, "ranked_candidates.rds")
table(plot_data$Gene %in% tses_modules_genes)

top_pos_genes <- plot_data %>%
  filter(Significance == "Robust Positive") %>%
  arrange(desc(Spearman_R_pb)) %>%
  slice_head(n = 5)

top_neg_genes <- plot_data %>%
  filter(Significance == "Robust Negative") %>%
  arrange(Spearman_R_pb) %>%
  slice_head(n = 5)

label_data <- bind_rows(top_pos_genes, top_neg_genes)

ggplot(plot_data, aes(x = Spearman_R_sc, y = Spearman_R_pb, color = Significance)) +
  geom_point(alpha = 0.7, size = 1.5) +

  scale_color_manual(values = c(
    "Robust Positive" = "#E64B35",
    "Robust Negative" = "#4DBBD5",
    "Not Significant in PB" = "#CCCCCC"
  )) +

  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", alpha = 0.8) +

  geom_text_repel(
    data = label_data,
    aes(label = Gene),
    color = "black",
    size = 3.5,
    fontface = "italic",
    box.padding = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf,
    segment.color = "grey50"
  ) +

  labs(
    title = "Two-Level Spearman Correlation with TSES",
    subtitle = "Single-cell level (X-axis) vs. Patient pseudobulk level (Y-axis)",
    x = "Single-cell Spearman R",
    y = "Patient Pseudobulk Spearman R",
    color = "Gene Status"
  ) +

  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "grey30"),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave(file.path(correlation_result_dir, "Spearman_Correlation_Plot.pdf"), width = 6, height =5, dpi = 300)

library(ggplot2)
library(ggrepel)
library(dplyr)

P_threshold <- 0.05
R_threshold <- 0.3

volcano_data <- pb_cor_df %>%
  mutate(logP = -log10(P_value_pb)) %>%
  mutate(

# Classify the pseudobulk associations for the volcano plot.
    Significance = case_when(
      P_value_pb < P_threshold & Spearman_R_pb > R_threshold  ~ "Significant Positive",
      P_value_pb < P_threshold & Spearman_R_pb < -R_threshold ~ "Significant Negative",
      TRUE ~ "Not Significant"
    )
  )

volcano_data =   volcano_data[!volcano_data$Gene %in% tses_modules_genes,]
table(volcano_data$Gene %in% tses_modules_genes)

top_pos <- volcano_data %>%
  filter(Significance == "Significant Positive") %>%
  arrange(P_value_pb, desc(Spearman_R_pb)) %>%
  slice_head(n =5)

top_neg <- volcano_data %>%
  filter(Significance == "Significant Negative") %>%
  arrange(P_value_pb, Spearman_R_pb) %>%
  slice_head(n = 5)

label_data <- bind_rows(top_pos, top_neg)

ggplot(volcano_data, aes(x = Spearman_R_pb, y = logP, color = Significance)) +
  geom_point(alpha = 0.8, size = 1.5) +

  scale_color_manual(values = c(
    "Significant Positive" = "#E64B35",
    "Significant Negative" = "#4DBBD5",
    "Not Significant" = "#CCCCCC"
  )) +

  geom_vline(xintercept = c(-R_threshold, R_threshold), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(P_threshold), linetype = "dashed", color = "grey50") +

  geom_text_repel(
    data = label_data,
    aes(label = Gene),
    size = 4,
    fontface = "italic",
    color = "black",
    box.padding = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf,
    segment.color = "grey50"
  ) +

  labs(
    title = "Patient-level Pseudobulk Correlation with TSES_Score",
    x = "Spearman Correlation Coefficient (R)",
    y = expression(-log[10]("P-value")),
    color = "Gene Status"
  ) +

  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave(file.path(correlation_result_dir, "Patient-level Pseudobulk Correlation with TSES_Score_Plot.pdf"),  width = 6.5, height = 3, dpi = 300)

# Inspect individual module associations.

library(Seurat)
library(dplyr)
library(tidyr)

target_genes <- c("GBP4", "PARP14", "CIITA", "APOL6", "DTX3L",
                  "HLA-DPB1", "RNF213", "SAMHD1", "BTN3A2", "XAF1")
target_modules <- c("MHC_I", "MHC_II", "Antigen_Processing", "Chemotaxis", "Inflammation")

module_pb <- seurat_obj@meta.data %>%
  group_by(Ident) %>%
  summarise(
    across(all_of(target_modules), \(x) mean(x, na.rm = TRUE)),
    n_cells = n()
  ) %>%
  filter(n_cells >= 20)

valid_idents <- module_pb$Ident

expr_sc <- LayerData(seurat_obj, assay = "RNA", layer = "data")

expr_sc_sub <- expr_sc[target_genes, ]

gene_pb_list <- lapply(valid_idents, function(id) {
  cells <- colnames(seurat_obj)[seurat_obj$Ident == id]
  rowMeans(expr_sc_sub[, cells, drop = FALSE])
})

gene_pb <- do.call(rbind, gene_pb_list)
rownames(gene_pb) <- valid_idents

module_mat <- as.data.frame(module_pb)[, target_modules]
rownames(module_mat) <- module_pb$Ident

cor_results_list <- list()

for (g in target_genes) {
  for (m in target_modules) {
    g_expr <- gene_pb[, g]
    m_score <- module_mat[, m]

    test <- cor.test(g_expr, m_score, method = "spearman", exact = FALSE)

    cor_results_list[[length(cor_results_list) + 1]] <- data.frame(
      Gene = g,
      Module = m,
      Spearman_R = unname(test$estimate),
      P_value = test$p.value
    )
  }
}

cor_results_df <- do.call(rbind, cor_results_list)

cor_results_df <- cor_results_df %>%
  mutate(
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01  ~ "**",
      P_value < 0.05  ~ "*",
      TRUE ~ ""
    )
  )

head(cor_results_df)

library(ggplot2)

cor_results_df$Gene <- factor(cor_results_df$Gene, levels = rev(target_genes))
cor_results_df$Module <- factor(cor_results_df$Module, levels = target_modules)

ggplot(cor_results_df, aes(x = Module, y = Gene, fill = Spearman_R)) +
  geom_tile(color = "white", size = 0.5) +

  geom_text(aes(label = Significance), color = "black", size = 5, vjust = 0.7) +

  scale_fill_gradient2(
    low = "#5353A9", mid = "white", high = "#DD6C6C", midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman R"
  ) +

  labs(
    title = "Ident-level Correlation: Top 10 Genes vs TSES Modules",
    x = "TSES Modules",
    y = "Candidate Genes"
  ) +

  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 11, face = "italic", color = "black"),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )
ggsave(file.path(correlation_result_dir, "Top 10 Genes vs TSES Modules-Ident_level_Correlation_Heatmap2.pdf"), width = 4, height = 4, dpi = 300)

library(dplyr)
library(ggplot2)

target_modules <- c("MHC_I", "MHC_II", "Antigen_Processing", "Chemotaxis", "Inflammation")

ident_pb <- seurat_obj@meta.data %>%
  group_by(Ident) %>%
  summarise(
    CIITA_Expr_mean = mean(CIITA_Expr, na.rm = TRUE),
    across(all_of(target_modules), \(x) mean(x, na.rm = TRUE)),
    n_cells = n()
  ) %>%
  filter(n_cells >= 20)

cor_ciita_list <- lapply(target_modules, function(m) {
  test <- cor.test(ident_pb$CIITA_Expr_mean, ident_pb[[m]], method = "spearman", exact = FALSE)

  data.frame(
    Module = m,
    Spearman_R = unname(test$estimate),
    P_value = test$p.value
  )
})

cor_ciita_df <- do.call(rbind, cor_ciita_list)

cor_ciita_df <- cor_ciita_df %>%
  mutate(
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01  ~ "**",
      P_value < 0.05  ~ "*",
      TRUE ~ "ns" # not significant
    )
  )

cor_ciita_df$Module <- reorder(cor_ciita_df$Module, cor_ciita_df$Spearman_R)

ggplot(cor_ciita_df, aes(x = Spearman_R, y = Module, fill = Spearman_R)) +

  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", size = 0.8) +

  geom_col(width = 0.6, color = "black", alpha = 0.85) +

  geom_text(aes(
    label = Significance,
    x = ifelse(Spearman_R > 0, Spearman_R + 0.05, Spearman_R - 0.05)
  ), vjust = 0.7, size = 6, color = "black") +

  scale_fill_gradient2(
    low = "#5353A9", mid = "white", high = "#DD6C6C", midpoint = 0,
    limits = c(-1, 1), name = "Spearman R"
  ) +

  coord_cartesian(xlim = c(min(cor_ciita_df$Spearman_R) - 0.15, max(cor_ciita_df$Spearman_R) + 0.15)) +

  labs(
    title = "Correlation of CIITA Expression with TSES Modules",
    subtitle = "Patient pseudobulk level",
    x = "Spearman Correlation Coefficient (R)",
    y = "TSES Modules"
  ) +

  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "grey40"),
    axis.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    legend.position = "right"
  )

ggsave(file.path(correlation_result_dir, "CIITA_TSES_5modules_correlation Patient pseudobulk level.pdf"), width = 5.2, height = 3)
