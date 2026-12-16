# Explore the sensitivity of TSES to candidate gene sets.

library(Seurat)
library(dplyr)
tumor_epi <- readRDS("seurat_obj_with_CIITA_TSES.rds")
tses_modules <- readRDS("modules.rds")

candidate_genes =  unique(unlist(tses_modules))

# Compare detection rates and expression across candidate genes.

library(Matrix)
library(dplyr)

library(Seurat)
library(Matrix)
library(dplyr)

tumor_epi_I  = tumor_epi[,tumor_epi$Treatment  == "I"]

expr_mat <- GetAssayData(
  object = tumor_epi_I,
  assay = DefaultAssay(tumor_epi_I),
  layer = "data"
)

expr_mat <- expr_mat[candidate_genes, , drop = FALSE]

gene_qc_tumor <- data.frame(
  gene = rownames(expr_mat),
  pct_expr_tumor_epi_I = Matrix::rowMeans(expr_mat > 0) * 100,
  avg_expr_tumor_epi_I = Matrix::rowMeans(expr_mat),
  stringsAsFactors = FALSE
)

gene_qc_tumor <- gene_qc_tumor %>%
  arrange(desc(pct_expr_tumor_epi_I))

gene_qc_tumor

# Inspect correlations with the CIITA and MHC-II axis.

sample_col <- "Ident"
period_col <- "Treatment"
response_col <- "Response"

meta_df <- tumor_epi_I[[]]
meta_df$Response = factor(meta_df$Response ,levels = c( 'CR', 'PR' ,'SD' ))

expr_df <- as.data.frame(t(as.matrix(expr_mat)))

expr_df[[sample_col]] <- meta_df[[sample_col]]
expr_df[[period_col]] <- meta_df[[period_col]]

sample_expr <- expr_df %>%
  group_by(across(all_of(c(sample_col, period_col)))) %>%
  summarise(
    across(
      all_of(candidate_genes),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

anchor_genes <- intersect(
  c("CIITA", "HLA-DRA", "HLA-DPA1", "HLA-DPB1", "TAP1", "STAT1"),
  colnames(sample_expr)
)

cor_to_anchor <- lapply(candidate_genes, function(g) {
  if (!g %in% colnames(sample_expr)) {
    return(NULL)
  }

  vals <- sapply(anchor_genes, function(anchor) {
    suppressWarnings(
      cor(
        sample_expr[[g]],
        sample_expr[[anchor]],
        method = "spearman",
        use = "pairwise.complete.obs"
      )
    )
  })

  data.frame(
    gene = g,
    mean_cor_to_anchor = mean(vals, na.rm = TRUE),
    min_cor_to_anchor = min(vals, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
})

cor_to_anchor <- bind_rows(cor_to_anchor) %>%
  arrange(desc(mean_cor_to_anchor))

cor_to_anchor

genes_pass_anchor_cor <- cor_to_anchor %>%
  filter(mean_cor_to_anchor >= 0.1) %>%
  pull(gene)

genes_pass_anchor_cor

# Use direction checks for exploration only. Selection on the response can overfit this cohort.

library(dplyr)

sample_col <- "Ident"
period_col <- "Treatment"
response_col <- "Response"

response_df <- response_df %>%
  mutate(
    Response = as.character(Response),
    response_binary = case_when(
      Response %in% c("CR", "PR") ~ "R",
      Response %in% c("SD", "PD") ~ "NR",
      TRUE ~ NA_character_
    ),
    response_binary = factor(response_binary, levels = c("NR", "R"))
  )

sample_expr_resp <- sample_expr %>%
  left_join(
    response_df %>%
      select(
        all_of(c(sample_col, period_col)),
        response_binary
      ) %>%
      distinct(),
    by = c(sample_col, period_col)
  )

# CR / PR = R

# Compare expression direction across response groups.
gene_response_stats <- lapply(candidate_genes, function(g) {

  if (!g %in% colnames(sample_expr_resp)) {
    return(NULL)
  }

  df <- sample_expr_resp %>%
    select(
      gene_expr = all_of(g),
      response_binary
    ) %>%
    filter(
      !is.na(response_binary),
      !is.na(gene_expr)
    )

  if (length(unique(df$response_binary)) < 2) {
    return(NULL)
  }

  r_vals <- df %>%
    filter(response_binary == "R") %>%
    pull(gene_expr)

  nr_vals <- df %>%
    filter(response_binary == "NR") %>%
    pull(gene_expr)

  if (length(r_vals) < 2 | length(nr_vals) < 2) {
    return(NULL)
  }

  wt <- wilcox.test(r_vals, nr_vals)

  data.frame(
    gene = g,
    n_R = length(r_vals),
    n_NR = length(nr_vals),
    mean_R = mean(r_vals, na.rm = TRUE),
    mean_NR = mean(nr_vals, na.rm = TRUE),
    median_R = median(r_vals, na.rm = TRUE),
    median_NR = median(nr_vals, na.rm = TRUE),
    logFC_R_vs_NR = mean(r_vals, na.rm = TRUE) - mean(nr_vals, na.rm = TRUE),
    median_diff_R_vs_NR = median(r_vals, na.rm = TRUE) - median(nr_vals, na.rm = TRUE),
    p_value = wt$p.value,
    stringsAsFactors = FALSE
  )
})

gene_response_stats <- bind_rows(gene_response_stats) %>%
  arrange(desc(logFC_R_vs_NR))

gene_response_stats

genes_wrong_direction <- gene_response_stats %>%
  filter(logFC_R_vs_NR < 0) %>%
  pull(gene)

genes_wrong_direction

sample_expr_resp <- sample_expr_resp %>%
  left_join(
    response_df %>%
      mutate(
        response_score = case_when(
          Response == "SD" ~ 0,
          Response == "PR" ~ 1,
          Response == "CR" ~ 2,
          TRUE ~ NA_real_
        )
      ) %>%
      select(
        all_of(c(sample_col, period_col)),
        response_score
      ) %>%
      distinct(),
    by = c(sample_col, period_col)
  )

gene_response_ordinal_stats <- lapply(candidate_genes, function(g) {

  if (!g %in% colnames(sample_expr_resp)) {
    return(NULL)
  }

  df <- sample_expr_resp %>%
    select(
      gene_expr = all_of(g),
      response_score
    ) %>%
    filter(
      !is.na(response_score),
      !is.na(gene_expr)
    )

  if (nrow(df) < 5) {
    return(NULL)
  }

  ct <- suppressWarnings(
    cor.test(
      df$gene_expr,
      df$response_score,
      method = "spearman",
      exact = FALSE
    )
  )

  data.frame(
    gene = g,
    spearman_rho_response = unname(ct$estimate),
    spearman_p_value = ct$p.value,
    stringsAsFactors = FALSE
  )
})

gene_response_ordinal_stats <- bind_rows(gene_response_ordinal_stats) %>%
  arrange(desc(spearman_rho_response))

gene_response_ordinal_stats

gene_response_stats_combined <- gene_response_stats %>%
  left_join(
    gene_response_ordinal_stats,
    by = "gene"
  ) %>%
  arrange(desc(logFC_R_vs_NR))

gene_response_stats_combined

genes_wrong_direction <- gene_response_stats_combined %>%
  filter(
   # logFC_R_vs_NR < 0,
    spearman_rho_response < 0
  ) %>%
  pull(gene)

genes_wrong_direction

tses_modules <- list(
  MHC_I = c("TAP1", "TAP2", "PSMB8", "PSMB9"),
  MHC_II = c("HLA-DPA1","HLA-DRA",  "CD74"),
  Antigen_Processing = c("CALR", "CANX", "PDIA3",  "ERAP2", "HSPA5"),
  Chemotaxis = c("CXCL9","CXCL11", "CCL5"),
  Inflammation = c("STAT1", "IRF1", "IFI16", "ISG15", "GBP1", "JAK1")
)
