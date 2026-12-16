# Standardize expression within each cancer type and compute TCGA TSES.

library(tidyverse)
library(ggplot2)
library(ggpubr)
library(TCGAplot)
library(patchwork)

tpm = readRDS("all_cancers_tpm_data.rds")

all_cancers_meta <- readRDS("all_cancers_meta.rds")

# Specify the scoring genes for the TCGA cohorts.
tses_modules <- list(
  MHC_I = c("TAP1", "TAP2", "PSMB8", "PSMB9"),
  MHC_II = c("HLA-DPA1","HLA-DRA",  "CD74"),
  Antigen_Processing = c("CALR", "CANX", "PDIA3",  "ERAP2", "HSPA5"),
  Chemotaxis = c("CXCL9","CXCL11", "CCL5"),
  Inflammation = c("STAT1", "IRF1", "IFI16", "ISG15", "GBP1", "JAK1")
)

library(dplyr)
library(tibble)

expr_df <- tpm
meta_df <- all_cancers_meta

expr_df <- expr_df %>%
  rownames_to_column("SampleID")
expr_df$SampleID <- substr(expr_df$SampleID, 1, 12)

meta_df <- meta_df %>%
  rownames_to_column("SampleID")

length(intersect(expr_df$SampleID, meta_df$SampleID))

# Restrict the expression matrix to tumor samples.

expr_tumor <- expr_df %>%
  filter(Group == "Tumor")

table(expr_tumor$Group)
table(expr_tumor$Cancer)

expr_tumor =  expr_tumor[!duplicated(expr_tumor$SampleID), ]

table(duplicated(expr_tumor$SampleID))

non_gene_cols <- c("SampleID", "Cancer", "Group")

gene_cols <- setdiff(colnames(expr_tumor), non_gene_cols)

expr_mat <- expr_tumor %>%
  select(all_of(gene_cols)) %>%
  as.data.frame()

rownames(expr_mat) <- expr_tumor$SampleID

expr_mat <- as.matrix(expr_mat)

dim(expr_mat)
expr_mat[1:3, 1:5]

tses_modules_use <- lapply(tses_modules, function(x) {
  intersect(x, colnames(expr_mat))
})

sapply(tses_modules_use, length)

tses_modules_missing <- lapply(tses_modules, function(x) {
  setdiff(x, colnames(expr_mat))
})

tses_modules_missing

# Standardize genes and then module means within each cancer type.
compute_tses_by_cancer <- function(expr_mat, sample_info, modules) {

  cancers <- unique(sample_info$Cancer)

  result_list <- list()

  for (ca in cancers) {

    message("Processing cancer: ", ca)

    samples_ca <- sample_info$SampleID[sample_info$Cancer == ca]
    samples_ca <- intersect(samples_ca, rownames(expr_mat))

    if (length(samples_ca) < 5) {
      message("  Skip ", ca, ": fewer than 5 samples")
      next
    }

    mat_ca <- expr_mat[samples_ca, , drop = FALSE]

    mat_ca_z <- scale(mat_ca)

    mat_ca_z[is.na(mat_ca_z)] <- 0

    module_scores <- data.frame(
      SampleID = samples_ca,
      Cancer = ca,
      stringsAsFactors = FALSE
    )

    for (module_name in names(modules)) {

      genes_use <- intersect(modules[[module_name]], colnames(mat_ca_z))

      if (length(genes_use) < 2) {
        warning(paste0(
          "Module ", module_name, " has fewer than 2 genes in ", ca
        ))
        module_scores[[module_name]] <- NA_real_
      } else {
        module_scores[[module_name]] <- rowMeans(
          mat_ca_z[, genes_use, drop = FALSE],
          na.rm = TRUE
        )
      }
    }

    module_cols <- names(modules)

    module_mat <- as.matrix(module_scores[, module_cols, drop = FALSE])
    module_mat_z <- scale(module_mat)
    module_mat_z[is.na(module_mat_z)] <- 0

    module_scores$TSES <- rowMeans(
      module_mat_z,
      na.rm = TRUE
    )

    result_list[[ca]] <- module_scores
  }

  result <- bind_rows(result_list)

  return(result)
}

sample_info <- expr_tumor %>%
  select(SampleID, Cancer, Group)

tses_score <- compute_tses_by_cancer(
  expr_mat = expr_mat,
  sample_info = sample_info,
  modules = tses_modules_use
)

head(tses_score)
dim(tses_score)

tcga_tses_meta <- tses_score %>%
  left_join(meta_df, by = "SampleID")

head(tcga_tses_meta)
dim(tcga_tses_meta)

tcga_tses_meta <- tcga_tses_meta %>%
  mutate(
    Cancer = ifelse(!is.na(Cancer.x), Cancer.x, Cancer.y)
  ) %>%
  select(
    SampleID,
    Cancer,
    MHC_I,
    MHC_II,
    Antigen_Processing,
    Chemotaxis,
    Inflammation,
    TSES,
    event,
    time,
    age,
    gender,
    stage,
    everything()
  )

library(ggplot2)

ggplot(tcga_tses_meta, aes(x = Cancer, y = TSES)) +
  geom_boxplot(outlier.shape = NA, fill = "grey85") +
  geom_jitter(width = 0.15, size = 0.4, alpha = 0.3) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1)
  ) +
  labs(
    x = "Cancer type",
    y = "Tumor Self-Exposure Score",
    title = "Pan-cancer distribution of TSES"
  )

library(dplyr)
library(tidyr)
library(purrr)
library(survival)
library(survminer)

# Exclude incomplete survival records and cohorts with too few events.
tcga_tses_clean <- tcga_tses_meta %>%
  filter(!is.na(time), !is.na(event), !is.na(TSES)) %>%
  group_by(Cancer) %>%
  filter(n() >= 20, sum(event) >= 5) %>%
  ungroup()

# Estimate a separate cutpoint per cancer type.
tcga_tses_opt <- tcga_tses_clean %>%
  group_by(Cancer) %>%
  nest() %>%
  mutate(
    cut_obj = map(data, ~ surv_cutpoint(.x, time = "time", event = "event",
                                        variables = "TSES", minprop = 0.25)),
    cutoff_val = map_dbl(cut_obj, ~ summary(.x)$cutpoint[1]),
    data = map2(data, cutoff_val, ~ mutate(.x,
                                           TSES_group = ifelse(TSES >= .y,
                                                               "TSES-high",
                                                               "TSES-low")))
  ) %>%
  unnest(cols = c(data)) %>%
  ungroup()

cutoff_summary <- tcga_tses_opt %>%
  select(Cancer, cutoff_val) %>%
  distinct()
print(cutoff_summary)

table(tcga_tses_opt$Cancer, tcga_tses_opt$TSES_group)

crc_tses <- tcga_tses_opt %>%
  filter(Cancer %in% c("COAD", "READ"))

fit_crc <- survfit(Surv(time, event) ~ TSES_group, data = crc_tses)

pdf(paste0("TSES and survival in TCGA-CRC.pdf"),
    width = 4.9, height = 5,
    pointsize = 1,
    onefile = FALSE)

res <- ggsurvplot(
  fit_crc,
  data = crc_tses,
  pval = TRUE,
  pval.method = TRUE,
  risk.table = TRUE,
  palette = c("#DD6C6C", "#5353A9"),
  title = "TSES and survival in TCGA-CRC",
  xlab = "Time (Month)",
  ylab = "Survival probability",
  legend.title = "TSES Group",
  legend.labs = c("TSES-high", "TSES-low")
)

print(res)

dev.off()

cox_crc <- coxph(
  Surv(time, event) ~ TSES,
  data = crc_tses
)

summary(cox_crc)

crc_tses <- crc_tses %>%
  filter(!is.na(stage), stage != "")

cox_crc_multi <- coxph(
  Surv(time, event) ~ TSES + age + gender + stage,
  data = crc_tses
)

summary(cox_crc_multi)

# Allow the clinical table to supply CIITA expression if already present.
if (!"CIITA_expr" %in% names(tcga_tses_meta)) {

ciita_df <- data.frame(
  SampleID = rownames(expr_mat),
  CIITA_expr = expr_mat[, "CIITA"],
  stringsAsFactors = FALSE
)

tcga_tses_meta <- tcga_tses_meta %>%
  left_join(ciita_df, by = "SampleID")

write.csv(tcga_tses_meta, "tcga_tses_meta_with_CIITA.csv", row.names = FALSE)
}

cor.test(
  tcga_tses_meta$CIITA_expr,
  tcga_tses_meta$TSES,
  method = "spearman"
)

ciita_tses_cor_by_cancer <- tcga_tses_meta %>%
  group_by(Cancer) %>%
  summarise(
    n = sum(!is.na(CIITA_expr) & !is.na(TSES)),
    spearman_r = cor(
      CIITA_expr,
      TSES,
      method = "spearman",
      use = "complete.obs"
    ),
    p_value = cor.test(
      CIITA_expr,
      TSES,
      method = "spearman"
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(desc(spearman_r))

ciita_tses_cor_by_cancer

pdf("CIITA_TSES_correlation.pdf", width = 4, height = 4)
ggplot(tcga_tses_meta, aes(x = CIITA_expr, y = TSES)) +
  geom_point(alpha = 0.35, size = 0.8) +
  geom_smooth(method = "lm", se = TRUE, color = "#D95F02") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top") +
  theme_classic() +
  labs(
    x = "CIITA expression",
    y = "Tumor Self-Exposure Score",
    title = "Association between CIITA and TSES in TCGA pan-cancer cohort"
  )
dev.off()

crc_tses = tcga_tses_meta %>%
  filter(Cancer %in% c("COAD", "READ")) %>%
  filter(!is.na(CIITA_expr), !is.na(TSES))

pdf("CIITA_TSES_correlation_CRC.pdf", width = 4, height = 4)

ggplot(crc_tses, aes(x = CIITA_expr, y = TSES)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#D95F02") +
  stat_cor(method = "pearson",
           label.x.npc = "left",
           label.y.npc = "top") +
  theme_classic() +
  labs(
    x = "CIITA expression",
    y = "Tumor Self-Exposure Score",
    title = "Association between CIITA and TSES in TCGA-CRC"
  )

dev.off()

# Export patient scores and cohort-specific associations.
saveRDS(list(expr_mat = expr_mat, tses_modules = tses_modules, tcga_tses_meta = tcga_tses_meta), "tcga_objects.rds")
write.csv(
  tcga_tses_meta,
  file = "TCGA_pan_cancer_TSES_scores.csv",
  row.names = FALSE
)

tcga_tses_meta = read.csv(  "TCGA_pan_cancer_TSES_scores.csv")

write.csv(
  ciita_tses_cor_by_cancer,
  file = "TCGA_CIITA_TSES_correlation_by_cancer.csv",
  row.names = FALSE
)
