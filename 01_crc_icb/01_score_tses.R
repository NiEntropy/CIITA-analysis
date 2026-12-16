# Compute five module scores and summarize TSES by patient in GSE236581.

gse_number = "GSE236581"

library(dplyr)
library(Seurat)
library(patchwork)

# Define the five modules before matching genes to the RNA assay.
tses_modules <- list(
  MHC_I = c("TAP1", "TAP2", "PSMB8", "PSMB9"),
  MHC_II = c("HLA-DPA1","HLA-DRA",  "CD74"),
  Antigen_Processing = c("CALR", "CANX", "PDIA3",  "ERAP2", "HSPA5"),
  Chemotaxis = c("CXCL9","CXCL11", "CCL5"),
  Inflammation = c("STAT1", "IRF1", "IFI16", "ISG15", "GBP1", "JAK1")
)

if (file.exists("tumor_epi.rds")) {
  tumor_epi <- readRDS("tumor_epi.rds")
} else if (identical(Sys.getenv("CIITA_PREPARE_CRC"), "1")) {
  all_sc.dat <- readRDS("data/process/all_GSE236581crc_ICB.rds")

  # Select epithelial cells from tumor tissue.
  tumor_epi <- subset(all_sc.dat,
                      subset = MajorCellType == "Epi" & Tissue %in% c( "Tumor" ))

  print(table(tumor_epi$MajorCellType, tumor_epi$Tissue))

  # The optional preprocessing branch keeps samples with more than 40 cells.
  cell_counts <- table(tumor_epi$Ident)
  keep_patients <- names(cell_counts[cell_counts > 40])
  tumor_epi <- subset(tumor_epi, subset = Ident %in% keep_patients)

  tumor_epi <- NormalizeData(tumor_epi)
  tumor_epi <- FindVariableFeatures(tumor_epi)
  tumor_epi <- ScaleData(tumor_epi)
} else {
  stop("Supply tumor_epi.rds or opt into the preprocessing branch described in docs/inputs.md.")
}
tses_modules <- lapply(tses_modules, function(x) intersect(x, rownames(tumor_epi)))
saveRDS(tses_modules, "modules.rds")

seurat_obj = tumor_epi

# Score each module against expression-matched controls.
seurat_obj <- AddModuleScore(
  object = seurat_obj,
  features = tses_modules,
  ctrl = 100,
  name = "TSES_Module"
)

module_names <- names(tses_modules)
for(i in 1:length(module_names)){
  colnames(seurat_obj@meta.data)[which(colnames(seurat_obj@meta.data) == paste0("TSES_Module", i))] <- module_names[i]
}

# Average the five standardized module scores for each cell.
seurat_obj@meta.data$TSES_Score <- rowMeans(scale(seurat_obj@meta.data[, module_names]))

library(dplyr)
library(tidyr)
library(stringi)

meta = seurat_obj@meta.data

colnames(meta) =  stri_replace_all_fixed(
  colnames(meta), " ","_")
meta$Response = factor(meta$Response ,levels = c( 'CR', 'PR' ,'SD' ))

seurat_obj@meta.data  = meta

# Keep the clinical grouping variables from the original patient summaries.
patient_tses <- seurat_obj@meta.data %>%
  group_by(Ident, Response,Treatment,Patient,TRG_status,Tumor_Regression_Ratio,Treatment_Regimen,TNM,Tumor_stage ) %>%
  summarise(
    mean_TSES = mean(TSES_Score, na.rm = TRUE),

    mean_MHC_I = mean(MHC_I, na.rm = TRUE),

    mean_MHC_II = mean(MHC_II, na.rm = TRUE),

   mean_Antigen_Processing = mean(Antigen_Processing, na.rm = TRUE),

   mean_Chemotaxis = mean(Chemotaxis, na.rm = TRUE),

   mean_Inflammation = mean(Inflammation, na.rm = TRUE),

    sd_TSES = sd(TSES_Score, na.rm = TRUE),

    percent_TSES_high = sum(TSES_Score > median(seurat_obj$TSES_Score)) / n() * 100,

    cell_count = n(),
    .groups = 'drop'
  )

print(patient_tses)

module_cols <- c(
  "mean_MHC_I",
  "mean_MHC_II",
  "mean_Antigen_Processing",
  "mean_Chemotaxis",
  "mean_Inflammation"
)

# Standardize the module means across patient summaries.
z_cols <- paste0(module_cols, "_Z")
patient_tses[z_cols] <- lapply(
  patient_tses[module_cols],
  function(x) as.numeric(scale(x))
)

# Combine the three antigen presentation components.
patient_tses$mean_Antigen_Dispaly <- rowMeans(
  patient_tses[z_cols[1:3]]
)

library(openxlsx)

write.xlsx(patient_tses, file = "patient_tses.xlsx", overwrite = TRUE)

patient_tses = read.xlsx("patient_tses.xlsx",sheet = 1)

library(ggplot2)
library(ggpubr)

patient_tses$CR =  factor(if_else(patient_tses$Response == "CR", "CR", "Non-CR"),levels = c( "Non-CR","CR"))

# Compare complete response against the remaining response categories.
p1 <- ggplot(patient_tses, aes(x = CR, y = mean_TSES, fill = CR)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Patient-level Aggregated TSES", y = "Mean TSES Score")

library(pROC)
roc_obj <- roc(patient_tses$CR, patient_tses$mean_TSES)
 plot(roc_obj, print.auc = TRUE, main = "TSES Prediction of ICB Response")

best_coords <- coords(roc_obj, "best", ret = c("threshold", "specificity", "sensitivity"))
print(best_coords)

pdf("patient_tses_roc.pdf", width = 4, height =3.8)
plot(roc_obj, print.auc = TRUE, main = "TSES Prediction of ICB CR vs non-CR")

dev.off()

metrics <- c(
  mean_TSES                = "TSES",
  mean_MHC_I_Z             = "MHC I",
  mean_MHC_II_Z            = "MHC II",
  mean_Antigen_Processing_Z = "Antigen processing",
  mean_Chemotaxis_Z        = "Chemotaxis",
  mean_Inflammation_Z      = "Inflammation",
  mean_Antigen_Dispaly     = "Antigen_Dispaly"
)

cr_group <- factor(
  ifelse(patient_tses$Response == "CR", "CR", "Non-CR"),
  levels = c("Non-CR", "CR")
)

out_dir <- file.path(getwd(), "ROC_CR_vs_nonCR_pROC")
dir.create(out_dir, showWarnings = FALSE)

# Export the ROC curve and best operating point for each metric.
roc_results <- do.call(rbind, lapply(names(metrics), function(metric) {
  roc_obj <- pROC::roc(
    response = cr_group,
    predictor = patient_tses[[metric]],
    levels = c("Non-CR", "CR"),
    direction = "auto",
    quiet = TRUE
  )

  best_coords <- pROC::coords(
    roc_obj, "best",
    best.method = "youden",
    ret = c("threshold", "specificity", "sensitivity")
  )

  pdf(file.path(out_dir, paste0(metric, "_ROC.pdf")),
      width = 4, height = 3.8)
  tryCatch(
    plot(roc_obj, print.auc = TRUE, main = metrics[[metric]]),
    finally = dev.off()
  )

  data.frame(
    metric = metric,
    AUC = as.numeric(pROC::auc(roc_obj)),
    best_coords,
    higher_scores_predict_CR = roc_obj$direction == "<"
  )
}))

print(roc_results, row.names = FALSE, digits = 4)
write.csv(roc_results, file.path(out_dir, "ROC_AUC_summary.csv"),
          row.names = FALSE)

# CIITA
# Determine CIITA status from detectable expression.
ciita_data <- FetchData(seurat_obj, vars = "CIITA")
seurat_obj$CIITA_Expr <- ciita_data$CIITA

seurat_obj$CIITA_Status <- ifelse(seurat_obj$CIITA_Expr > 0, "CIITA+", "CIITA-")

seurat_obj$CIITA_Status <- factor(seurat_obj$CIITA_Status, levels = c("CIITA-", "CIITA+"))

print("Tumor cell counts by CIITA status")
print(table(seurat_obj$CIITA_Status))

cell_meta <- seurat_obj@meta.data
p2 <- ggplot(cell_meta, aes(x = CIITA_Status, y = TSES_Score, fill = CIITA_Status)) +
  geom_violin(trim = FALSE, alpha = 0.7, color = "black") +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  stat_compare_means(method = "wilcox.test",
                     comparisons = list(c("CIITA-", "CIITA+")),
                     label = "p.signif") +
  theme_minimal() +
  scale_fill_manual(values = c("CIITA-" = "#5353A9", "CIITA+" = "#DD6C6C")) +
  labs(title = "TSES Score in CIITA+ vs CIITA- Tumor Cells",
       x = "CIITA Expression Status",
       y = "Cell-level TSES Score",
       fill = "Group") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    legend.position = "none"
  )

print(p2)

 ggsave("CIITA_vs_TSES_score.pdf", plot = p2, width = 2.5, height = 3)

saveRDS(seurat_obj, "seurat_obj_with_CIITA_TSES.rds")
saveRDS(patient_tses, "patient_tses.rds")
