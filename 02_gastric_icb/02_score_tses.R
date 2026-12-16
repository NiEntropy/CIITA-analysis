# Score gastric tumors and compare responses to pembrolizumab.

load("R1_EXP_MD.RDATA")

head(md)
exp[1:4,1:4]

library(dplyr)
library(tibble)
library(ggplot2)
library(pROC)
library(ggpubr)

tses_modules <- list(
  MHC_I = c(    "TAP1" , "TAP2" , "PSMB8", "PSMB9"  ),
  MHC_II = c(    "HLA-DPA1" ,"HLA-DRA" , "CD74"  ),
  Antigen_Processing = c(    "CALR" , "CANX",  "PDIA3" ,"ERAP2", "HSPA5"  ),
  Chemotaxis = c(    "CXCL9" , "CXCL11" ,"CCL5"  ),
  Inflammation = c(    "STAT1" ,"IRF1" , "IFI16", "ISG15" ,"GBP1"  ,"JAK1"  ))

# Use samples as rows and restrict each module to measured genes.
expr_mat <- t(exp)

tses_modules_use <- lapply(tses_modules, function(x) {
  intersect(x, colnames(expr_mat))
})

# Average expression within modules, then standardize module means across patients.
compute_tses_gastric <- function(expr_mat, modules) {

  module_scores <- data.frame(
    patient = rownames(expr_mat),
    stringsAsFactors = FALSE
  )

  for (module_name in names(modules)) {
    genes_use <- modules[[module_name]]
    if (length(genes_use) > 0) {
      module_scores[[module_name]] <- rowMeans(expr_mat[, genes_use, drop = FALSE], na.rm = TRUE)
    }
  }

  module_cols <- names(modules)
  module_mat_z <- scale(as.matrix(module_scores[, module_cols]))

  module_scores$TSES <- rowMeans(module_mat_z, na.rm = TRUE)

  return(module_scores)
}

tses_res <- compute_tses_gastric(expr_mat, tses_modules_use)

# Join clinical response by patient identifier.
final_md <- md %>%
  inner_join(tses_res, by = "patient") %>%
  mutate(Response_label = ifelse(Response == 1, "Responder", "Non-Responder"))

p_box <- ggplot(final_md, aes(x = Response_label, y = TSES, fill = Response_label)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.8) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.6) +
  scale_fill_manual(values = c("Responder" = "#4575B4", "Non-Responder" = "#D73027")) +
  theme_classic(base_size = 14) +
  stat_compare_means(method = "wilcox.test") +
  labs(x = "Pembrolizumab Response",
       y = "Tumor Self-Exposure Score (TSES)",
       title = "TSES vs. Response in Gastric Cancer") +
  theme(legend.position = "none")

# Assess discrimination of the reported response groups.
roc_obj <- roc(final_md$Response, final_md$TSES,
               levels = c(0, 1), direction = "<")

p_roc <- ggroc(roc_obj, color = "#E64B35", linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 1, linetype = "dashed", color = "grey") +
  annotate("text", x = 0.3, y = 0.2,
           label = paste0("AUC = ", round(auc(roc_obj), 3)),
           size = 6, fontface = "bold") +
  theme_classic(base_size = 14) +
  labs(title = "ROC: TSES Predicting Gastric Response")

print(p_box)
print(p_roc)

dir.create("TSES_26")
ggsave("Gastric_Boxplot_TSES.pdf", p_box, width = 5, height = 5)
ggsave("Gastric_ROC_TSES.pdf", p_roc, width = 5, height = 5)

write.csv(final_md, "./TSES_26/Gastric_TSES_Final_Results.csv", row.names = FALSE)
