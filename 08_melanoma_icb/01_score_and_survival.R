# Score the GSE78220 cohort and evaluate response and survival.

library(edgeR)
library(Biobase)
library(plyr)
library(BisqueRNA)

tses_modules <- list(
  MHC_I = c(
    "TAP1" , "TAP2" , "PSMB8", "PSMB9"
  ),
  MHC_II = c(
    "HLA-DPA1" ,"HLA-DRA" , "CD74"
  ),
  Antigen_Processing = c(
    "CALR" , "CANX",  "PDIA3" ,"ERAP2", "HSPA5"
  ),
  Chemotaxis = c(
    "CXCL9" , "CXCL11" ,"CCL5"
  ),
  Inflammation = c(
    "STAT1" ,"IRF1" , "IFI16", "ISG15" ,"GBP1"  ,"JAK1"
  )
)

load("ph_dat.epx_2024-11-1.RData")

head(ph_dat)

 exp[1:4,1:4]

 library(dplyr)
 library(tibble)

# Match the five scoring modules to the expression matrix.
 expr_mat <- t(exp)

 tses_modules_use <- lapply(tses_modules, function(x) {
   intersect(x, colnames(expr_mat))
 })

 cat("Modules gene counts:\n")
 print(sapply(tses_modules_use, length))

 tses_modules_missing <- lapply(tses_modules, function(x) {
   setdiff(x, colnames(expr_mat))
 })
 cat("\nMissing genes:\n")
 print(tses_modules_missing)

# Standardize genes across samples before computing module means.
 compute_tses_melanoma <- function(expr_mat, modules) {

   mat_z <- scale(expr_mat)

   mat_z[is.na(mat_z)] <- 0

   module_scores <- data.frame(
     PatientID = rownames(mat_z),
     stringsAsFactors = FALSE
   )

   for (module_name in names(modules)) {
     genes_use <- modules[[module_name]]

     if (length(genes_use) < 2) {
       warning(paste0("Module ", module_name, " has too few genes!"))
       module_scores[[module_name]] <- NA_real_
     } else {
       module_scores[[module_name]] <- rowMeans(mat_z[, genes_use, drop = FALSE], na.rm = TRUE)
     }
   }

   module_cols <- names(modules)
   module_mat <- as.matrix(module_scores[, module_cols, drop = FALSE])

# Standardize module scores before combining them.
   module_mat_z <- scale(module_mat)
   module_mat_z[is.na(module_mat_z)] <- 0

   module_scores$TSES <- rowMeans(module_mat_z, na.rm = TRUE)

   return(module_scores)
 }

 tses_score_res <- compute_tses_melanoma(
   expr_mat = expr_mat,
   modules = tses_modules_use
 )

 final_analysis_df <- ph_dat %>%
   rownames_to_column("PatientID") %>%
   inner_join(tses_score_res, by = "PatientID")

 head(final_analysis_df)

 library(ggplot2)
 library(pROC)
 library(survival)
 library(survminer)
 library(ggpubr)
 library(dplyr)

 final_analysis_df <- final_analysis_df %>%
   mutate(
     OS_status = ifelse(OS == "Dead", 1, 0),
     Response_group = case_when(
       Response %in% c("Complete Response") ~"CR",
       Response %in% c( "Progressive Disease", "Partial Response") ~  "Non-CR",
       TRUE ~ NA_character_
     )
   ) %>%
   filter(!is.na(Response_group))

 final_analysis_df$Response_group  = factor(final_analysis_df$Response_group , levels = c( "Non-CR","CR"))

 p_box <- ggplot(final_analysis_df, aes(x = Response_group, y = TSES, fill = Response_group)) +
   geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.8) +
   geom_jitter(width = 0.2, size = 2, alpha = 0.5) +
   scale_fill_manual(values = c("CR" = "#4575B4",  "Non-CR" = "#D73027")) +
   theme_classic(base_size = 14) +
   stat_compare_means(method = "wilcox.test", label.x = 1.4) +
   labs(x = "Clinical Response", y = "Tumor Self-Exposure Score (TSES)",
        title = "TSES vs. PD-1 Complete Response (Melanoma)") +
   theme(legend.position = "none")

 roc_obj <- roc(final_analysis_df$Response_group, final_analysis_df$TSES,
                levels = c( "Non-CR","CR"), direction = "<")

 p_roc <- ggroc(roc_obj, color = "#D73027", linewidth = 1.2) +
   geom_abline(slope = 1, intercept = 1, linetype = "dashed", color = "grey") +
   annotate("text", x = 0.3, y = 0.2,
            label = paste0("AUC = ", round(auc(roc_obj), 3)), size = 6, fontface = "bold") +
   theme_classic(base_size = 14) +
   labs(title = "ROC: TSES Predicting Benefit")

 print(p_box)
 print(p_roc)

# The archived minimum group fraction is 0.30. See the cohort notes before interpreting the split.

 final_analysis_df$OS.time <- as.numeric(as.character(final_analysis_df$OS.time))
 final_analysis_df$age  <- as.numeric(as.character(final_analysis_df$age))
 final_analysis_df =  final_analysis_df[!is.na(final_analysis_df$OS.time),]

 cut_obj <- surv_cutpoint(final_analysis_df,
                          time = "OS.time",
                          event = "OS_status", minprop = 0.3,
                          variables = "TSES")

 best_cut <- cut_obj$cutpoint$cutpoint

 final_analysis_df <- final_analysis_df %>%
   mutate(TSES_binary = ifelse(TSES >= best_cut, "TSES-High", "TSES-Low"))

 fit <- survfit(Surv(OS.time, OS_status) ~ TSES_binary, data = final_analysis_df)

 p_km <- ggsurvplot(fit, data = final_analysis_df,
                    pval = TRUE,
                    pval.method = TRUE,
                    risk.table = TRUE,
                    palette =  c("#DD6C6C", "#5353A9"),
                    legend.labs = c("TSES-High", "TSES-Low"),
                    title = "TSES and survival in Melanoma",
                    xlab = "Time (Days)", ylab = "Survival Probability",
                    legend.title = "TSES Group")

 cox_res <- coxph(Surv(OS.time, OS_status) ~ TSES + age, data = final_analysis_df)
 summary(cox_res)

 cox_model <- coxph(Surv(OS.time, OS_status) ~ TSES + age, data = final_analysis_df)

 p_forest <- ggforest(cox_model, data = final_analysis_df,
                      main = "Hazard Ratio for Overall Survival",
                      fontsize = 1.0)
 print(p_forest)

 ggsave("Figure_Cox_Forest.pdf", p_forest, width = 6, height = 4)

 library(broom)

 cox_table <- tidy(cox_model, exponentiate = TRUE, conf.int = TRUE) %>%
   select(term, estimate, conf.low, conf.high, p.value) %>%
   rename(
     Variable = term,
     HR = estimate,
     Lower_95CI = conf.low,
     Upper_95CI = conf.high,
     P_value = p.value
   )

 print(cox_table)
 write.csv(cox_table, "Cox_Regression_Results.csv", row.names = FALSE)

 ggsave("Figure_Boxplot_TSES.pdf", p_box, width = 5, height = 5)
 ggsave("Figure_ROC_TSES.pdf", p_roc, width = 5, height = 5)

 pdf(paste0("TSES and survival in Melanoma.pdf"),
     width = 4.9, height = 5,
     pointsize = 1,
     onefile = FALSE)

 print(p_km)

 dev.off()

 write.csv(final_analysis_df, "Melanoma_TSES_Final_Results.csv", row.names = FALSE)

 final_analysis_df = read.csv("Melanoma_TSES_Final_Results.csv")
