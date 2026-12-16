# Estimate cancer-specific TSES cutpoints and summarize survival.

library(survival)
library(survminer)

library(tidyverse)
library(ggplot2)
library(ggpubr)
library(TCGAplot)
library(patchwork)

tcga_tses_meta = read.csv(  "TCGA_pan_cancer_TSES_scores.csv")

tcga_tses_meta=  tcga_tses_meta[,1:13]

# Check sample and event counts after removing incomplete records.
tcga_tses_clean <- tcga_tses_meta %>%
  filter(!is.na(time), !is.na(event), !is.na(TSES)) %>%
  group_by(Cancer) %>%
  filter(n() >= 20, sum(event) >= 5) %>%
  ungroup()

# Constrain each candidate split to a minimum group fraction of 0.25.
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

# Pool COAD and READ after assigning cancer-specific groups.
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

library(survival)
library(survminer)
library(ggplot2)
library(dplyr)

cancer_types <- unique(tcga_tses_opt$Cancer)

cox_results_list <- list()

# Export Kaplan-Meier plots and risk tables by cancer type.
pdf("TSES_KM_by_cancer_all.pdf", width = 4.9, height = 5,
    pointsize = 1,
    onefile = TRUE)

for (cancer in cancer_types) {

  subset_data <- tcga_tses_opt %>% filter(Cancer == cancer)

  if (nrow(subset_data) < 10 || sum(subset_data$event) < 5) {
    message(paste("Skipping", cancer, ": insufficient events (<5) or sample size (<10)"))
    next
  }

  group_table <- table(subset_data$TSES_group)
  if (length(group_table) < 2 || min(group_table) < 2) {
    message(paste("Skipping", cancer, ": one group has <2 samples"))
    next
  }

  fit_km <- survfit(Surv(time, event) ~ TSES_group, data = subset_data)

  p_km <- ggsurvplot(
    fit_km,
    data          = subset_data,
    pval          = TRUE,
    pval.method   = TRUE,
    risk.table    = TRUE,
    title         = paste("TSES and survival in", cancer),
    xlab          = "Time (Month)",
    ylab          = "Survival probability",
    legend.title  = "TSES Group",
    legend.labs   = c("TSES-high", "TSES-low"),
    palette       = c("#DD6C6C", "#5353A9"),
    risk.table.height = 0.25,
    ggtheme       = theme_classic()
  )
  print(p_km)

  fit_cox <- coxph(Surv(time, event) ~ TSES, data = subset_data)
  s <- summary(fit_cox)

  hr      <- exp(coef(fit_cox))
  ci      <- exp(confint(fit_cox))
  p_val   <- s$coefficients[1, "Pr(>|z|)"]

  cox_results_list[[cancer]] <- data.frame(
    Cancer   = cancer,
    HR       = hr,
    HR_lower = ci[1],
    HR_upper = ci[2],
    P_value  = p_val,
    N        = nrow(subset_data),
    Events   = sum(subset_data$event),
    stringsAsFactors = FALSE
  )
}

dev.off()
cat("KM plots saved to 'TSES_KM_by_cancer_all.pdf'\n")

cox_results_all <- bind_rows(cox_results_list) %>%
  arrange(P_value)

print(cox_results_all)

write.csv(cox_results_all, "TSES_Cox_results_by_cancer.csv", row.names = FALSE)

library(ggplot2)

cox_results_all <- cox_results_all %>%
  mutate(
    Cancer_label = reorder(Cancer, HR),
    Significant  = ifelse(P_value < 0.05, "P < 0.05", "P >= 0.05")
  )

p_forest <- ggplot(cox_results_all, aes(x = HR, y = Cancer_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_pointrange(
    aes(xmin = HR_lower, xmax = HR_upper, color = Significant),
    size = 0.4, fatten = 2
  ) +
  scale_x_log10(
    breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8),
    labels = c("0.1", "0.25", "0.5", "1", "2", "4", "8")
  ) +
  scale_color_manual(values = c("P < 0.05" = "red", "P >= 0.05" = "black")) +
  labs(
    x = "Hazard Ratio (95% CI) for TSES",
    y = "Cancer type",
    title = "Continuous TSES and overall survival",
    color = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

print(p_forest)

ggsave("TSES_forest_plot.pdf", p_forest, width = 3, height = 4.5)

cat("All done. Check 'TSES_KM_by_cancer_all.pdf', 'TSES_Cox_results_by_cancer.csv', and 'TSES_forest_plot.pdf'.\n")
