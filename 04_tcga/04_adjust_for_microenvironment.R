# Estimate the association between CIITA and TSES after adjustment for tumor composition.

library(tidyverse)
immuscore <- readRDS("immuscore.rds")

tcga_tses_meta = read.csv(  "TCGA_pan_cancer_TSES_scores.csv")

# Match sample identifiers to the patient-level TCGA barcodes.
immuscore_df <- immuscore %>%
  rownames_to_column("SampleID")
immuscore_df$SampleID <- substr(immuscore_df$SampleID, 1, 12)

immuscore_df =  immuscore_df[!duplicated(immuscore_df$SampleID), ]

con_id  = intersect(immuscore_df$SampleID, tcga_tses_meta$SampleID)

immuscore_df = immuscore_df[match(con_id, immuscore_df$SampleID),]

tcga_tses_meta = tcga_tses_meta[match(con_id, tcga_tses_meta$SampleID),]

identical(immuscore_df$SampleID,tcga_tses_meta$SampleID)

tcga_tses_meta <- cbind(tcga_tses_meta, immuscore_df[,-1])

tcga_tses_meta =  tcga_tses_meta[tcga_tses_meta$Cancer %in% c("READ","COAD"),]

library(dplyr)
library(ppcor)
library(ggplot2)
library(patchwork)

# Derive purity from ESTIMATE scores.

if(!"ESTIMATEScore" %in% colnames(tcga_tses_meta)){
  tcga_tses_meta <- tcga_tses_meta %>%
    mutate(ESTIMATEScore = StromalScore + ImmuneScore)
}

tcga_tses_meta <- tcga_tses_meta %>%
  mutate(
    TumorPurity = cos(
      0.6049872018 +
        0.0001467884 * ESTIMATEScore
    )
  )

write.csv(tcga_tses_meta, "TCGA_pan_cancer_TSES_scores_with_purity.csv", row.names = FALSE)

# Estimate the unadjusted Spearman correlation.

cor.test(
  tcga_tses_meta$CIITA_expr,
  tcga_tses_meta$TSES,
  method = "spearman",
  use = "complete.obs"
)

#   rho

# Adjust for tumor purity.

dat <- tcga_tses_meta %>%
  dplyr::select(CIITA_expr, TSES, TumorPurity) %>%
  na.omit()

pcor_result <- pcor.test(
  x = dat$CIITA_expr,
  y = dat$TSES,
  z = dat$TumorPurity,
  method = "spearman"
)

print(pcor_result)

# estimate      p.value statistic   n gp   Method

fit <- lm(
  CIITA_expr ~ TSES + TumorPurity,
  data = tcga_tses_meta
)

summary(fit)

#   Min       1Q   Median       3Q      Max

#   Estimate Std. Error t value Pr(>|t|)

# Residual standard error: 0.6362 on 621 degrees of freedom
# Multiple R-squared:  0.5916,	Adjusted R-squared:  0.5903

# Evaluate immune and stromal scores as separate covariates.

pcor.test(
  dat$CIITA_expr,
  dat$TSES,
  tcga_tses_meta$ImmuneScore,
  method="spearman"
)

lm(
  CIITA_expr ~ TSES + ImmuneScore,
  data = tcga_tses_meta
)

pcor.test(
  x = tcga_tses_meta$CIITA_expr,
  y = tcga_tses_meta$TSES,
  z = tcga_tses_meta[, c("ImmuneScore", "StromalScore")],
  method = "spearman"
)

library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)

plot_dat <- tcga_tses_meta %>%
  dplyr::select(SampleID, CIITA_expr, TSES, TumorPurity, ImmuneScore, StromalScore) %>%
  na.omit()

p1 <- ggscatter(plot_dat, x = "TSES", y = "CIITA_expr",
                color = "#377EB8", alpha = 0.6, size = 1.5,
                add = "reg.line", add.params = list(color = "black", fill = "lightgray")) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 4.5) +
  labs(title = "Unadjusted Correlation",
       subtitle = "CIITA expression vs TSES",
       x = "TSES Score",
       y = "CIITA Expression (log2)") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

res_model_ciita <- lm(CIITA_expr ~ ImmuneScore + StromalScore, data = plot_dat)
plot_dat$CIITA_residual <- resid(res_model_ciita)

res_model_tses <- lm(TSES ~ ImmuneScore + StromalScore, data = plot_dat)
plot_dat$TSES_residual <- resid(res_model_tses)

p2 <- ggscatter(plot_dat, x = "TSES_residual", y = "CIITA_residual",
                color = "#E41A1C", alpha = 0.6, size = 1.5,
                add = "reg.line", add.params = list(color = "black", fill = "lightgray")) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 4.5) +
  labs(title = "Partial Correlation",
       subtitle = "Adjusted for Immune & Stromal Scores",
       x = "TSES Score (Residuals)",
       y = "CIITA Expression (Residuals)") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

final_plot <- p1 + p2 + plot_annotation(
  title = "Correlation between CIITA and TSES in CRC (TCGA)",
  theme = theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5))
)

print(final_plot)

 ggsave("CIITA_TSES_Correlation_Adjusted.pdf", final_plot, width = 7, height = 4, dpi = 300)

 library(ggplot2)
 library(ggpubr)
 library(ppcor)
library(ggplot2)
library(patchwork)
 library(gridExtra)
 library(dplyr)

 p1 <- ggplot(tcga_tses_meta, aes(x = TSES, y = CIITA_expr)) +
   geom_point(alpha = 0.4, color = "#2E86C1") +
   geom_smooth(method = "loess", se = TRUE, color = "#E74C3C", fill = "#FADBD8") +
   stat_cor(method = "spearman",
            label.x = min(tcga_tses_meta$TSES),
            label.y = max(tcga_tses_meta$CIITA_expr)) +
   labs(  x = "TSES",
        y = "CIITA Expression") +
   theme_minimal(base_size = 14) +
   theme(plot.title = element_text(size = 16, face = "bold"))

 dat <- tcga_tses_meta %>%
   dplyr::select(CIITA_expr, TSES, TumorPurity) %>%
   na.omit()
 resid_CIITA <- residuals(lm(CIITA_expr ~ TumorPurity, data = dat))
 resid_TSES   <- residuals(lm(TSES ~ TumorPurity, data = dat))
 partial_df <- data.frame(CIITA_resid = resid_CIITA, TSES_resid = resid_TSES)

 p2 <- ggplot(partial_df, aes(x = TSES_resid, y = CIITA_resid)) +
   geom_point(alpha = 0.4, color = "#27AE60") +
   geom_smooth(method = "lm", se = TRUE, color = "#E67E22", fill = "#FDEBD0") +
   stat_cor(method = "spearman",
            label.x = min(partial_df$TSES_resid),
            label.y = max(partial_df$CIITA_resid)) +
   labs(      x = "TSES residuals\n(adjusted for tumor purity)",
        y = "CIITA residuals\n(adjusted for tumor purity)")+

   theme_minimal(base_size = 14) +
   theme(plot.title = element_text(size = 16, face = "bold"))

 tcga_tses_meta <- tcga_tses_meta %>%
   mutate(TSES_quartile = cut(TSES,
                              breaks = quantile(TSES, probs = 0:4/4, na.rm = TRUE),
                              include.lowest = TRUE,
                              labels = paste0("Q", 1:4)))

 p3 <- ggplot(tcga_tses_meta, aes(x = TSES_quartile, y = CIITA_expr, fill = TSES_quartile)) +
   geom_boxplot(outlier.shape = NA, alpha = 0.7) +
   geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
   stat_compare_means(method = "kruskal.test",
                      label.y = max(tcga_tses_meta$CIITA_expr) + 0.5) +
   scale_fill_brewer(palette = "Blues") +
   labs(    x = "TSES quartile",
        y = "CIITA Expression") +
   theme_minimal(base_size = 14) +
   theme(legend.position = "none",
         plot.title = element_text(size = 16, face = "bold"))

 combined_plot <- grid.arrange(p1, p2, p3, nrow = 1,
                               top = " CIITA expression correlates with TSES independent of tumor purity")

# PDF
 ggsave("CIITA_TSES_correlation_3.pdf", combined_plot, width = 9, height = 3.2, dpi = 300)
