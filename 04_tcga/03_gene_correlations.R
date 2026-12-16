# Rank genes by association with TSES across TCGA and within colorectal cancer.

library(tidyverse)
objects <- readRDS("tcga_objects.rds")
expr_mat <- objects$expr_mat
tses_modules <- objects$tses_modules
tcga_tses_meta <- objects$tcga_tses_meta

tses_modules_use <- lapply(tses_modules, function(x) {
  intersect(x, colnames(expr_mat))
})

tses_modules_missing <- lapply(tses_modules, function(x) {
  setdiff(x, colnames(expr_mat))
})

sapply(tses_modules_use, length)

tses_modules_missing

cor_meta <- tcga_tses_meta %>%
  select(SampleID, Cancer, TSES) %>%
  filter(
    !is.na(SampleID),
    !is.na(Cancer),
    !is.na(TSES)
  )

common_samples <- intersect(rownames(expr_mat), cor_meta$SampleID)

expr_cor <- expr_mat[common_samples, , drop = FALSE]

cor_meta <- cor_meta %>%
  filter(SampleID %in% common_samples) %>%
  arrange(match(SampleID, common_samples))

all(rownames(expr_cor) == cor_meta$SampleID)

# Standardize each gene within cancer type.
zscore_by_cancer <- function(expr_mat, cancer_vec) {

  expr_z <- expr_mat

  cancers <- unique(cancer_vec)

  for (ca in cancers) {

    idx <- which(cancer_vec == ca)

    if (length(idx) < 5) {
      expr_z[idx, ] <- NA
      next
    }

    mat_ca <- expr_mat[idx, , drop = FALSE]

    mat_ca_z <- scale(mat_ca)
    mat_ca_z[is.na(mat_ca_z)] <- 0

    expr_z[idx, ] <- mat_ca_z
  }

  return(expr_z)
}

expr_cor_z <- zscore_by_cancer(
  expr_mat = expr_cor,
  cancer_vec = cor_meta$Cancer
)

gene_sd <- apply(expr_cor_z, 2, sd, na.rm = TRUE)

genes_keep <- names(gene_sd)[
  !is.na(gene_sd) & gene_sd > 0
]

expr_cor_z <- expr_cor_z[, genes_keep, drop = FALSE]

dim(expr_cor_z)

# Compute rank correlations and assess significance.

target_score <- cor_meta$TSES
names(target_score) <- cor_meta$SampleID

gene_rho <- apply(expr_cor_z, 2, function(x) {
  suppressWarnings(
    cor(
      x,
      target_score,
      method = "spearman",
      use = "pairwise.complete.obs"
    )
  )
})

n_use <- apply(expr_cor_z, 2, function(x) {
  sum(!is.na(x) & !is.na(target_score))
})

gene_t <- gene_rho * sqrt((n_use - 2) / (1 - gene_rho^2))

gene_p <- 2 * pt(
  q = -abs(gene_t),
  df = n_use - 2
)

cor_res <- data.frame(
  gene = names(gene_rho),
  rho = as.numeric(gene_rho),
  p_value = as.numeric(gene_p),
  n = as.numeric(n_use),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(rho), !is.na(p_value)) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    neg_log10_p = -log10(pmax(p_value, .Machine$double.xmin)),
    neg_log10_fdr = -log10(pmax(p_adj, .Machine$double.xmin)),
    rank_by_rho = rank(-rho, ties.method = "min")
  ) %>%
  arrange(desc(rho))

head(cor_res, 50)

write.csv(
  cor_res,
  file = "cor_TSES_all_genes.csv",
  row.names = FALSE
)

cor_res = read.csv(
  "cor_TSES_all_genes.csv",
  stringsAsFactors = FALSE)

# Inspect the position of CIITA in the ranked list.

ciita_rank <- cor_res %>%
  filter(gene == "CIITA")

ciita_rank

cor_res %>%
  arrange(desc(rho)) %>%
  slice(1:50)

cor_res$gene[1:41]

setdiff(cor_res$gene[1:41], unlist(tses_modules))

cor_res %>%
  arrange(rho) %>%
  slice(1:50)

library(ggplot2)
library(ggrepel)

top_pos_genes <- cor_res %>%
  arrange(desc(rho)) %>%
  slice(1:5) %>%
  pull(gene)

label_genes <- unique(c( 'NLRC5',"CIITA",unlist(tses_modules) ))  # unlist(tses_modules)

cor_res <- cor_res %>%
  mutate(
    highlight = case_when(
      gene == "CIITA" ~ "CIITA",
      gene == "NLRC5" ~ "NLRC5",
      gene %in% label_genes ~ "TSES-associated genes",
      rho > 0.3 & p_adj < 0.05 ~ "Positive",
      rho < -0.3 & p_adj < 0.05 ~ "Negative",
      TRUE ~ "Other"
    ),
    label = ifelse(gene %in% label_genes, gene, NA)
  )

p_volcano <- ggplot(
  cor_res,
  aes(x = rho, y = neg_log10_p)
) +
  geom_point(
    aes(color = highlight),
    size = 0.8,
    alpha = 0.65
  ) +
  scale_color_manual(
    values = c(
      "CIITA" = "#D73027",
      "NLRC5" = "#D73027",
      "TSES-associated genes" = "#4575B4",
      "Positive" = "#F46D43",
      "Negative" = "#74ADD1",
      "Other" = "grey75"
    )
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = c(-0.3, 0.3),
    linetype = "dotted",
    color = "grey65",
    linewidth = 0.3
  ) +
  ggrepel::geom_text_repel(
    data = cor_res %>% filter(highlight %in% c("CIITA", "TSES-associated genes")),
    aes(label = label),
    size = 3,
    max.overlaps = 50,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    min.segment.length = 0
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "Spearman correlation with TSES",
    y = expression(-log[10](P)),
    color = NULL,
    title = "Genome-wide correlation with tumor self-exposure score",
    subtitle = "TCGA pan-cancer tumor samples; expression standardized within cancer type"
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold")
  )

pdf("volcano_plot_TSES_correlation_4.pdf", width = 5, height = 3)
print(p_volcano)
dev.off()

# Repeat the association analysis for COAD and READ.

crc_samples <- cor_meta %>%
  filter(Cancer %in% c("COAD", "READ")) %>%
  pull(SampleID)

expr_crc_z <- expr_cor_z[crc_samples, , drop = FALSE]

meta_crc <- cor_meta %>%
  filter(SampleID %in% crc_samples) %>%
  arrange(match(SampleID, crc_samples))

all(rownames(expr_crc_z) == meta_crc$SampleID)

target_crc <- meta_crc$TSES

gene_rho_crc <- apply(expr_crc_z, 2, function(x) {
  suppressWarnings(
    cor(
      x,
      target_crc,
      method = "spearman",
      use = "pairwise.complete.obs"
    )
  )
})

n_crc <- apply(expr_crc_z, 2, function(x) {
  sum(!is.na(x) & !is.na(target_crc))
})

gene_t_crc <- gene_rho_crc * sqrt((n_crc - 2) / (1 - gene_rho_crc^2))

gene_p_crc <- 2 * pt(
  q = -abs(gene_t_crc),
  df = n_crc - 2
)

cor_res_crc <- data.frame(
  gene = names(gene_rho_crc),
  rho = as.numeric(gene_rho_crc),
  p_value = as.numeric(gene_p_crc),
  n = as.numeric(n_crc),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(rho), !is.na(p_value)) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    neg_log10_p = -log10(pmax(p_value, .Machine$double.xmin)),
    neg_log10_fdr = -log10(pmax(p_adj, .Machine$double.xmin)),
    rank_by_rho = rank(-rho, ties.method = "min")
  ) %>%
  arrange(desc(rho))

cor_res_crc %>%
  filter(gene == "CIITA")

cor_res_crc %>%
  slice(1:50)

write.csv(
  cor_res_crc,
  file = "CRC_Cor_TSES_all_genes.csv",
  row.names = FALSE
)

# This step uses the reviewed workbook, whose row order defines the downstream ranking.
cor_res_crc  = openxlsx::read.xlsx("CRC_cor_TSES_all_genes.xlsx",sheet = 1)

write.csv(
  cor_res_crc,
  file = "CRC_Cor_TSES_all_genes_v2.csv",
  row.names = FALSE
)

Mode_genes <- unique(c(unlist(tses_modules) ))  # unlist(tses_modules)

label_genes_selected <- c(
  "CIITA",
  "HLA-DRB1", "HLA-DMA", "HLA-DMB",
  "IFNG",
  "CXCL10", "CCR5",
  "CD8A", "GZMH",
  "CD274"
)

cor_res_crc <- cor_res_crc %>%
  mutate(
    highlight = case_when(
      gene == "CIITA" ~ "CIITA switch",
      gene %in% c("HLA-DRB1", "HLA-DMA", "HLA-DMB") ~ "MHC-II self-exposure",
      gene %in% c("IFNG") ~ "IFN inflammation",
      gene %in% c("CXCL10", "CCR5") ~ "Immune recruitment",
      gene %in% c("CD8A", "GZMH") ~ "Cytotoxic effector",
      gene %in% c("CD274") ~ "Adaptive resistance",
      gene %in% Mode_genes ~ "Model genes",
      rho > 0.3 & p_adj < 0.05 ~ "Positive",
      rho < -0.3 & p_adj < 0.05 ~ "Negative",
      TRUE ~ "Other"
    ),

    label = ifelse(gene %in% label_genes_selected, gene, NA_character_)
  )

cor_res_crc$gene[1:3]

TOPgene = setdiff(cor_res_crc$gene[1:50], unlist(tses_modules))

# Display the CRC gene associations.

top_pos_genes_crc <- cor_res_crc %>%
  arrange(desc(rho)) %>%
  slice(1:6) %>%
  pull(gene)

label_genes_crc <- unique(c("CIITA",top_pos_genes_crc))

library(ggrastr)
library(ggplot2)

p_volcano_crc <- ggplot(
  cor_res_crc,
  aes(x = rho, y = neg_log10_p)
) +
  geom_point_rast(
    aes(color = highlight),
    size = 0.9,
    alpha = 0.7,
    dpi = 600
  ) +
  scale_color_manual(
    values = c(
      "CIITA switch" = "#D73027",
      "MHC-II self-exposure" = "#4575B4",
      "IFN inflammation" = "#F46D43",
      "Immune recruitment" = "#FDAE61",
      "Cytotoxic effector" = "#1B9E77",
      "Adaptive resistance" = "#984EA3",
      "Positive" = "#F46D43",
      "Negative" = "#74ADD1",
      "Model genes" = "white",
      "Other" = "grey80"
    )
  )+
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = c(-0.3, 0.3),
    linetype = "dotted",
    color = "grey65",
    linewidth = 0.3
  ) +
  ggrepel::geom_text_repel(
    data = cor_res_crc[1:50,] %>% filter(!is.na(label)),
    aes(label = label),
    size = 3,
    max.overlaps = 50,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    min.segment.length = 0
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "Spearman correlation with TSES",
    y = expression(-log[10](P)),
    color = NULL,
    title = "Genome-wide correlation with TSES in TCGA-CRC",
    subtitle = "COAD and READ tumor samples"
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold")
  )

pdf("volcano_plot_TSES_correlation_CRC_V6.pdf", width = 6.5, height = 3)
print(p_volcano_crc)
dev.off()

library(ggplot2)

tses_modules <- c("MHC_I", "MHC_II", "Antigen_Processing", "Chemotaxis", "Inflammation")

cor_list <- lapply(tses_modules, function(mod) {
  clean_df <- na.omit(tcga_tses_meta[, c("CIITA_expr", mod)])
  res <- cor.test(clean_df$CIITA_expr, clean_df[[mod]], method = "spearman", exact = FALSE)

  data.frame(
    Module = mod,
    Correlation = as.numeric(res$estimate),
    Pvalue = as.numeric(res$p.value)
  )
})

plot_data <- do.call(rbind, cor_list)

plot_data$Label <- sapply(1:nrow(plot_data), function(i) {
  r_val <- round(plot_data$Correlation[i], 2)
  p_val <- plot_data$Pvalue[i]

  if (p_val < 0.001) {
    return(paste0("R = ", r_val, "\np < 0.001"))
  } else {
    return(paste0("R = ", r_val, "\np = ", round(p_val, 3)))
  }
})

ggplot(plot_data, aes(x = reorder(Module, Correlation), y = Correlation, fill = Correlation)) +
  geom_bar(stat = "identity", width = 0.6, color = "black") +
  geom_text(aes(label = Label,
                y = Correlation + ifelse(Correlation >= 0, 0.05, -0.05)),
            size = 3.5, fontface = "plain", lineheight = 0.9,
            hjust = ifelse(plot_data$Correlation >= 0, 0, 1)) +
  scale_fill_gradient2(low = "#5353A9", mid = "white", high = "#DD6C6C", midpoint = 0, limits = c(-1, 1)) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(-1, 1, 0.5)) +
  labs(
    title = "Correlation between CIITA and TSES Modules",
    x = "TSES Modules",
    y = "Spearman Correlation Coefficient",
    fill = "Correlation"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 12, face = "bold"),
    panel.grid.major.y = element_blank()
  )

ggsave("CIITA_TSES_5modules_correlation.pdf", width = 5.2, height = 3)

To50gene = setdiff(cor_res_crc$gene[1:50], unlist(tses_modules))

expr_mat[1:3, 1:5]

head(tcga_tses_meta)

library(ComplexHeatmap)
library(circlize)
library(grid)

crc_meta <- subset(tcga_tses_meta, Cancer %in% c("CRC","COAD","READ"))

expr_crc <- expr_mat[crc_meta$SampleID, ]

stopifnot(all(rownames(expr_crc) == crc_meta$SampleID))

top_gene <- intersect(To50gene, colnames(expr_crc))

module_names <- c(
  "MHC_I",
  "MHC_II",
  "Antigen_Processing",
  "Chemotaxis",
  "Inflammation"
)

cor_mat <- matrix(
  NA,
  nrow = length(top_gene),
  ncol = length(module_names),
  dimnames = list(top_gene, module_names)
)

p_mat <- cor_mat

for(gene in top_gene){

  gene_exp <- expr_crc[,gene]

  for(mod in module_names){

    tmp <- cor.test(
      gene_exp,
      crc_meta[[mod]],
      method = "spearman"
    )

    cor_mat[gene,mod] <- tmp$estimate
    p_mat[gene,mod] <- tmp$p.value
  }
}

p_adj <- apply(
  p_mat,
  2,
  p.adjust,
  method = "BH"
)

cor_plot <- t(cor_mat)
p_plot <- t(p_adj)

Breadth <- colSums(
  cor_plot > 0.30 &
    p_plot < 0.05
)

Strength <- colSums(
  pmax(cor_plot,0)
)

ord <- order(
  Breadth,
  Strength,
  decreasing = TRUE
)

cor_plot <- cor_plot[,ord]
p_plot <- p_plot[,ord]

sig <- matrix(
  "",
  nrow=nrow(cor_plot),
  ncol=ncol(cor_plot)
)

sig[p_plot < 0.05] <- "*"
sig[p_plot < 0.01] <- "**"
sig[p_plot < 0.001] <- "***"

P =  Heatmap(
  cor_plot,

  name = "Spearman rho",

  cluster_rows = FALSE,
  cluster_columns = FALSE,

  col = colorRamp2(
    c(-0.5,0,0.8),
    c("#2166AC","white","#B2182B")
  ),

  rect_gp = gpar(col="grey90"),

  row_names_side="left",

  row_names_gp=gpar(
    fontsize=12,
    fontface="bold"
  ),

  column_names_gp=gpar(
    fontsize=8,
    fontface=ifelse(
      colnames(cor_plot)=="CIITA",
      "bold",
      "plain"
    ),
    col=ifelse(
      colnames(cor_plot)=="CIITA",
      "#D73027",
      "black"
    )
  ),

  column_names_rot=45,

  heatmap_legend_param=list(
    title="Spearman\nρ",
    at=c(-0.5,0,0.4,0.8)
  ),

  cell_fun=function(j,i,x,y,w,h,fill){

    grid.text(
      sig[i,j],
      x,y,
      gp=gpar(fontsize=8)
    )

    if(colnames(cor_plot)[j]=="CIITA"){

      grid.rect(
        x,y,w,h,
        gp=gpar(
          fill=NA,
          col="#D73027",
          lwd=2
        )
      )

    }

  }

)

pdf(file="Top50_gene_vs_TSES_module.pdf",
    width=9,
    height=2)

print(P)
dev.off()
