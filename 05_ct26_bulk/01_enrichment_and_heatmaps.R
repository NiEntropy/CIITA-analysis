# Plot CT26 differential expression and enrichment using provider tables.

library(tidyverse)

raw.dat = data.table::fread("data/OEvsNC_deg_all.xls") %>% as.data.frame()
rownames(raw.dat) =raw.dat$gene_name

rich.dat = openxlsx::read.xlsx("data/ct26_oe_enrichment.xlsx",sheet = 1)

rich.dat$X11

dir.create("plot_20250625")

# The group vector must follow the expression column order.

# The group order follows columns 2 through 7 of the provider table.
library(ComplexHeatmap)
draw_pathway <- function(plot.dat, pathway) {

  group <- rep(c("Ciita_OE","Control"), each = 3)
  group <- factor(group, levels = c("Control","Ciita_OE"))

  ha_col <- HeatmapAnnotation(
    Group = group,
    col = list(
      Group = c(Control    = "#1f77b4",
                Ciita_OE   = "#d62728")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10),
    annotation_legend_param = list(
      title = "Group",
      at = c("Control","Ciita_OE"),
      labels = c("Control","Ciita_OE")
    )
  )

  ht <- Heatmap(
    t(plot.dat),
    name = "Z-Score",
    top_annotation = ha_col,
    column_split = group,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    col = colorRampPalette(c("#2673a3","white","#aa361d"))(50),
    heatmap_legend_param = list(
      at = c(-2,0,2),
      labels = c("-2","0","2"),
      direction = "horizontal"  ),
    column_title      = pathway,
    column_title_gp   = gpar(fontsize = 12, fontface = "bold"),
    column_title_side = "top"
  )

  draw(ht, heatmap_legend_side = "right")

  pdf(paste0("plot_20250625/",pathway,"_heamap_1.pdf"),height =7, width= 4)

  draw(ht, heatmap_legend_side = "bottom")

  dev.off()
}
library(homologene)

# Inspect chemokine genes in the enrichment table.
pathway = "chemokine genes"
genes = rich.dat[1:4,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1, drop = FALSE]
draw_pathway(plot.dat, pathway)

rich.dat$X11
pathway = "mononuclear cell proliferation"
genes = rich.dat[20,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1, drop = FALSE]
draw_pathway(plot.dat, pathway)

#MHC class II protein complex assembly

rich.dat$X11
pathway = "MHC class II protein complex assembly"
genes = rich.dat[32,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1, drop = FALSE]
draw_pathway(plot.dat, pathway)

#antigen processing and presentation of peptide antigen via MHC class I

rich.dat$X11
pathway = "MHC-I Ag Processing-Presentation"
genes = rich.dat[30,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1, drop = FALSE]
draw_pathway(plot.dat, pathway)

pathway = "CD4 T cell activation-proliferation"
genes = rich.dat[13:14,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()
library(tidyverse)
library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1]

if(T) {
  group <- rep(c("Ciita_OE","NC"), each = 3)
  group <- factor(group, levels = c("NC","Ciita_OE"))

  ha_col <- HeatmapAnnotation(
    Group = group,
    col = list(
      Group = c(NC    = "#1f77b4",
                Ciita_OE   = "#d62728")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10),
    annotation_legend_param = list(
      title = "Group",
      at = c("NC","Ciita_OE"),
      labels = c("NC","Ciita_OE")
    )
  )

  ht <- Heatmap(
    t(plot.dat),
    name = "Z-Score",
    top_annotation = ha_col,
    column_split = group,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    col = colorRampPalette(c("#2673a3","white","#aa361d"))(50),
    heatmap_legend_param = list(
      at = c(-2,0,2),
      labels = c("-2","0","2"),
      direction = "horizontal"  ),
    column_title      = pathway,
    column_title_gp   = gpar(fontsize = 12, fontface = "bold"),
    column_title_side = "top"
  )

  draw(ht, heatmap_legend_side = "bottom")

  pdf(paste0("plot_20250625/",pathway,"_heamap_1.pdf"),height = 4, width= 4)

  draw(ht, heatmap_legend_side = "bottom")

  dev.off()
}

pathway = "CD8 T cell activation-proliferation"
genes = rich.dat[10:12,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1]

rich.dat$X11
pathway = "macrophage activation-chemotaxis"
genes = rich.dat[16:17,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1]
if(T) {
  group <- rep(c("Ciita_OE","Control"), each = 3)
  group <- factor(group, levels = c("Control","Ciita_OE"))

  ha_col <- HeatmapAnnotation(
    Group = group,
    col = list(
      Group = c(Control    = "#1f77b4",
                Ciita_OE   = "#d62728")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10),
    annotation_legend_param = list(
      title = "Group",
      at = c("Control","Ciita_OE"),
      labels = c("Control","Ciita_OE")
    )
  )

  ht <- Heatmap(
    t(plot.dat),
    name = "Z-Score",
    top_annotation = ha_col,
    column_split = group,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    col = colorRampPalette(c("#2673a3","white","#aa361d"))(50),
    heatmap_legend_param = list(
      at = c(-2,0,2),
      labels = c("-2","0","2"),
      direction = "horizontal"  ),
    column_title      = pathway,
    column_title_gp   = gpar(fontsize = 12, fontface = "bold"),
    column_title_side = "top"
  )

  draw(ht, heatmap_legend_side = "bottom")

  pdf(paste0("plot_20250625/",pathway,"_heamap_1.pdf"),height = 4, width= 4)

  draw(ht, heatmap_legend_side = "bottom")

  dev.off()
}

rich.dat$X11
pathway = "mononuclear cell migration"
genes = rich.dat[22,"geneName"]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1]
if(T) {
  group <- rep(c("Ciita_OE","Control"), each = 3)
  group <- factor(group, levels = c("Control","Ciita_OE"))

  ha_col <- HeatmapAnnotation(
    Group = group,
    col = list(
      Group = c(Control    = "#1f77b4",
                Ciita_OE   = "#d62728")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10),
    annotation_legend_param = list(
      title = "Group",
      at = c("Control","Ciita_OE"),
      labels = c("Control","Ciita_OE")
    )
  )

  ht <- Heatmap(
    t(plot.dat),
    name = "Z-Score",
    top_annotation = ha_col,
    column_split = group,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    col = colorRampPalette(c("#2673a3","white","#aa361d"))(50),
    heatmap_legend_param = list(
      at = c(-2,0,2),
      labels = c("-2","0","2"),
      direction = "horizontal"  ),
    column_title      = pathway,
    column_title_gp   = gpar(fontsize = 12, fontface = "bold"),
    column_title_side = "top"
  )

  draw(ht, heatmap_legend_side = "bottom")

  pdf(paste0("plot_20250625/",pathway,"_heamap_1.pdf"),height = 4, width= 4)

  draw(ht, heatmap_legend_side = "bottom")

  dev.off()
}

rich.dat$X11
pathway = "Endo Ag processing-presentation"
genes = rich.dat[28,"geneName"] ;rich.dat$Description[61]
genes_1 = str_split(genes,"/") %>% unlist() %>% unique()

library(ComplexHeatmap)
exps <- t(raw.dat[,2:7])
exps2 <- scale(exps)
plot.dat = exps2[,genes_1]
if(T) {
  group <- rep(c("Ciita_OE","Control"), each = 3)
  group <- factor(group, levels = c("Control","Ciita_OE"))

  ha_col <- HeatmapAnnotation(
    Group = group,
    col = list(
      Group = c(Control    = "#1f77b4",
                Ciita_OE   = "#d62728")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 10),
    annotation_legend_param = list(
      title = "Group",
      at = c("Control","Ciita_OE"),
      labels = c("Control","Ciita_OE")
    )
  )

  ht <- Heatmap(
    t(plot.dat),
    name = "Z-Score",
    top_annotation = ha_col,
    column_split = group,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    col = colorRampPalette(c("#2673a3","white","#aa361d"))(50),
    heatmap_legend_param = list(
      at = c(-2,0,2),
      labels = c("-2","0","2"),
      direction = "horizontal"  ),
    column_title      = pathway,
    column_title_gp   = gpar(fontsize = 12, fontface = "bold"),
    column_title_side = "top"
  )

  draw(ht, heatmap_legend_side = "bottom")

  pdf(paste0("plot_20250625/",pathway,"_heamap_1.pdf"),height = 4, width= 4)

  draw(ht, heatmap_legend_side = "bottom")

  dev.off()
}

library(dplyr)
library(ggplot2)
library(RColorBrewer)

# Use the second worksheet for the enrichment summary.
rich.dat = openxlsx::read.xlsx("data/ct26_oe_enrichment.xlsx",sheet = 2)

rich.dat <- mutate(rich.dat,
                      RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))

rich.dat =rich.dat[!duplicated(rich.dat$Description),]
rich.dat$pathway <- factor(rich.dat$Description,levels = rev(rich.dat$Description))

mytheme <- theme(axis.title = element_text(size = 13),
                 axis.text = element_text(size = 11),
                 plot.title = element_text(size = 14,
                                           hjust = 0.5,
                                           face = "bold"),
                 legend.title = element_text(size = 13),
                 legend.text = element_text(size = 11))

p1 <- ggplot(data = rich.dat,
             aes(x = -log10(pvalue), y = pathway, fill = RichFactor)) +
  scale_fill_distiller(palette = "Blues",direction = 1) +
  geom_bar(stat = "identity", width = 0.8) +
  labs(x = "-log10(pvalue)", y = "pathway", title = "GO enrichment barplot") +
  theme_bw() + mytheme

pdf(paste0("plot_20250625/","barplot_rich_2.pdf"),width = 12 ,height = 5)
print(p1)
dev.off()
