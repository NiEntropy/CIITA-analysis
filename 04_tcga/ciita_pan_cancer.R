# Plot expression, immune associations and molecular features across TCGA cohorts.

library(tidyverse)
library(ggplot2)
library(ggpubr)
library(TCGAplot)
library(patchwork)
con.gene = c("CIITA","TAPBP")
tpm = readRDS("all_cancers_tpm_data.rds")

# Inspect expression and immune associations for each requested gene.
for(gene in con.gene){

  # Define custom colors for groups
  custom_colors <- c("Normal" =  "#0082CE", "Tumor" =  "#CC476B")

  # Create the boxplot with custom colors
  p1 = tcga_boxplot("COAD", gene) +
    scale_color_manual(values = custom_colors)

  p2 = paired_boxplot("COAD",gene)+
    scale_color_manual(values = custom_colors)

  p3 = gene_stage("COAD",gene)+
    scale_color_manual(values = rev(c("#C63BB4", "#8A5FD6", "#0084CC", "#00959C")))

  p4 = gene_3age("COAD",gene, age1=40, age2=60)+
    scale_color_manual(values = rev(c("#C63BB4", "#8A5FD6", "#0084CC", "#00959C")))

  p5 = gene_gender("COAD",gene)+
    scale_color_manual(values =  rev(c("#C63BB4", "#8A5FD6", "#0084CC", "#00959C")))

  pdf(paste0(gene,"_boxplot.pdf"),width = 7,height = 7)
  print(
    p1 + p2 + p3 + p4 + p5 + plot_layout(ncol = 3)
  )
  dev.off()

}
for(gene in con.gene){

  pdf(paste0(gene,"pancancer_boxplot.pdf"),width = 10,height =8)
  pA = pan_paired_boxplot(gene,legend = "none")+
    scale_color_manual(values = custom_colors)

  pB = pan_boxplot(gene,legend = "none")+
    scale_fill_manual(values = custom_colors)

  print(pB / pA)

  dev.off()

}

# heatmap
for(gene in con.gene)
{
pdf(paste0(gene,"_gene_checkpoint_heatmap.pdf"),width = 17,height =13)
gene_checkpoint_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

pdf(paste0(gene,"_gene_chemokine_heatmap.pdf"),width = 16,height =16)
gene_chemokine_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

pdf(paste0(gene,"_gene_receptor_heatmap.pdf"),width = 14,height =8)
gene_receptor_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

pdf(paste0(gene,"_gene_immustimulator_heatmap.pdf"),width = 16,height =16)
gene_immustimulator_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

pdf(paste0(gene,"_gene_immuinhibitor_heatmap.pdf"),width = 16,height =16)
gene_immuinhibitor_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

pdf(paste0(gene,"_gene_immucell_heatmap.pdf"),width = 16,height =16)
gene_immucell_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

#ESTIMATE score
pdf(paste0(gene,"_gene_immunescore_heatmap.pdf"),width = 16,height =16)
gene_immunescore_heatmap(gene,method="pearson",lowcol="blue",highcol="red",cluster_row=T,cluster_col=T,legend=T)
dev.off()

}

for(gene in con.gene)
  {

  pdf(paste0(gene,"_gene_TMB_radar.pdf"),width = 7,height =7)
  gene_TMB_radar(gene,method = "pearson")
  dev.off()

  pdf(paste0(gene,"_gene_MSI_radar.pdf"),width = 7,height =7)
  gene_MSI_radar(gene,method = "pearson")
  dev.off()

  #  forest
pdf(paste0(gene,"_pan_forest.pdf"),width = 7,height =7)
pan_forest(gene,adjust=F)
dev.off()

# cancer
cancer = "COAD"

pdf(paste0(gene,"_gene_deg_heatmap.pdf"),width = 14,height =10)
gene_deg_heatmap(cancer, gene,top_n=20)
dev.off()

pdf(paste0(gene,"_gene_gsea_go.pdf"))
gene_gsea_go(cancer,gene)
dev.off()

pdf(paste0(gene,"_gene_gsea_kegg.pdf"))
gene_gsea_kegg(cancer,gene)
dev.off()

pdf(paste0(gene,"_gene_coexp_heatmap.pdf"),width = 14,height =11)
gene_coexp_heatmap(cancer,gene,top_n=20, method="pearson")
dev.off()

cancers = c("READ","COAD","PCPG")
gene = "CIITA"
palette =c(  "#DD6C6C", "#5353A9")

for(cancer in cancers) {

  pdf(paste0("survival_",cancer,"_",gene,"_tcga_kmplot.pdf"),

      width = 4.9, height = 5,
      pointsize = 1)
  print( tcga_kmplot(cancer, gene, palette = palette) )

  dev.off()
}

pdf(paste0(gene,"_methy_kmplot.pdf"), width = 4.9, height = 5,
    pointsize = 1)
methy_kmplot(cancer,gene,palette='jco')
dev.off()
}

# Geneset based analysis
