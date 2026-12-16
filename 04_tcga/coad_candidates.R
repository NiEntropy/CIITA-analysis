# Explore COAD candidates and associations with MHC class II expression.

library(TCGAplot)

re.crispr = readRDS("MHCII.pos_gene.rds")

library(tidyverse)
gene_info <- read.table("gencode.v26.annotation.txt",
                        header = TRUE,
                        row.names = 1,
                        stringsAsFactors = FALSE,
                        sep = "\t")

MHC.way <- c('GOCC_MHC_CLASS_I_PROTEIN_COMPLEX',
             'GOCC_MHC_CLASS_II_PROTEIN_COMPLEX',
             'GOCC_MHC_PROTEIN_COMPLEX',
             'GOMF_MHC_CLASS_I_PROTEIN_COMPLEX_BINDING',
             'GOMF_MHC_CLASS_II_PROTEIN_COMPLEX_BINDING')

MHC_gene <- openxlsx::read.xlsx("mhc_gene_sets.xlsx",sheet = 2, colNames = F)

MHC_gene = MHC_gene[MHC_gene$X1 %in% MHC.way,]
rownames(MHC_gene) = MHC_gene$X1
MHC_gene = t(MHC_gene[,-c(1:2)])
MHC_gene = as.data.frame(MHC_gene)
i = 2
colnames(MHC_gene)[i]
k = MHC_gene[,i] %>% na.omit() %>% as.character()

tpm = get_tpm("COAD")
MHC_II  = k[ k %in% colnames(tpm)]

geneX= MHC_II
geneY = intersect(re.crispr$id[c(1:8,18,50)],colnames(tpm))

method = "pearson"; lowcol = "blue"; highcol = "red"
cluster_row = F; cluster_col = F; legend = T

cancer = "COAD"
tg = subset(tpm, Group == "Tumor" ) %>%
     dplyr::select(all_of(geneX))
ic = subset(tpm, Group == "Tumor" ) %>%
     dplyr::select(all_of(geneY))

  identical(rownames(tg), rownames(ic))
  cor <- psych::corr.test(tg, ic, method = method, adjust = "none")
  cmt <- cor$r
  pmt <- cor$p
    clist = as.data.frame(cmt)
    plist = as.data.frame(pmt)

clist[is.na(clist)] = 0
plist[is.na(plist)] = 0.06
plist = as.data.frame(ifelse(plist < 0.01, "**", ifelse(plist <
                                                          0.05, "*", "")))
paletteLength <- 100
myColor <- colorRampPalette(c(lowcol, "white", highcol))(paletteLength)
myBreaks <- c(seq(min(clist), 0, length.out = ceiling(paletteLength/2) +
                    1), seq(max(clist)/paletteLength, max(clist), length.out = floor(paletteLength/2)))

library(pheatmap)
pheatmap::pheatmap(t(clist), scale = "none", legend = legend, main = paste0(cancer,"_MHC II"),
                   cluster_row = cluster_row, cluster_col = cluster_col,
                   border = NA, display_numbers = t(plist), fontsize_number = 12,
                   border_color = "white", cellwidth = 12, cellheight = 12,
                   color = myColor, breaks = myBreaks,
                   filename = paste0(cancer,"_MHC II","_heatmap.pdf"),width = 7,height = 5

)

con.gene  = c('NUFIP1','WNK4','MUC12','PKLR')

pan_boxplot(con.gene[3])

# Load necessary libraries
