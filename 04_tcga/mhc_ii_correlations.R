# Evaluate correlations with MHC class II genes and inspect selected survival curves.

library(TCGAplot)

tpm = readRDS("all_cancers_tpm_data.rds")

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

# Select genes belonging to MHC-related GO sets.
MHC_gene <- openxlsx::read.xlsx("mhc_gene_sets.xlsx",sheet = 2, colNames = F)

MHC_gene = MHC_gene[MHC_gene$X1 %in% MHC.way,]
rownames(MHC_gene) = MHC_gene$X1
MHC_gene = t(MHC_gene[,-c(1:2)])
MHC_gene = as.data.frame(MHC_gene)
i = 2
colnames(MHC_gene)[i]
k = MHC_gene[,i] %>% na.omit() %>% as.character()

MHC_II  = k[ k %in% colnames(tpm)][-1]

  genes = c('CIITA','NUFIP1', 'WNK4' , 'MUC12', 'PKLR' , 'C1orf53' , 'COA4', 'POLR3E','STAT1')

  checkpoint = MHC_II[-1]
  cancers = get_cancers() %>%  as.data.frame() ;  cancers = unique(cancers$Var1)

# Build a cancer-by-gene matrix of Pearson correlations.
  for(gene in genes){

    if(T){

 method = "pearson"; lowcol = "blue"; highcol = "red"
            cluster_row = F; cluster_col = T; legend = T

    clist = list()
    plist = list()
    checkpoint = checkpoint
    checkpoint = checkpoint[checkpoint %in% colnames(tpm)]
    for (cancer in cancers) {
      tg = subset(tpm, Group == "Tumor" & Cancer == cancer) %>%
        dplyr::select(all_of(gene))
      ic = subset(tpm, Group == "Tumor" & Cancer == cancer) %>%
        dplyr::select(all_of(checkpoint))
      identical(rownames(tg), rownames(ic))
      cor <- psych::corr.test(tg, ic, method = method, adjust = "none")
      cmt <- cor$r
      pmt <- cor$p
      clist[[cancer]] = as.data.frame(cmt)
      plist[[cancer]] = as.data.frame(pmt)
    }
    clist = do.call(rbind, clist)
    plist = do.call(rbind, plist)
    clist[is.na(clist)] = 0
    plist[is.na(plist)] = 0.06
    plist = as.data.frame(ifelse(plist < 0.01, "**", ifelse(plist <
                                                              0.05, "*", "")))
    paletteLength <- 100
    myColor <- colorRampPalette(c(lowcol, "white", highcol))(paletteLength)
    myBreaks <- c(seq(min(clist), 0, length.out = ceiling(paletteLength/2) +
                        1), seq(max(clist)/paletteLength, max(clist), length.out = floor(paletteLength/2)))

    library(pheatmap)
    pheatmap::pheatmap(t(clist), scale = "none", legend = legend, main = paste0(gene,"_MHC II"),
                       cluster_row = cluster_row, cluster_col = cluster_col,
                       border = NA, display_numbers = t(plist), fontsize_number = 12,
                       border_color = "white", cellwidth = 12, cellheight = 12,
                       color = myColor, breaks = myBreaks,
                       filename = paste0(gene,"_MHC II",colnames(tpm)[1],"_heatmap.pdf"),width = 10,height = 5
                       )

    }

  }

  methy_kmplot(cancer,gene,palette='aaas')

  pan_forest(gene,adjust=F)
  get_cancers()

  cancers = c("THCA","TGCT","KICH")
  gene = "TAPBP"
  palette =c(  "#DD6C6C", "#5353A9")
  #THCA,TGCT,KICH

for(cancer in cancers) {

   pdf(paste0("survival_",cancer,"_",gene,"_tcga_kmplot.pdf"),

     width = 4.9, height = 5,
     pointsize = 1)
  print( tcga_kmplot(cancer, gene, palette = palette) )

  dev.off()

}

  pdf(paste0("CX_tcf7l22025/",cancer,"_",gene,"_deg.pdf"),
      width = 9.6 , height = 7.5,
      pointsize = 1)
  gene_coexp_heatmap("COAD",gene)
  dev.off()
