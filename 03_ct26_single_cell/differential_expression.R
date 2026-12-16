# Compare CT26 groups within annotated cell populations and plot pathway results.

library(dplyr)

dir.create(file.path(Sys.getenv("CIITA_MODULE"), "differential_expression/"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), "differential_expression/"))

library(CellChat)
library(ggplot2)
library(Seurat)
library(ggalluvial)
library(NMF)
library(presto)

sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))

options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(data.table)
library(scRNAtoolVis)

# find markers  stem

sce.all$celltype.group <- paste(sce.all$cell_type_fine, sce.all$Group, sep = "_")

Idents(sce.all) <- "celltype.group"

mydeg_AN <- FindMarkers(sce.all,ident.1 = "CD8T.Cd14_OE" ,ident.2 = "CD8T.Cd14_NC" , verbose = FALSE, test.use = 'wilcox',min.pct = 0.001)
head(mydeg_AN)

mydeg_AN$Gene <- rownames(mydeg_AN)
mydeg_AN$cluster <- c("CD8T.Cd14")

stem <- mydeg_AN

#cell_type_fine

deg_list = list()
cells =  unique(sce.all$cell_type_fine)

for(ct in cells) {

  ident1 = paste0(ct,"_OE")
  ident2 = paste0(ct,"_NC")

  if(ident1 %in% Idents(sce.all) & ident2 %in% Idents(sce.all)) {
    message("Cell type",ct)

    deg <- FindMarkers(sce.all,ident.1 = ident1 ,ident.2 = ident2 ,
                verbose = FALSE, test.use = 'wilcox',min.pct = 0.001)
    deg$Gene <- rownames(deg)
    deg$cluster <- ct
    deg_list[[ct]] = deg

  }

}

deg_all = do.call(rbind, deg_list)

# Export comparisons by cell subtype.
 openxlsx::write.xlsx(deg_all,file = "scRNA_DEG_all_cells.xlsx")

# cell main
 # find markers

 sce.all$celltype.group <- paste(sce.all$cell_type_main, sce.all$Group, sep = "_")

 Idents(sce.all) <- "celltype.group"

 #cell_type_main

 deg_list = list()
 cells =  unique(sce.all$cell_type_main)

 for(ct in cells) {

   ident1 = paste0(ct,"_OE")
   ident2 = paste0(ct,"_NC")

   if(ident1 %in% Idents(sce.all) & ident2 %in% Idents(sce.all)) {
     message("Cell type",ct)

     deg <- FindMarkers(sce.all,ident.1 = ident1 ,ident.2 = ident2 ,
                        verbose = FALSE, test.use = 'wilcox',min.pct = 0.001)
     deg$Gene <- rownames(deg)
     deg$cluster <- ct
     deg_list[[ct]] = deg

   }

 }

 deg_all = do.call(rbind, deg_list)

# Export comparisons by major lineage.
 openxlsx::write.xlsx(deg_all,file = "main type_scRNA_DEG_all_cells.xlsx")

 library(ggplot2)
 library(dplyr)

 rich.dat = openxlsx::read.xlsx("enrichment/T_up_PathAnalysis/T_up.xlsx",sheet =2 )

 title = "T Cell Pathway Enrichment: OE vs NC"
 rich.dat$PathwayTerm <- factor(rich.dat$PathwayTerm,
                                levels = rich.dat$PathwayTerm[order(rich.dat$`(-log10P)`)])

 p <- ggplot(rich.dat,
             aes(x = Enrichment,
                 y = PathwayTerm, #PathwayTerm
                 size = DifGene,
                 color = `(-log10P)`  )) +
   geom_point(alpha = 0.8) +

   scale_size(range = c(1,7)) +
   scale_color_gradient(low = "#6BAED6", high = "#DE2D26") +

   labs(x = "Rich Factor",
        y = "",
        size = "Num.Gene",
        color = "-log10(P)",
        title = title ) +

   theme_bw(base_size = 10) +
   theme(panel.grid = element_blank(),
         axis.text.y = element_text(size = 7),
         plot.title = element_text(hjust = 0.5)); p

 pdf(paste0( str_sub(title,1,10),"_Bubble plot_rich_2.pdf"),width = 5.5 ,height = 3.6)
 print(p)
 dev.off()
