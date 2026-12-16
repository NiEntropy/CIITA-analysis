# Plot selected genes across annotated CT26 populations.

dir.create("plotgene2609", showWarnings = FALSE)

library(CellChat)
library(ggplot2)
library(Seurat)
library(ggalluvial)
library(NMF)
library(presto)

sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))

# 'Epi' , 'Fibro' ,'Neutrophil','NK',"B_cells",
# "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
# "cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs"

levels = c('Epi' ,"cDC1" ,"MoDC" ,"migDC", "CD4T.Mki67" ,"CD8T.Cd14","Teff.Cd69" ,"CD8T.Mki67" , "Tex.Pdcd1" ,
           "Treg" ,"Th", "DP_T" ,
           "Mono","Macro_M1" ,"Macro_M2","Hypoxic TAMs" ,'Fibro' ,'Neutrophil','NK',"B_cells")

sce.all$celltype = factor(sce.all$celltype,levels = levels )

Idents(sce.all) =  sce.all$celltype

cellchat <- createCellChat(sce.all[,sce.all$celltype %in% levels ],
                           group.by = "ident",
                           assay = "RNA")
cellchat@data.signaling = cellchat@data

cellchat@meta[["Group"]] = factor(cellchat@meta[["Group"]],c( "NC" ,"OE"))

genes <- c("H2-Eb1",'H2-K1',"H2-Q4",'H2-T22',
           "Icosl","Icos","Cd80","Cd86","Cd28",
           "Cxcl9", "Cxcl10",'Cxcr3',"Ccl2", "Ccl3", "Ccl4", "Ccl5","Ccr5",
           "Prf1","Gzmb","Ifng")

features =rev( intersect(genes, cellchat@data.signaling@Dimnames[[1]]  ))

gg1 <- plotGeneExpression(cellchat,
                          features =features,
                          split.by = "Group", color.use = c("#00BFC4","#F8766D"),
                          colors.ggplot = T, type ="violin" );gg1

pdf(file = paste0("plotgene2609/","cytotoxicity_","cell_plotGeneExpression.pdf"),width = 7 ,height = 7.4)
print(gg1)
dev.off()
