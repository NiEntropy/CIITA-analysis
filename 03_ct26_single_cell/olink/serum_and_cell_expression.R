# Compare serum Olink measurements with expression in CT26 cell populations.

library(Seurat)
library(CellChat)
cellchat <- readRDS("all_networks/merged_cellchat.rds")
library(ggplot2)
library(dplyr)

# olinnkR

olink.dat =data.table::fread(file.path(Sys.getenv("CIITA_MODULE"), "olink_dat/ttest_result_OE_vs_NC_annotation_all.xls"))

library(tidyverse)
library(stringr)

features = intersect(cellchat@data.signaling@Dimnames[[1]],olink.dat$Assay)

levels(cellchat@meta$datasets)
gg1 <- plotGeneExpression(cellchat,
                          features = c("H2-Eb1",str_to_title(c('GZMA'))),#signaling = pathways.show,
                          split.by = "datasets", color.use = c("#00BFC4","#F8766D"),
                          colors.ggplot = T, type ="violin" );gg1

pdf(file = paste0(file.path(Sys.getenv("CIITA_MODULE"), "olink_dat/"),"plotGeneExpression.pdf"),width = 12 ,height = 6)
print(gg1)
dev.off()

# Inspect expression in the annotated tumor cell populations.
sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))
Idents(sce.all) =  sce.all$celltype
cellchat_all <- createCellChat(sce.all[,sce.all$celltype %in%
                                         c('NK',
                                           "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20")],
                           group.by = "ident",
                           assay = "RNA")
cellchat_all@data.signaling = cellchat_all@data

features =rev( intersect(c("H2-Eb1",str_to_title(c('GZMA','GZMB','GZMK',
                                                   "Prf1","Fasl","Tnfsf10",
                                                   "Ifng","Tnf", 'IL2', 'IL12' ,
                                                   "Cxcr3", "Cxcl9" ,"Cxcl10","Cxcl11","Ccr5","Ccl2","Ccl3","Ccl4","Ccl5"
))), cellchat_all@data.signaling@Dimnames[[1]]  ))

cellchat_all@meta[["Group"]] = factor(cellchat_all@meta[["Group"]],c( "NC" ,"OE"))

#            'NK',
#            "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
#            "cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" )

levels = c(    "CD8T.Cd14","CD8T.Krt20",
           "DP_T" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" ,"Treg" ,"Th","CD4T.Mki67" ,'NK' )

cellchat_all@idents = factor(cellchat_all@idents ,levels =levels)

gg1 <- plotGeneExpression(cellchat_all,
                          features =features,#signaling = pathways.show,
                          split.by = "Group", color.use = c("#00BFC4","#F8766D"),
                          colors.ggplot = T, type ="violin" );gg1

pdf(file = paste0(file.path(Sys.getenv("CIITA_MODULE"), "olink_dat/"),"cytotoxicity_","Tcell_plotGeneExpression.pdf"),width = 7 ,height = 7.4)
print(gg1)
dev.off()

# Mye
if(F){

# Review selected myeloid markers.
  sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))
  Idents(sce.all) =  sce.all$celltype

  levels =    c("pDC_CD8T","cDC1" ,"MoDC" ,"migDC","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs",'Neutrophil' )

  cellchat_all <- createCellChat(sce.all[,sce.all$celltype %in%  levels],
                                 group.by = "ident",
                                 assay = "RNA")
  cellchat_all@data.signaling = cellchat_all@data

  features =rev( intersect(c("H2-Eb1",str_to_title(c('GZMA','GZMB','GZMK',
                                                 "Prf1","Fasl","Tnfsf10",
                                                 "Ifng","Tnf", 'IL2', 'IL12' ,
                                                 "Cxcr3", "Cxcl9" ,"Cxcl10","Cxcl11","Ccr5","Ccl2","Ccl3","Ccl4","Ccl5"
                                                 ))), cellchat_all@data.signaling@Dimnames[[1]]  ))

  cellchat_all@meta[["Group"]] = factor(cellchat_all@meta[["Group"]],c( "NC" ,"OE"))

  #            'NK',
  #            "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
  #            'Neutrophil',"cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" )

  cellchat_all@idents = factor(cellchat_all@idents ,levels =levels)

  gg1 <- plotGeneExpression(cellchat_all,
                            features =features,#signaling = pathways.show,
                            split.by = "Group", color.use = c("#00BFC4","#F8766D"),
                            colors.ggplot = T, type ="violin" );gg1

  pdf(file = paste0(file.path(Sys.getenv("CIITA_MODULE"), "olink_dat/"),"cytotoxicity_","Mye_cell_plotGeneExpression.pdf"),width = 7 ,height = 7.4)
  print(gg1)
  dev.off()

}

if(F){

sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))
levels = c('Epi' , 'Fibro' ,'Neutrophil','NK',"B_cells",
           "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
           "cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" )

Idents(sce.all) =  sce.all$celltype

cellchat_all <- createCellChat(sce.all[,sce.all$celltype %in%  levels],
                               group.by = "ident",
                               assay = "RNA")
cellchat_all@data.signaling = cellchat_all@data

sce.all@meta.data[["Group"]] = factor(sce.all@meta.data[["Group"]],c( "NC" ,"OE"))

#                                                "CR2","MS4A1",
#                                                "Ifng","Tnf",
#                                                "Cxcr3", "Cxcl9" ,"Cxcl10","Cxcl11","Ccr5","Ccl2","Ccl3","Ccl4","Ccl5",
#                                                "Prf1","Fasl","Tnfsf10"))),

features = intersect(c("H2-Eb1",str_to_title(c( 'PTPRC', 'CD14','ITGAM' ,#Myeloid
                                                'XCR1','ITGAX','ITGAE',"SIRPA",#Dendritic ,#'ITGAM'-CD11b ,'ITGAX'-CD11c,ITGAE- CD103 #cDC1 SIRPA -CD172A
                                                'Ly6c1' , 'Ly6c2' ,'Ly6i' ,#moDC
                                                "CD80","CD86","CD40","CCR7",'CD83', # migDC
                                                'CD3D', 'CD3E','CD8A',  # pDC_CD8
                                                'VCAN','CCR2','NRG1',#Monocyte
                                                'KRT20', # epi
                                                'MKI67',#Proliferation
                                                "C1QA","C1QB","C1QC","Adgre1","TNF",#Macrophage M1
                                                'CD163','mmp12', 'Arg1', 'Ak4'#Macrophage M2
) )),
                     cellchat_all@data.signaling@Dimnames[[1]])

cellchat_all@idents = factor(cellchat_all@idents ,levels =levels)

gg1 <- plotGeneExpression(cellchat_all,
                          features =features,#signaling = pathways.show,
                          split.by = "Group", color.use = c("#00BFC4","#F8766D"),
                          colors.ggplot = T, type ="violin" );gg1

pdf(file = paste0(file.path(Sys.getenv("CIITA_MODULE"), "olink_dat/"),"Mye_maker","_all_cell_plotGeneExpression.pdf"),width = 10 ,height = 10)
print(gg1)
dev.off()

}

# CD137
features = intersect(c("H2-Eb1",str_to_title(c( 'GZMA','GZMB','GZMK',
                                                "Prf1","Fasl","Tnfsf10",
                                                "Ifng","Tnf", 'IL2', 'IL12' ,
                                                "Cxcr3", "Cxcl9" ,"Cxcl10","Cxcl11","Ccr5","Ccl2","Ccl3","Ccl4","Ccl5",
                                                'Tnfrsf9','Tnfsf9','CD14','ITGAM'
) )),
cellchat_all@data.signaling@Dimnames[[1]])
gg1 <- plotGeneExpression(cellchat_all,
                          features =features,#signaling = pathways.show,
                          split.by = "Group", color.use = c("#00BFC4","#F8766D"),
                          colors.ggplot = T, type ="violin" );gg1

pdf(file = paste0(file.path(Sys.getenv("CIITA_MODULE"), "olink_dat/"),"CD137","_all_cell_plotGeneExpression.pdf"),width = 10 ,height = 10)
print(gg1)
dev.off()
