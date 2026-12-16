# Compare cell-type proportions across CT26 groups.

library(Seurat)
library(scales)
library(dplyr)
library(ggplot2)

dir.create(file.path(Sys.getenv("CIITA_MODULE"), "20251202_Plot/"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), "20251202_Plot/"))
id = "all_cell"
res.s = c("celltype","cell_type_fine")

seur = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))
levels = c('Epi' , 'Fibro' ,'Neutrophil','NK',"B_cells",
           "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
           "cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" )

seur$celltype = factor(seur$celltype,levels = levels )

Idents(seur) =  seur$celltype

for (res in res.s[1]) {
  library(ggplot2)

  pal = hsv(seq(0,1,len=length(unique(seur@meta.data[[res]]))+1), .8,.80)  ;pal
  pal = pal[sample(length(pal))] ;pal

  df = data.frame(table(seur$Group,seur@meta.data[[res]]))
  colnames(df) = c("Group",'cell_type','CellNumber')

  # NC    OE

  df_nc = df[df$Group == 'NC',]
  # Denominators are the full cohort cell totals, including other lineages.
  df_nc$percentage = df_nc$CellNumber/ 24787 *100
  df_sd = df[df$Group == 'OE',]
  df_sd$percentage = df_sd$CellNumber/ 19338 *100

  df2 = rbind(df_nc,df_sd)

  plot_sample2 = ggplot(df2, aes(x = cell_type, y = percentage, fill = Group)) +
    geom_col(position = "fill") +
    labs(y = "Relative Abundance (%)",x = "", fill = "Group") +
    scale_fill_manual(values = c("OE" = "#DC143C", "NC" = "#2D93E0")) +
    scale_y_continuous(labels = scales::percent) +
    theme_minimal() +
    theme(#axis.text.x = element_text(angle = 45, hjust = 1),
      axis.text = element_text(size = 12),  # Axis tick labels
      axis.title = element_text(size = 14),  # Axis titles
      legend.text = element_text(size = 12),  # Legend items
      legend.title = element_text(size = 14),  # Legend title
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank())+ coord_flip();plot_sample2

  pdf(paste0(id ,'_',res,"_cell_Percentage_celltyple-TYPE2.pdf"),width = 7,height = 5)
  print(plot_sample2)
  dev.off()

  p_umap=DimPlot(seur, reduction = "umap",
                 group.by = res ,raster = F,
                 cols = pal,label.box = T ,label.size =4,
                 label = T,repel = T,label.color = "white") +ggtitle("Cell Type")  ;p_umap

  pdf(paste0(id ,'_',res,"_celltype_Dim-Plot.pdf"),width = 10,height = 9)
  print(p_umap)
  dev.off()

  # The optional marker panel needs a study-specific vector of symbols.
  if (file.exists(file.path(Sys.getenv("CIITA_MODULE"), "markers.rds"))) {
    cg <- readRDS(file.path(Sys.getenv("CIITA_MODULE"), "markers.rds"))
    p_dot = DotPlot(seur, features = c("H2-K1","H2-Q4","H2-Aa","H2-Eb1",stringr::str_to_title(unique(cg))),
                    assay='RNA' ,group.by = res  )  + coord_flip() +
      coord_flip() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1));p_dot
  
    pdf(paste0(id ,'_',res,"_celltype_DotPlot.pdf"),width = 5.6,height = 8)
    print(p_dot)
    dev.off()
  }

}

pal = hsv(seq(0,1,len=length(unique(seur@meta.data[["cell_type_main"]]))+1), .8,.70)  ;pal

p_umap=DimPlot(seur, reduction = "umap",
               group.by = "cell_type_main" ,raster = F,
               cols = pal,label.box = T ,label.size =4,
               label = T,repel = T,label.color = "white") +ggtitle("Cell Type")  ;p_umap

pdf(paste0(id ,'_',"cell_type_main_Dim-Plot.pdf"),width =6 ,height = 5)
print(p_umap)
dev.off()

p_umap=DimPlot(seur, reduction = "umap",split.by = "Group"  ,
               group.by = "cell_type_main" ,raster = F,
               cols = pal) +ggtitle("All Cell Type")  ;p_umap

pdf(paste0(id ,"Group_",'_',"cell_type_main_Dim-Plot.pdf"),width =6 ,height = 3.5)
print(p_umap)
dev.off()
