# Display myeloid markers and subtype distributions.

options(stringsAsFactors = F)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/libraries.R"))

cg =c( 'PTPRC', 'CD14','ITGAM' ,#Myeloid
       'XCR1','ITGAX','ITGAE',"SIRPA",#Dendritic ,#'ITGAM'-CD11b ,'ITGAX'-CD11c,ITGAE- CD103 #cDC1 SIRPA -CD172A
       'Ly6c1' , 'Ly6c2' ,'Ly6i' ,#moDC
       "CD80","CD86","CD40","CCR7",'CD83', # migDC
       'CD3D', 'CD3E','CD8A',  # pDC_CD8
       'VCAN','CCR2','NRG1',#Monocyte
       'KRT20', # epi
       'MKI67',#Proliferation
       "C1QA","C1QB","C1QC","Adgre1","TNF",#Macrophage M1
       'CD163','mmp12', 'Arg1', 'Ak4'#Macrophage M2
       )

sce.all.int = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sub_Monocyte/Monocyte_celltype.sce.all.int.RDS"))

sce.all.int$celltype = factor(sce.all.int$celltype,levels = c("cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" ))

p_dot = DotPlot(sce.all.int, features = c("H2-K1","H2-Q4","H2-Aa","H2-Eb1",str_to_title(unique(cg))),
                assay='RNA' ,group.by = "celltype"  )  + coord_flip() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1));p_dot

cg
p1 <- DotPlot(sce.all.int, features = str_to_title(unique(cg)),
              assay='RNA' ,group.by = 'celltype'  )  + coord_flip() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p1)
p_umap=DimPlot(sce.all.int, reduction = "umap"
               ,group.by = 'celltype' ,raster = F,
               label = T,repel = T)
print(p_umap)
# p1

# p_umap

dir.create(file.path(Sys.getenv("CIITA_MODULE"), "sub_Monocyte/Mono_PLOTE/"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), "sub_Monocyte/Mono_PLOTE/"))
id = "Mono_sce"
res.s = c("celltype","cell_type_fine")
seur <- sce.all.int
res <- res.s[[1]]
pal = hsv(seq(0,1,len=length(unique(seur@meta.data[[res]]))+1), .8,.88)  ;pal
pal = pal[sample(length(pal))] ;pal

for (res in res.s[1]) {
  library(ggplot2)
  seur = sce.all.int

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
    labs(y = "Cell Proportion (%)",x = "", fill = "Group") +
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

  pdf(paste0(id ,'_',res,"_cell_Percentage_celltyple-TYPE2.pdf"),width = 7,height = 2.3)
  print(plot_sample2)
  dev.off()

  p_umap=DimPlot(seur, reduction = "umap",
                 group.by = res ,raster = F,
                 cols = pal,label.box = T ,label.size =4,
                 label = T,repel = T,label.color = "white") +ggtitle("Mononuclear Cell Type")  ;p_umap

  pdf(paste0(id ,'_',res,"_celltype_Dim-Plot.pdf"),width =6 ,height = 5)
  print(p_umap)
  dev.off()

  p_dot = DotPlot(sce.all.int, features = c("H2-K1","H2-Q4","H2-Aa","H2-Eb1",str_to_title(unique(cg))),
                  assay='RNA' ,group.by = "celltype"  )  + coord_flip() +
    coord_flip() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1));p_dot

  pdf(paste0(id ,'_',res,"_celltype_DotPlot.pdf"),width = 5.6,height = 8)
  print(p_dot)
  dev.off()

}
