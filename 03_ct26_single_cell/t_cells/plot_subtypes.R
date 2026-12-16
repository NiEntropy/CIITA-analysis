# Display T-cell markers and subtype distributions.

library(Seurat)
library(stringr)
library(ggplot2)
dir.create("20250617_plot", showWarnings = FALSE)
library(dplyr)

cg = c(                 'PTPRC', 'CD3E', 'CD4','CD8A', #DP_T
                        'Foxp3','Ctla4',
                        'Il7r','Tcf7',# Th
                        'MKI67' ,
                        "Cd69", #CD8+ Teff
                        'Havcr2','Pdcd1',
                        'CD14' ,# Monocyte
                        "Ifng",'CXCL9','CCL3','CCL4','CCL5',"Gzmb",
                        'KRT20' # epi

)

T_celltype.sce.all.int = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sub_sce/T_celltype.sce.all.int.RDS"))

sce.all.int = T_celltype.sce.all.int[,!T_celltype.sce.all.int$celltype == "NK" ]

sce.all.int$celltype = factor(sce.all.int$celltype,levels = c("DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20" ))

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
pdf('20250617_plot/celltype_T_dot-Plot2.pdf',width = 5,height = 5)
print(p1)
dev.off()

# p_umap

dir.create(file.path(Sys.getenv("CIITA_MODULE"), "sub_sce/T-POTE/"), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), "sub_sce/T-POTE/"))
id = "T_sce"
res.s = c("celltype","cell_type_fine")
seur <- sce.all.int
res <- res.s[[1]]
pal = hsv(seq(0,1,len=length(unique(seur@meta.data[[res]]))+1 ), .8,.88)  ;pal

pal = pal[sample(length(pal)-1)]

for (res in res.s) {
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
               label = T,repel = T,label.color = "white") +ggtitle("T Cell Type")  ;p_umap

pdf(paste0(id ,'_',res,"_celltype_Dim-Plot.pdf"),width =6 ,height = 5)
print(p_umap)
dev.off()

p_dot = DotPlot(seur, features = str_to_title(unique(cg)),
        assay='RNA' ,group.by = "celltype"  )  + coord_flip() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1));p_dot

pdf(paste0(id ,'_',res,"_celltype_DotPlot.pdf"),width = 5.6,height = 8)
print(p_dot)
dev.off()

}

pal = pal[sample(length(pal))]
p_umap=DimPlot(seur, reduction = "umap",split.by = "Group"  ,
               group.by = res ,raster = F,
               cols = pal) +ggtitle("T Cell Type")  ;p_umap

pdf(paste0(id ,'_Group_',res,"_celltype_Dim-Plot.pdf"),width =6 ,height = 3.5)
print(p_umap)
dev.off()
