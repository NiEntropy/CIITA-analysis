# Recluster myeloid cells and assign study-specific subtype labels.

options(stringsAsFactors = F)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/libraries.R"))
dir.create(file.path(Sys.getenv("CIITA_MODULE"), ""), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), ""))

sce.all.int_R1 = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sce.all.int.rds"))

dir.create("sub_Monocyte")
setwd("sub_Monocyte/")
table(sce.all.int_R1$cell_type_main)
sub.sce = sce.all.int_R1[,sce.all.int_R1$cell_type_main %in% c("Monocyte" )];
sub.sce@meta.data = sub.sce@meta.data[,c(1:6,19:21)]

if(T){
  dir.create("2-harmony")
  getwd()
  setwd("2-harmony")
  source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/harmony.R"))
  sce.all.int = run_harmony(sub.sce)
  setwd('../')

}

sp='mouse'

table(Idents(sce.all.int))
table(sce.all.int$seurat_clusters)
table(sce.all.int$RNA_snn_res.0.1)
table(sce.all.int$RNA_snn_res.0.8)

dir.create('check-by-0.1')
setwd('check-by-0.1')
sel.clust = "RNA_snn_res.0.1"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident)

source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/check_markers.R"))
setwd('../')

dir.create('check-by-0.8')
setwd('check-by-0.8')
sel.clust = "RNA_snn_res.0.8"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/check_markers.R"))
setwd('../')

dir.create('celltype')
setwd('celltype')
sel.clust = "celltype"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/check_markers.R"))
setwd('../')

cg =  c( 'PTPRC', 'CD14','ITGAM' ,'CD3D', 'CD3E',  #Myeloid
         'TPSAB1', #Mast cell
         'CSF3R', 'CXCR2', 'G0S2', #Neutrophil
         'ITGAX','CD83','XCR1','ITGAE','Clec9a','Irf4',#Dendritic ,#'ITGAM'-CD11b ,'ITGAX'-CD11c,ITGAE- CD103
         'CD68', 'CD163','APOE','C1QA','C1QB','Adgre1',#Macrophage m:Adgre1(F4/80)
         'CD86',
         'VCAN','CCR2','NRG1',#Monocyte
         'MKI67') #Proliferation
cg
p1 <- DotPlot(sce.all.int, features = str_to_title(unique( cg)),
              assay='RNA' ,group.by = "RNA_snn_res.0.8")  + coord_flip() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p1
DimPlot(sce.all.int, reduction = "umap"
        ,group.by = "RNA_snn_res.0.8" ,raster = F,
        label = T,repel = T)

if(T){

  celltype=data.frame(ClusterID=0:13 ,
                      celltype=0:13)

  celltype[celltype$ClusterID %in% c( 9 ),2]='cDC1'
  celltype[celltype$ClusterID %in% c( 13 ),2]='migDC'
  celltype[celltype$ClusterID %in% c( 4,0 ),2]='MoDC'
  celltype[celltype$ClusterID %in% c( 8 ),2]='Mono'  #Monocyte
  celltype[celltype$ClusterID %in% c( 1,2,10),2]='Macro_M1'  #Macrophage
  celltype[celltype$ClusterID %in% c( 5),2]='Macro_M1.Mki67'  #Macrophage
  celltype[celltype$ClusterID %in% c( 6),2]='Macro_M2'  #Macrophage
  celltype[celltype$ClusterID %in% c( 11 ),2]='Macro.Krt20_Mki67'  #Monocyte
  celltype[celltype$ClusterID %in% c( 7 ),2]='Macro.Krt20'  #Monocyte
  celltype[celltype$ClusterID %in% c( 12 ),2]='pDC_CD8T'  #Monocyte
  celltype[celltype$ClusterID %in% c( 3 ),2]='Hypoxic TAMs'  # hypoxic TAMs tumor-associated macrophages (TAMs),

  celltype$cell_type_fine = make.unique(celltype$celltype)

  head(celltype)
  celltype
  table(celltype$celltype)
  sce.all.int@meta.data$celltype = NULL
  meta.data = sce.all.int@meta.data
  sc.celltype = celltype[match(meta.data$RNA_snn_res.0.8,celltype$ClusterID),]

  meta.data = cbind(meta.data[,c(1:6,8:17)],sc.celltype)

  sce.all.int@meta.data <- meta.data

  sce.all.int$cell_type_fine = factor(sce.all.int$cell_type_fine,levels = sort(unique(sce.all.int@meta.data$cell_type_fine)))

  Idents(sce.all.int)=sce.all.int$celltype
  table(Idents(sce.all.int))

}

table(sce.all.int$celltype)
sce.all.int = sce.all.int[,!sce.all.int$celltype %in% 0:100]
table(sce.all.int$celltype)
sce.all.int
sce.all.int$celltype[sce.all.int$celltype=='']='unknown'
table(sce.all.int$celltype)
sce.all.int=sce.all.int[,sce.all.int$celltype !='unknown']
saveRDS(sce.all.int,"Monocyte_celltype.sce.all.int.RDS")
