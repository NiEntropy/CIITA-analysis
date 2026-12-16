# Read 10x matrices, filter cells, integrate samples and annotate CT26 cell populations.

dir.create("20250617_plot", showWarnings = FALSE)

options(stringsAsFactors = F)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/libraries.R"))

# Each sample directory contains a 10x feature-barcode matrix.
dir='RAW'
samples=list.files( dir, recursive = T)
samples=unique(dirname(samples))
samples
sceList = lapply(samples,function(pro){

  print(pro)
  tmp = Read10X(file.path(dir,pro ) )
  print(dim(tmp))
  if(length(tmp)==2){
    ct = tmp[[1]]
  }else{ct = tmp}
  print(dim(ct))
  sce =CreateSeuratObject(counts =  ct ,
                          project = str_split(pro,'[.]')[[1]][1]  ,
                          min.cells = 5,
                          min.features = 300 )
  return(sce)
})
do.call(rbind,lapply(sceList, dim))

sce.all=merge(x=sceList[[1]],
              y=sceList[ -1 ]  )

sp='mouse'

# Review quality metrics and filter cells.
dir.create("./1-QC")
setwd("./1-QC")
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/qc.R"))
sce.all.filt = basic_qc(sce.all)
print(dim(sce.all))
print(dim(sce.all.filt))
setwd('../')

# Integrate the filtered object and compare clustering resolutions.
if(T){
  dir.create("2-harmony")
  getwd()
  setwd("2-harmony")
  source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/harmony.R"))
  sce.all.int = run_harmony(sce.all.filt)
  setwd('../')

}

dir.create('check-by-0.1')

# Run marker checks at each selected resolution.
setwd('check-by-0.1')
sel.clust = "RNA_snn_res.0.1"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident)

source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/check_markers.R"))
setwd('../')

dir.create('check-by-0.5')
setwd('check-by-0.5')
sel.clust = "RNA_snn_res.0.5"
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

# Review lineage markers before assigning the study-specific cluster labels.
if(T){

  cg = c(                 'CD19', 'CD79A', 'MS4A1' ,'CD20', 'CD22',  # B cell
                            'EPCAM' , 'KRT19','KRT7','KRT18','KRT8','KRT20', # epi
                            'DCN', 'LUM',  'GSN' , ## mouse PDAC fibo
                            'CD68', 'CD163', 'CD14', # monocyte
                            'KLRB1','NCR1', # NK
                            'PTPRC', 'CD3D', 'CD3E', 'CD4','CD8A', #T
                            'MKI67'
  )

  cg = c( 'PTPRC', 'CD14','ITGAM' ,'CD3D', 'CD3E',  #Myeloid
                      'TPSAB1', #Mast cell
                      'CSF3R', 'CXCR2', 'G0S2', #Neutrophil
                      'ITGAX','CD83','XCR1','ITGAE',#Dendritic ,#'ITGAM'-CD11b ,'ITGAX'-CD11c,ITGAE- CD103
                      'CD68', 'CD163','APOE','C1QA','C1QB',#Macrophage m:Adgre1(F4/80)
                      'VCAN','CCR2','NRG1',#Monocyte
                      'MKI67') #Proliferation

  p1 <- DotPlot(sce.all.int, features = str_to_title(unique(cg)),
                assay='RNA' ,group.by = 'RNA_snn_res.0.8'  )  + coord_flip() +
    coord_flip() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  print(p1)
  p_umap=DimPlot(sce.all.int, reduction = "umap"
                 ,group.by = 'RNA_snn_res.0.8' ,raster = F,
                 label = T,repel = T)
  print(p_umap)
  p1 + p_umap

  celltype=data.frame(ClusterID=0:22,celltype=0:22 ,
                      cell_type_fine = 0:22,cell_type_main = 0:22 )
  celltype[celltype$ClusterID %in% c( 12 ),2]='CD4_T_cells'
  celltype[celltype$ClusterID %in% c(11,19 ),2]='CD8_T_cells'
  celltype[celltype$ClusterID %in% c( 21),2]='B_cells'
  celltype[celltype$ClusterID %in% c( 7 ),2]='Monocyte'
  celltype[celltype$ClusterID %in% c( 5,16,22,15 ),2]='Macrophage'
  celltype[celltype$ClusterID %in% c(20  ),2]='DC'
  celltype[celltype$ClusterID %in% c( 14 ),2]='Neutrophil'
  celltype[celltype$ClusterID %in% c( 17 ),2]='NK'
  celltype[celltype$ClusterID %in% c( 18 ),2]='Fibro'
  celltype[celltype$ClusterID %in% c( 0,1,2,3,4,6,8,9,10,13),2]='Epi'

  celltype$cell_type_fine = make.unique(celltype$celltype)

  celltype[celltype$ClusterID %in% c(11,19,12 ),2]='T_cells'
  celltype[celltype$ClusterID %in% c( 21),2]='B_cells'
  celltype[celltype$ClusterID %in% c( 17 ),2]='NK'
  celltype[celltype$ClusterID %in% c( 7,20,5,16,22,15 ),2]='Monocyte'
  celltype[celltype$ClusterID %in% c( 14 ),2]='Neutrophil'
  celltype[celltype$ClusterID %in% c( 18 ),2]='Fibro'
  celltype[celltype$ClusterID %in% c( 0,1,2,3,4,6,8,9,10,13),2]='Epi'

  celltype$cell_type_main = celltype$celltype

  head(celltype)
  celltype
  table(celltype$celltype)
  sce.all.int@meta.data$celltype = NULL
  meta.data = sce.all.int@meta.data
  sc.celltype = celltype[match(meta.data$RNA_snn_res.0.8,celltype$ClusterID),]

  meta.data = cbind(meta.data[,0:16],sc.celltype)
  meta.data$Group = ifelse(meta.data$orig.ident %in%  c("oe-1","oe-2" ) , "OE","NC")

  sce.all.int@meta.data <- `meta.data`

  sce.all.int$cell_type_fine = factor(sce.all.int$cell_type_fine,levels = sort(unique(sce.all.int$cell_type_fine)))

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

if("celltype" %in% colnames(sce.all.int@meta.data ) ){

  sel.clust = "celltype"
  sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
  table(sce.all.int@active.ident)

  dir.create('check-by-celltype')
  setwd('check-by-celltype')
  source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/check_markers.R"))
  setwd('../')
  getwd()
  phe=sce.all.int@meta.data
  save(phe,file = 'phe.Rdata')
  pdf('celltype-vs-orig.ident.pdf',width = 10)
  gplots::balloonplot(table(sce.all.int$celltype,sce.all.int$orig.ident))
  dev.off()
}

# sce.all.int

# sce.main.1000

# Inspect the marker rankings for the selected resolution.
load(file =  'check-by-0.8/qc-_marker_cosg.Rdata')
head(marker_cosg)

library(dplyr)
cat(paste0('cluster',0:ncol(marker_cosg$names),':',
           unlist(apply(marker_cosg$names,2,function(x){
             paste(head(x),collapse=',')
           })),'\n'))

cg = c(                 'PTPRC',
                        'CD19', 'CD79A', 'MS4A1' ,  # B cell
                        'EPCAM' , 'KRT19','KRT7','KRT18','KRT8','KRT20', # epi
                        'DCN', 'LUM',  'GSN' , ##  fibo
                        'CD68', 'CD163', 'CD14', # Monocyte
                        'CSF3R', 'CXCR2', 'G0S2',#Neutrophil
                        'KLRB1','NCR1', # NK
                        'CD3D', 'CD3E', 'CD4','CD8A', #T
                        'MKI67'
)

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
pdf('20250617_plot/celltype_main_dot-Plot.pdf',width = 4.6,height = 5.6)
print(p1)
dev.off()

pdf('20250617_plot/celltype_main_Dim-Plot.pdf',width =5 ,height = 4.2)
 print(p_umap)
dev.off()

saveRDS(sce.all.int , file = "sce.all.int.rds")

options(stringsAsFactors = F)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/libraries.R"))
dir.create(file.path(Sys.getenv("CIITA_MODULE"), ""), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), ""))

# Recluster and annotate the T-cell subset.
sce.all.int_R1 = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sce.all.int.rds"))

dir.create("sub_sce")
setwd("sub_sce/")

sub.sce = sce.all.int_R1[,sce.all.int_R1$cell_type_main %in% c("T_cells" )];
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

cg =  rev(c(
  'Il17a',
  'Il7r',
  'Tcf7',
  'Eomes',#CD8 Activating
  'Cxcr3',
  'Cxcr6', # γδ（delta）
  'Foxp3','Ctla4',
  'Havcr2','Pdcdl',
  'lfng','Prfl',
  'Gzmk',
  'Mki67',
  'Trdv4',
  'CD62L','CD127' ,
  'Ncrl', #NK
  'Cd4','Cd8a',
  'Ptprc', 'Cd3d', 'Cd3e'  ))

cg
p1 <- DotPlot(sce.all.int, features = str_to_title(unique( cg)),
              assay='RNA' ,group.by = "RNA_snn_res.0.8")  + coord_flip() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p1)
DimPlot(sce.all.int, reduction = "umap"
        ,group.by = "RNA_snn_res.0.8" ,raster = F,
        label = T,repel = T)

if(T){

  celltype=data.frame(ClusterID=0:10 ,
                      celltype=0:10)
  celltype[celltype$ClusterID %in% c( 5),2]='Th'
  celltype[celltype$ClusterID %in% c( 4),2]='Treg'
  celltype[celltype$ClusterID %in% c( 9),2]='CD4T.Mki67' #Proliferating
  celltype[celltype$ClusterID %in% c( 6),2]='DP_T'
  celltype[celltype$ClusterID %in% c( 8),2]='NK'
  celltype[celltype$ClusterID %in% c( 7 ),2]='CD8T.Krt20'
  celltype[celltype$ClusterID %in% c( 10 ),2]='CD8T.Cd14'
  celltype[celltype$ClusterID %in% c( 1 ),2]='Teff.Cd69'
  celltype[celltype$ClusterID %in% c( 2 ),2]='CD8T.Mki67'
  celltype[celltype$ClusterID %in% c( 0,3 ),2]='Tex.Pdcd1'

  celltype$cell_type_fine = make.unique(celltype$celltype)

  head(celltype)
  celltype
  table(celltype$celltype)
  sce.all.int@meta.data$celltype = NULL
  meta.data = sce.all.int@meta.data
  sc.celltype = celltype[match(meta.data$RNA_snn_res.0.8,celltype$ClusterID),]

  meta.data = cbind(meta.data[,1:17],sc.celltype)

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
saveRDS(sce.all.int,"T_celltype.sce.all.int.RDS")

# Explore trajectories in the selected T-cell populations.
library(Seurat)
library(monocle)
library(dplyr)
seu.obj = sce.all.int
DimPlot(seu.obj,label = T)
table(Idents(seu.obj))

cell.sort = c("Teff.Cd69","CD8T.Mki67")
scRNA = subset(seu.obj,idents =  cell.sort)
table(scRNA$celltype)

ct <- scRNA@assays$RNA@counts

gene_ann <- data.frame(
  gene_short_name = row.names(ct),
  row.names = row.names(ct)
)

pd <- new("AnnotatedDataFrame",
          data=scRNA@meta.data)
fd <- new("AnnotatedDataFrame",
          data=gene_ann)

sc_cds <- newCellDataSet(
  ct,
  phenoData = pd,
  featureData =fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit=1)
sc_cds

sc_cds <- estimateSizeFactors(sc_cds)
sc_cds <- estimateDispersions(sc_cds)

fdif = paste0(paste(cell.sort, collapse = "_"),".diff_test_res.Rdata")
if(!file.exists(fdif)){
  diff_test_res <- differentialGeneTest(sc_cds,
                                        fullModelFormulaStr = " ~ celltype + Group",
                                        reducedModelFormulaStr = " ~ Group",
                                        cores = 4)
  save(diff_test_res,file = fdif)
}

load(fdif)
ordering_genes <- row.names (subset(diff_test_res, qval < 0.01))
head(ordering_genes)

sc_cds <- setOrderingFilter(sc_cds, ordering_genes)
plot_ordering_genes(sc_cds)

sc_cds <- reduceDimension(sc_cds,residualModelFormulaStr = "~Group")
sc_cds <- orderCells(sc_cds)

sc_cds <- orderCells(sc_cds, root_state = 2)

plot_cell_trajectory(sc_cds, color_by = "Pseudotime")

library(ggsci)
p1 = plot_cell_trajectory(sc_cds)+ scale_color_nejm()
p2 = plot_cell_trajectory(sc_cds, color_by = 'Pseudotime')
p3 = plot_cell_trajectory(sc_cds, color_by = 'celltype')  + scale_color_npg()

p4 = plot_cell_trajectory(sc_cds, color_by = 'Group')

library(patchwork)
final_plot <- (p2 + p1) / (p3 + p4)
pdf(paste0(paste(cell.sort, collapse = "_"),".Pseudotime.pdf"),width = 7.8 ,height = 6.6)
final_plot
dev.off()

gene_to_cluster = diff_test_res %>% arrange(qval) %>% head(72) %>% pull(gene_short_name);head(gene_to_cluster)
Pheatmap = plot_pseudotime_heatmap(sc_cds[gene_to_cluster,],
                        num_clusters = nlevels(Idents(scRNA)),
                        show_rownames = TRUE,
                        cores = 8,return_heatmap = TRUE,
                        hmcols = colorRampPalette(c("navy", "white", "firebrick3"))(100))

pdf(paste0(paste(cell.sort, collapse = "_"),".plot_pseudotime_heatmap.pdf"),width = 4.3 ,height = 6.2)
print(Pheatmap)
dev.off()

gs = head(gene_to_cluster)
plot_cell_trajectory(sc_cds,markers=gs,
                     use_color_gradient=T)

plot_genes_jitter(sc_cds[gs,],
                  grouping = "celltype",
                  color_by = "celltype",
                  nrow= 3,
                  ncol = NULL )
