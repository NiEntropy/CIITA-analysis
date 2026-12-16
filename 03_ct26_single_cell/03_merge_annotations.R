# Merge T-cell and myeloid annotations into the full CT26 object.

options(stringsAsFactors = F)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/libraries.R"))
dir.create(file.path(Sys.getenv("CIITA_MODULE"), ""), recursive = TRUE, showWarnings = FALSE)
setwd(file.path(Sys.getenv("CIITA_MODULE"), ""))

# Load the parent object and both annotated subsets.
sce.all.int_R1 = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sce.all.int.rds"))

Tcell_sce = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sub_sce/T_celltype.sce.all.int.RDS"))

Mono_sce = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "sub_Monocyte/Monocyte_celltype.sce.all.int.RDS"))

meta.data  = sce.all.int_R1@meta.data

T_Mono_meta.data = rbind(Tcell_sce@meta.data[,c("celltype" ,"cell_type_fine")],Mono_sce@meta.data[,c("celltype" ,"cell_type_fine")])

meta.data$celltype <- as.character(meta.data$celltype)
T_Mono_meta.data$celltype <- as.character(T_Mono_meta.data$celltype)
meta.data[rownames(T_Mono_meta.data),c("celltype" )] = T_Mono_meta.data[,c("celltype")]

meta.data$cell_type_fine = as.character(meta.data$cell_type_fine)
T_Mono_meta.data$cell_type_fine = as.character(T_Mono_meta.data$cell_type_fine)
meta.data[rownames(T_Mono_meta.data),c("cell_type_fine")] = T_Mono_meta.data[,c("cell_type_fine")]

sce.all.int_R1@meta.data = meta.data
sce.all.int = sce.all.int_R1
sce.all.int$cell_type_fine = factor(sce.all.int$cell_type_fine,levels = sort(unique(sce.all.int@meta.data$cell_type_fine)))
sce.all.int$celltype = factor(sce.all.int$celltype,levels = sort(unique(sce.all.int@meta.data$celltype)))

# Save the merged cell labels for downstream comparisons.
saveRDS(sce.all.int, file = 'rename.sce.all.int.rds')

sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))

levels = c('Epi' , 'Fibro' ,'Neutrophil','NK',"B_cells",
           "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
           "cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" )

sce.all$celltype = factor(sce.all$celltype,levels = levels )

Idents(sce.all) =  sce.all$celltype

sp='mouse'

sce.all.int = sce.all
dir.create('celltype')
setwd('celltype')
sel.clust = "celltype"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident)
source(file.path(Sys.getenv("CIITA_REPO"), "03_ct26_single_cell/helpers/check_markers.R"))
setwd('../')
