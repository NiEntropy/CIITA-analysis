# Summarize epithelial cell counts by CIITA status and patient.

patient_tses <- readRDS("patient_tses.rds")
cell_meta <- readRDS("seurat_obj_with_CIITA_TSES.rds")@meta.data
cellmeta_19 <- cell_meta[cell_meta$Patient %in% patient_tses$Patient, , drop = FALSE]
print(table(cellmeta_19$CIITA_Status))
print(table(cellmeta_19$Patient))
print(length(cellmeta_19$Patient))
