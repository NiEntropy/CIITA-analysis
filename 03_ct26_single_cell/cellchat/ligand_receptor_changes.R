# Inspect differential ligand-receptor interactions in the merged networks.
library(CellChat)
library(ggplot2)
library(patchwork)
cellchat <- readRDS("all_networks/merged_cellchat.rds")
data.dir <- "all_networks/merged_analysis/"
dir.create(file.path(data.dir, "epi_ligand_receptor"), recursive = TRUE, showWarnings = FALSE)

c("MHC-I" , "CD137", "MHC-II","ICAM", "VCAM",'CD80','CD86')

# 5 "CCL","CXCL"

levels(cellchat@meta[["celltype"]])

sources.use = 22
id = levels(cellchat@meta[["celltype"]])[sources.use];id
targets.use = c(1:25)

pathways.show = c("LCK")
p = netVisual_bubble(cellchat, sources.use = sources.use, targets.use = targets.use,
                     signaling = pathways.show, color.text =  c("#00BFC4","#F8766D"),
                     comparison = c(1, 2), angle.x = 45)

gg1 <- netVisual_bubble(cellchat, sources.use = sources.use, targets.use =targets.use,  color.text =  c("#00BFC4","#F8766D"),
                        comparison = c(1, 2), max.dataset = 2, signaling = pathways.show,
                        title.name = paste0(paste(pathways.show, collapse = "_"),": Increased signaling in Ciita-OE"), angle.x = 45, remove.isolate = T)

gg2 <- netVisual_bubble(cellchat, sources.use = sources.use, targets.use =targets.use, color.text =  c("#00BFC4","#F8766D"),
                        comparison = c(1, 2), max.dataset = 1, signaling = pathways.show,
                        title.name = paste0(paste(pathways.show, collapse = "_"),": Decreased signaling in Ciita-OE"), angle.x = 45, remove.isolate = T)

p / (gg1 + gg2)

pdf(file = paste0(data.dir,"/epi_ligand_receptor/",paste(pathways.show, collapse = "_"),"_",id,"_sources.epi_ligand_receptor_changes.pdf"),width = 12 ,height = 10)
print(p / (gg1 + gg2))
dev.off()

pdf(file = paste0(data.dir,"/epi_ligand_receptor/",paste(pathways.show, collapse = "_"),"_",id,"_sources.epi_ligand_receptor_changes_type2.pdf"),width = 6 ,height = 5)
print(gg1)
dev.off()

pdf(file = paste0(data.dir,"/epi_ligand_receptor/",paste(pathways.show, collapse = "_"),"_",id,"_sources.epi_ligand_receptor_changes_type2.pdf"),width =9,height = 5)
print(gg1)
dev.off()
