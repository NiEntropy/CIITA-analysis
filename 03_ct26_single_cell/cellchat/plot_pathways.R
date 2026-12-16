# Visualize selected pathways from the comparative CellChat session.
library(CellChat)
library(ggplot2)
library(patchwork)
cellchat <- readRDS("all_networks/merged_cellchat.rds")
data.dir <- "all_networks/merged_analysis/"
dir.create(file.path(data.dir, "epi_ligand_receptor"), recursive = TRUE, showWarnings = FALSE)

cellchat.LS2 <- netAnalysis_computeCentrality(readRDS("all_networks/OE_res_cellchat.rds"), slot.name = "netP")
cellchat.NL2 <- netAnalysis_computeCentrality(readRDS("all_networks/NC_res_cellchat.rds"), slot.name = "netP")
object.list <- list(NC = cellchat.NL2, OE = cellchat.LS2)
pathways <- c("VEGF",'CD200','KLK','IL6','ncWNT','WNT')

par(mfrow=c(1,1))
netVisual_aggregate(cellchat.LS2, signaling = pathways[5], layout = "circle")

for( pathways.show  in pathways ) {
pdf(file = paste0(data.dir,"/",pathways.show,"_circle_communication_comparison_OE.pdf"),width = 10 ,height = 5.8)

par(mfrow=c(1,1))
netVisual_aggregate(cellchat.LS2, signaling = pathways.show, layout = "circle")

dev.off()

}

#netVisual_bubble     "cDC1"    "ICOS"

sources = 6 ; cell = levels(cellchat@idents[["NC"]])[sources] ; cell
signaling <- Sys.getenv("CIITA_SIGNALING")
if (!nzchar(signaling)) stop("Set CIITA_SIGNALING to a pathway in the fitted model.")

p =  netVisual_bubble(cellchat.LS2, sources.use = 6, targets.use = c(2:7,20:25),
                      signaling = signaling,
                      title.name = paste0("OE ",cell,"_sources: ",signaling),
                      remove.isolate = FALSE)+  coord_flip();p

pdf(file = paste0(data.dir,cell,"_",signaling,"_ligand_receptor_pairs.pdf"),width = 3.5,height = 4)
print(p)
dev.off()

p =  netVisual_bubble(cellchat, sources.use = 6, targets.use =c(1:25),
                      signaling = signaling,
                      title.name = paste0("OE ",cell,"_sources: ",signaling),
                      remove.isolate = FALSE)+  coord_flip();p

pdf(file = paste0(data.dir,cell,"_",signaling,"_ligand_receptor_pairs.pdf"),width = 3.5,height = 4)
print(p)
dev.off()

pathways.show = "ICOS"

p = netVisual_bubble(cellchat, sources.use = 2, targets.use = c(1:25),
                     signaling = pathways.show, color.text =  c("#00BFC4","#F8766D"),
                     comparison = c(1, 2), angle.x = 45)  +  coord_flip();p

p = netVisual_bubble(cellchat, sources.use = c(1:25), targets.use = 2 ,
                     signaling = pathways.show, color.text =  c("#00BFC4","#F8766D"),
                     comparison = c(1, 2), angle.x = 45)  +  coord_flip();p

#sources.use : CD4Mik67,DP T, CD14CD8   C(2,3,7) "CD86","ICOS"

if( F) {
signaling = "CD86"
sources = 3 ; cell = levels(cellchat@idents[["NC"]])[sources] ; cell

p1 = netVisual_chord_gene(cellchat.LS2, sources.use = 3, targets.use = c(1:25),#c(2:7,20:25),
                        title.name = paste0("OE ",cell,"_sources: ",signaling),
                     signaling = signaling,  legend.pos.x = 15);p1
p2 = netVisual_chord_gene(cellchat.NL2, sources.use = 3, targets.use =  c(1:25),
                          title.name = paste0("NC ",cell,"_sources: ",signaling),
                              signaling = signaling,  legend.pos.x = 15);p2
p = patchwork::wrap_plots(p1, p2);p

pdf(file = paste0(data.dir,"chord_",cell,"_",signaling,"_ligand_receptor_pairs.pdf"),width = 7)
print(p)
dev.off()
}

mat <- cellchat.NL2@net$weight
groupSize = 25 # levels(cellchat@idents[["NC"]])
par(mfrow = c(3,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

sources = 8 ; cell = levels(cellchat@idents[["NC"]])[sources] ; cell

pathways.show = "MHC-II"

levels(cellchat.LS2@idents)[sources]
netVisual_aggregate(cellchat.LS2,
                    sources.use = sources,
                    signaling = pathways.show, layout = "circle")

pdf(file = paste0(data.dir,cell,"_",pathways.show,"_circle_communication_comparison.pdf"),width = 10 ,height = 5.8)
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle",
                      sources.use = sources,
                      edge.weight.max = weight.max[1], edge.width.max = 10,
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}

dev.off()
