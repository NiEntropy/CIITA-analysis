# Infer CellChat networks by group and compare NC with Ciita overexpression.

dir.create("all_networks", showWarnings = FALSE)
setwd("all_networks")
library(openxlsx)

library(CellChat)
library(ggplot2)
library(Seurat)
library(ggalluvial)
library(NMF)
library(presto)

sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))

levels = c('Epi' , 'Fibro' ,'Neutrophil','NK',"B_cells",
           "DP_T" ,"Treg" ,"Th","CD4T.Mki67" , "CD8T.Mki67" , "Teff.Cd69" ,"Tex.Pdcd1" , "CD8T.Cd14","CD8T.Krt20",
           "cDC1" ,"MoDC" ,"migDC","pDC_CD8T","Mono","Macro.Krt20" , "Macro.Krt20_Mki67","Macro_M1.Mki67","Macro_M1" ,"Macro_M2","Hypoxic TAMs" )

sce.all$celltype = factor(sce.all$celltype,levels = levels )

Idents(sce.all) =  sce.all$celltype

# The single-sample diagnostic does not generate the group models.
if (identical(Sys.getenv("CIITA_SINGLE_SAMPLE"), "1")) {
  table(sce.all$orig.ident)
  id_sample = "nc-1"
  sub.sce = sce.all[,sce.all$orig.ident == id_sample ]

  ptm = Sys.time()
  cellchat <- createCellChat(sub.sce,
                             group.by = "ident",
                             assay = "RNA")

  showDatabaseCategory(CellChatDB.mouse)
  cellchat@DB <- subsetDB(CellChatDB.mouse,
                          search =  c("Cell-Cell Contact"))

  # Prepare signaling genes and infer the network within each group.
  cellchat <- subsetData(cellchat)
  dim(cellchat@data.signaling)

  future::plan("multisession", workers = as.integer(Sys.getenv("CIITA_WORKERS", "1")))
  options(future.globals.maxSize = 100 * 1024^3)  # 100 GiB

  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- smoothData(cellchat, adj = PPI.mouse)

  cellchat <- computeCommunProb(cellchat)
  #pathway level
  cellchat <- computeCommunProbPathway(cellchat)
  # network
  cellchat <- aggregateNet(cellchat)

  cellchat@netP$pathways

  saveRDS(cellchat,file = paste0(id_sample,"_res_cellchat.rds"))

  n_pathways.show <- c("MHC-I", "MHC-II")

  for( pathways.show in n_pathways.show ) {
  #hierarchy plot

  groupSize <- as.numeric(table(cellchat@idents))
  vertex.receiver = seq(1,nlevels(sub.sce)/2);vertex.receiver

  p1 = netVisual_aggregate(cellchat, signaling = pathways.show, layout = "hierarchy", vertex.receiver = vertex.receiver, vertex.weight  = groupSize)  ;p1

  pdf(paste0(id_sample,"_",pathways.show,"_cellchat_hierarchy plot.pdf"),width = 13,height = 8 )
  print(p1)
  dev.off()

  #circle plot

  par(mfrow = c(1,1), xpd=TRUE,mar = c(2, 2, 2, 2))
  p2 = netVisual_aggregate(cellchat, signaling = pathways.show,
                      layout = "circle",
                      vertex.receiver = vertex.receiver,
                      vertex.weight  = groupSize)

  pdf(paste0(id_sample,"_",pathways.show,"_cellchat_circle plot.pdf"),width = 8,height = 8 )
  print(p2)
  dev.off()

  }

  #chord plot

  netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", vertex.receiver = vertex.receiver, vertex.weight  = groupSize)

  # heatmap

  netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")

  netAnalysis_contribution(cellchat, signaling = pathways.show)

  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
  netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 12, height = 5, font.size = 10)

  netVisual_bubble(cellchat, sources.use = 1,
                   targets.use = 1:nlevels(cellchat@idents),
                   remove.isolate = FALSE)

  netVisual_bubble(cellchat, sources.use = 1:nlevels(cellchat@idents),
                   targets.use = 1:nlevels(cellchat@idents),
                   remove.isolate = FALSE)

}
for (model in c("NC_res_cellchat.rds", "OE_res_cellchat.rds")) {
  if (!file.exists(model)) {
    stop("Supply the matched NC and OE models in all_networks. See docs/inputs.md.")
  }
}

ptm = Sys.time()
library(CellChat)
library(patchwork)
setwd( file.path(Sys.getenv("CIITA_MODULE"), "all_networks/"))

data.dir <- './merged_analysis'
dir.create(data.dir, recursive = TRUE, showWarnings = FALSE)

# NC is the reference group and OE is the overexpression group.

# Merge the NC and OE models for the comparative plots.
cellchat.NL <- readRDS("NC_res_cellchat.rds")
cellchat.NL2 = netAnalysis_computeCentrality(cellchat.NL, slot.name = "netP")

cellchat.LS <- readRDS("OE_res_cellchat.rds")
cellchat.LS2 = netAnalysis_computeCentrality(cellchat.LS, slot.name = "netP")

object.list <- list(NC = cellchat.NL2,OE = cellchat.LS2)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
saveRDS(cellchat, "merged_cellchat.rds")
execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))

ptm = Sys.time()
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2),
                           measure ="count",
                           color.use   = c("#0B63E6","#E60B8E") )
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2),
                           measure = "weight",
                           color.use   = c("#0B63E6","#E60B8E"))

pdf(file = paste0(data.dir,"/NC2_OE2_interaction_count_and_strength.pdf"),width = 3.7 ,height = 4)
print(gg1 + gg2)
dev.off()

par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")

gg1 <- netVisual_heatmap(cellchat,color.heatmap=c("#2166ac", "#b2182b"))

gg2 <- netVisual_heatmap(cellchat,color.heatmap=c("#2166ac", "#b2182b"),
                         measure = "weight")

pdf(file = paste0(data.dir,"/NC2_OE2_interaction_count_and_strength.pdf"),width = 10 ,height = 5)
print(gg1 + gg2)
dev.off()

num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}

patchwork::wrap_plots(plots = gg)

for (i in 1:length(gg)) {
  gg[[i]] <- gg[[i]] + coord_cartesian(xlim = c(0,80), ylim = c(0,50))
}

# Inspect differential signaling at the population level.
dir.create("./merged_analysis/selected_panels")
pdf(file = paste0(data.dir,"/selected_panels/","changes_in_outgoing_and_incoming_signals.pdf"),width = 8.6 ,height = 4)
print(patchwork::wrap_plots(gg))
dev.off()

gg1 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "NK", signaling.exclude = "MIF")

gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "CD8T.Cd14",
                                            color.use = c("grey10",  "#00BFC4","#F8766D"),
                                            signaling.exclude = c("MIF"))

p = patchwork::wrap_plots(plots = list(gg1,gg2))

cell_idents  = unique(cellchat@meta[["celltype"]])

  for (i in cell_idents ) {

    p <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = i, signaling.exclude = c("MIF"))

    pdf(file = paste0(data.dir,"/",i,"Cell-Cell Contact_signaling_changes.pdf"),width = 6 ,height = 4)
    print(p)
    dev.off()

  }

p <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = i, signaling.exclude = NULL,
                                          color.use = c("grey10",  "#00BFC4","#F8766D"));p

pdf(file = paste0(data.dir,"/",i,"Cell-Cell Contact_signaling_changes.pdf"),width = 6 ,height = 4)
print(p)
dev.off()

cell_id = "CD8T.Cd14"

for (cell_id in cell_idents ) {

p1 = rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = cell_id, targets.use = NULL,
        color.use   = rev(c("#F8766D","#00BFC4")),title = paste0("sources:",cell_id),
        stacked = F, do.stat = TRUE)

p2 = rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = cell_id ,
        color.use   = rev(c("#F8766D","#00BFC4")),title = paste0("targets:",cell_id),
        stacked = F, do.stat = TRUE)

p = patchwork::wrap_plots(plots = list(p1,p2));p

pdf(file = paste0("OE_vs_NC_sources_targets/",cell_id,"OE_vs_NC_sources_targets.pdf"),width = 8 ,height = 8)
print(p)
dev.off()

if(T){
  p1 = rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = cell_id, targets.use = NULL,
               color.use   = rev(c("#F8766D","#00BFC4")),title = paste0("sources:",cell_id),
               stacked = T, do.stat = TRUE)

  p2 = rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = cell_id ,
               color.use   = rev(c("#F8766D","#00BFC4")),title = paste0("targets:",cell_id),
               stacked = T, do.stat = TRUE)

  p = patchwork::wrap_plots(plots = list(p1,p2));p

  pdf(file = paste0("OE_vs_NC_sources_targets/","stacked_",cell_id,"OE_vs_NC_sources_targets.pdf"),width = 8 ,height = 8)
  print(p)
  dev.off()

}

}

plotGeneExpression(cellchat, signaling = "CD45", split.by = "datasets", colors.ggplot = T, type = "violin", color.use = c("#00BFC4","#F8766D"))

#sources.use : CD4Mik67,DP T, CD14CD8   C(2,3,7) "CD86","ICOS"

ptm = Sys.time()
levels(cellchat@idents[["NC"]])
data.dir = "./merged_analysis/selected_panels/"

signaling = "CD86"
sig_s = c("MHC-I","MHC-II")
sources = 8 ; cell = levels(cellchat@idents[["NC"]])[sources] ; cell

if(F){  signaling = "ICOS"
p = plotGeneExpression(cellchat, signaling = signaling, split.by = "datasets", colors.ggplot = T, type = "violin",
                       color.use = c("#00BFC4","#F8766D"))

pdf(file = paste0(data.dir,"_",signaling,"ligand_receptor_expression.pdf"),width = 8,height = 3.3)
print(p)
dev.off()

}
for( signaling in  sig_s )  {

p1 = netVisual_bubble(cellchat,
                 sources.use =cell,
                 targets.use = c(1:25),
                 signaling = signaling,
                 comparison = c(1, 2),
                 title.name = paste0(cell,"_sources: ",signaling),
                 angle.x = 90) +  coord_flip() ;p1

p2 = netVisual_bubble(cellchat,
                      sources.use =c(1:25),
                      targets.use = cell,
                      signaling = signaling,
                      comparison = c(1, 2),
                      thresh = 0.1,
                      title.name = paste0(cell,"_targets: ",signaling),
                      angle.x = 90)+  coord_flip();p2

p = patchwork::wrap_plots(p1, p2);p
pdf(file = paste0(data.dir,cell,"_",signaling,"_ligand_receptor_pairs.pdf"),width = 8,height = 8)
print(p)
dev.off()

}

p = netVisual_bubble(cellchat,
                     sources.use = 8,
                     targets.use = c(6,10:18),
                     comparison = c(1, 2), angle.x = 45);p

pdf(file = paste0(data.dir,"/sources.epi_mye__ligand_receptor_changes.pdf"),width = 7.2 ,height = 5.8)
print(p)
dev.off()

# define a positive dataset, i.e., the dataset with positive fold change against the other dataset
pos.dataset = "OE"
# define a char name used for storing the results of differential expression analysis
features.name = paste0(pos.dataset, ".merged")

# perform differential expression analysis
# The differential expression threshold depends on the CellChat implementation.

cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset, features.name = features.name, only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, group.DE.combined = FALSE)

# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name, variable.all = TRUE)
# extract the ligand-receptor pairs with upregulated ligands in LS
net.up <- subsetCommunication(cellchat, net = net, datasets = "OE",ligand.logFC = 0.05, receptor.logFC = NULL)
# extract the ligand-receptor pairs with upregulated ligands and upregulated receptors in NL, i.e.,downregulated in LS
net.down <- subsetCommunication(cellchat, net = net, datasets = "NC",ligand.logFC = -0.05, receptor.logFC = NULL)
gene.up <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)

library(openxlsx)

# Export ligand-receptor tables for both directions of change.
write.xlsx(net.up,file = "net.up_OE_vs_NC.xlsx")
write.xlsx(net.down,file = "net.down_OE_vs_NC.xlsx")
#net
write.xlsx(net,file = "net_OE_vs_NC.xlsx")

# Chord diagram
par(mfrow = c(1,2), xpd=TRUE)
netVisual_chord_gene(object.list[[2]], signaling = "ApoE",
                     sources.use = 10 , targets.use = c(12),
                     slot.name = 'net', net = net.up, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
netVisual_chord_gene(object.list[[1]],signaling = "ApoE",
                    sources.use =  ,targets.use =  c(2:6) ,
                     slot.name = 'net', net = net.down, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))

pairLR.use.up = net.up[, "interaction_name", drop = F]
gg1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, sources.use = 8, targets.use = c(2:5), comparison = c(1, 2),  angle.x = 90, remove.isolate = T,title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))

pairLR.use.down = net.down[, "interaction_name", drop = F]
gg2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, sources.use = 8, targets.use = c(2:5), comparison = c(1, 2),  angle.x = 90, remove.isolate = T,title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))

gg1 + gg2

pathways =intersect(object.list[["NC"]]@netP[["pathways"]],object.list[["OE"]]@netP[["pathways"]])

weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets

pdf(file = paste0(data.dir,"/",pathways.show,"communication_comparison.pdf"),width = 10 ,height = 5.8)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]],
                      signaling = pathways.show, layout = "circle",
                      edge.weight.max = weight.max[1], edge.width.max = 10,
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}

dev.off()

pathways = c("CD86","ICOS")

pathways.show <- c("CD86")

pdf(file = paste0(data.dir,pathways.show,"_circle_communication_comparison.pdf"),width = 10 ,height = 5.8)

weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}

dev.off()

# heatmap
for(pathways.show in pathways ) {
pdf(file = paste0(data.dir,pathways.show,"_heatmap_communication_comparison.pdf"),width = 10 ,height = 5.8)

par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
dev.off()

}

pathways.show <- n_pathways.show[1]
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}

ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
