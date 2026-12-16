# Compare CellChat database subsets and inspect group-specific networks.

dir.create("database_subsets", showWarnings = FALSE)
setwd("database_subsets")

# Secreted Signaling

# “Secreted Signaling”, “ECM-Receptor”, “Cell-Cell Contact” and “Non-protein Signaling”

library(CellChat)
library(ggplot2)
library(Seurat)
library(ggalluvial)
library(NMF)
library(presto)

sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))

Idents(sce.all) =  sce.all$celltype

DB_id = "Cell-Cell Contact"

all = unique(sce.all$Group)
for( id_sample in all) {

table(sce.all$Group)

sub.sce = sce.all[,sce.all$Group == id_sample ]
table(Idents(sub.sce))

ptm = Sys.time()
cellchat <- createCellChat(sub.sce,
                           group.by = "ident",
                           assay = "RNA")

showDatabaseCategory(CellChatDB.mouse)
# “Secreted Signaling”, “ECM-Receptor”, “Cell-Cell Contact” and “Non-protein Signaling”
cellchat@DB <- subsetDB(CellChatDB.mouse,
                        search = DB_id )

# Restrict expression to signaling genes in the selected database.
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

}

library(CellChat)
library(Seurat)
library(future)

# Limit parallelism for the per-group models.
workers <- as.integer(Sys.getenv("CIITA_WORKERS", "1"))

future::plan("multisession", workers = workers)
options(future.globals.maxSize = 100 * 1024^3)

CellChatDB <- CellChatDB.mouse

# Secreted Signaling、ECM-Receptor、Cell-Cell Contact
CellChatDB.use <- subsetDB(CellChatDB)

print(table(CellChatDB.use$interaction$annotation))

sample_ids <- unique(sce.all$Group)

# Fit the second network specification by group.

for (id_sample in sample_ids) {

  message("====================================")
  message("Running CellChat for sample: ", id_sample)
  message("====================================")

  ptm <- Sys.time()

  sub.sce <- sce.all[, sce.all$Group == id_sample]

  print(table(Idents(sub.sce)))

  cell_count <- table(Idents(sub.sce))
  keep_celltypes <- names(cell_count[cell_count >= 10])
  sub.sce <- subset(sub.sce, idents = keep_celltypes)

  message("After filtering low-cell-number groups:")
  print(table(Idents(sub.sce)))

  set.seed(123)
  cells.use <- unlist(lapply(levels(Idents(sub.sce)), function(ct) {
    cells.ct <- WhichCells(sub.sce, idents = ct)
    if (length(cells.ct) > 1000) {
      sample(cells.ct, 1000)
    } else {
      cells.ct
    }
  }))

  sub.sce <- subset(sub.sce, cells = cells.use)

  message("After downsampling:")
  print(table(Idents(sub.sce)))

  cellchat <- createCellChat(
    object = sub.sce,
    group.by = "ident",
    assay = "RNA"
  )

  cellchat@DB <- CellChatDB.use

  cellchat <- subsetData(cellchat)
  print(dim(cellchat@data.signaling))

  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- computeCommunProb(
    cellchat,
    type = "triMean"
  )

  cellchat <- filterCommunication(
    cellchat,
    min.cells = 10
  )

  # pathway level
  cellchat <- computeCommunProbPathway(cellchat)

  cellchat <- aggregateNet(cellchat)

  print(cellchat@netP$pathways)

  saveRDS(
    cellchat,
    file = paste0(id_sample, "_exclude_NonProtein_fast_cellchat.rds")
  )

  execution.time <- Sys.time() - ptm
  message("Finished sample: ", id_sample)
  print(execution.time)

  rm(sub.sce, cellchat)
  gc()
}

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

setwd(file.path(Sys.getenv("CIITA_MODULE"), "database_subsets/"))
ptm = Sys.time()
library(CellChat)
library(patchwork)

data.dir <- './merged_analysis'
dir.create(data.dir, recursive = TRUE, showWarnings = FALSE)

# NC is the reference group and OE is the overexpression group.

# Reload group networks for comparison.
  cellchat.NL <- readRDS("NC_res_cellchat.rds")
cellchat.NL2 = netAnalysis_computeCentrality(cellchat.NL, slot.name = "netP")

cellchat.LS <- readRDS("OE_res_cellchat.rds")
cellchat.LS2 = netAnalysis_computeCentrality(cellchat.LS, slot.name = "netP")

object.list <- list(NC = cellchat.NL2, OE = cellchat.LS2)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))

ptm = Sys.time()
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2),
                           measure ="count",
                           color.use   = c("#0B63E6","#E60B8E") )
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2),
                           measure = "weight",
                           color.use   = c("#0B63E6","#E60B8E"))
print(gg1 + gg2)

pdf(file = paste0(data.dir,"/NC_OE_interaction_frequency.pdf"),width = 4 ,height = 5)
print(gg1 + gg2)
dev.off()

par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")

gg1 <- netVisual_heatmap(cellchat,color.heatmap=c("#2166ac", "#b2182b"))

gg2 <- netVisual_heatmap(cellchat,color.heatmap=c("#2166ac", "#b2182b"),
                         measure = "weight")

print(gg1 + gg2)

pdf(file = paste0(data.dir,"/NC_OE_interaction_counts_heatmap.pdf"),width = 10 ,height = 5)
print(gg1 + gg2)
dev.off()

num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}

patchwork::wrap_plots(plots = gg)

idents.use = "Th"
signaling.exclude =c("COLLAGEN","APP","FN1","THBS","SPP1","CCL")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = idents.use ,
                                            signaling.exclude = signaling.exclude,
                                            color.use = c("grey10",  "#00BFC4","#F8766D"),
                                            font.size = 15,
                                            font.size.title = 20,
                                            dot.size = 5,
                                            label.size = 5
                                            );gg2

pdf(file = paste0(data.dir,"/population_signaling/",idents.use,"Cell-Cell Contact_signaling_changes.pdf"),width = 7.4 ,height =4.7)
print(gg2)
dev.off()
pdf(file = paste0(data.dir,"/population_signaling/",idents.use,"Cell-Cell Contact_signaling_changes.pdf"),width = 6.8 ,height =4.7)
print(gg2)
dev.off()

p = patchwork::wrap_plots(plots = list(gg1,gg2))

cell_idents  = unique(cellchat.LS@idents)

dir.create(paste0(data.dir,"/population_signaling"))

for (i in cell_idents ) {

  p <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = i)

  pdf(file = paste0(data.dir,"/population_signaling/",i,"Cell-Cell Contact_signaling_changes.pdf"),width = 12 ,height = 8)
  print(p)
  dev.off()

}

levels(cellchat.LS@idents)[11]

c("MHC-I" , "CD137", "MHC-II" )
pathways.show = c( "CCL")
p = netVisual_bubble(cellchat, sources.use = 2, targets.use = c(1:25),
                  signaling = pathways.show, color.text =  c("#00BFC4","#F8766D"),
                 comparison = c(1, 2), angle.x = 45)

gg1 <- netVisual_bubble(cellchat, sources.use = 8, targets.use = c(1:25),  color.text =  c("#00BFC4","#F8766D"),
                        comparison = c(1, 2), max.dataset = 2, signaling = pathways.show,
                        title.name = paste0(paste(pathways.show, collapse = "_"),": Increased signaling in Ciita-OE"), angle.x = 45, remove.isolate = T)

gg2 <- netVisual_bubble(cellchat, sources.use = 8, targets.use =c(1:25), color.text =  c("#00BFC4","#F8766D"),
                        comparison = c(1, 2), max.dataset = 1, signaling = pathways.show,
                        title.name = paste0(paste(pathways.show, collapse = "_"),": Decreased signaling in Ciita-OE"), angle.x = 45, remove.isolate = T)

p / (gg1 + gg2)

pdf(file = paste0(data.dir,"/epi_ligand_receptor/",paste(pathways.show, collapse = "_"),"_sources.epi_ligand_receptor_changes.pdf"),width = 12 ,height = 10)
print(p / (gg1 + gg2))
dev.off()

pdf(file = paste0(data.dir,"/epi_ligand_receptor/",paste(pathways.show, collapse = "_"),"_sources.epi_ligand_receptor_changes.pdf"),width = 4 ,height = 3.5)
print(gg1)
dev.off()

pathways.show = c("CD80","CD86")
sources.use = 11
c(2:5,7,20:22)
for (i in c(2:5,7,20:22)) {
targets.use = i
id = levels(cellchat.LS@idents)[targets.use] ;id

gg1 <- netVisual_bubble(cellchat, sources.use = c(1:25), targets.use = targets.use,  color.text =  c("#00BFC4","#F8766D"),
                        comparison = c(1, 2), max.dataset = 2, signaling = pathways.show,
                        title.name = paste0(paste(pathways.show, collapse = "_"),": Increased signaling in Ciita-OE"),
                        angle.x = 45, remove.isolate = T,
                        font.size = 12,
                        font.size.title = 10);gg1

pdf(file = paste0(data.dir,"/epi_ligand_receptor/",paste(pathways.show, collapse = "_"),id ,"_receptor._ligand_receptor_changes.pdf"),width = 7 ,height = 3.5)
print(gg1)
dev.off()
}

pathways =intersect(object.list[["NC"]]@netP[["pathways"]],object.list[["OE"]]@netP[["pathways"]])

weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets

pdf(file = paste0(data.dir,"/",pathways.show,"circle_communication_comparison.pdf"),width = 10 ,height = 5.8)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]],
                      signaling = pathways.show, layout = "circle",
                      edge.weight.max = weight.max[1], edge.width.max = 10,
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}

dev.off()

# heatmap
pathways = cellchat@netP[["OE"]][["pathways"]] ;pathways

pathways = c("MHC-I" , "MHC-II", "CD86","CD80", "PD-L1","WNT")

pathways = c('ICOS','IFN-II','UNC5','EPHA','SIRP','ADGRE','CD80','CD86')
pathways = c("MHC-I", "MHC-II" ,"CD137","ICOS","ICAM","VCAM","CCL","CXCL","IL6","TNF","FASLG" ,"TRAIL","PD-L1")

for(pathways.show in pathways[5:8] ) {
  pdf(file = paste0(data.dir,"/",pathways.show,"communication_comparisonheatmap.pdf"),width = 10 ,height = 5.8)

  par(mfrow = c(1,2), xpd=TRUE)
  ht <- list()
  for (i in 1:length(object.list)) {
    ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",
                                 measure = "count",
                                 title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
  }
  ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
  dev.off()

}

pathways.show = c("MHC-I", "MHC-II" ,"CD137","ICOS","ICAM","VCAM","CCL","CXCL","IL6","TNF","FASLG" ,"TRAIL","PD-L1","THY1")[4]

gg1 <- netVisual_heatmap(cellchat,color.heatmap=c("#2166ac", "#b2182b"),signaling = pathways.show,
                         measure = "count")

gg2 <- netVisual_heatmap(cellchat,color.heatmap=c("#2166ac", "#b2182b"),signaling = pathways.show,
                         measure = "weight")
print(gg1 + gg2)

pathways.show <- n_pathways.show[1]
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}

ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

pathways.show = c("CD86")
levels(cellchat@meta$datasets)
gg1 <- plotGeneExpression(cellchat, signaling = pathways.show, split.by = "datasets", color.use = c("#00BFC4","#F8766D"),
                   colors.ggplot = T, type = "violin");gg1

pdf(file = paste0(data.dir,"/",pathways.show,"plotGeneExpression.pdf"),width = 10 ,height = 3)
print(gg1)
dev.off()

for(pathways.show in pathways) {

  gg1 <- plotGeneExpression(cellchat, signaling = pathways.show, split.by = "datasets", color.use = c("#00BFC4","#F8766D"),
                     colors.ggplot = T, type = "violin",)

  pdf(file = paste0(data.dir,"/",pathways.show,"plotGeneExpression.pdf"),width = 10 ,height = 5.8)
  print(gg1)
  dev.off()
}

gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight",
               color.use = c("#00BFC4","#F8766D"),
               sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight",
               color.use = c("#00BFC4","#F8766D"),
               sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE)

gg1_c <- rankNet(cellchat, mode = "comparison", measure = "count",
               color.use = c("#00BFC4","#F8766D"),
               sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
gg2_c <- rankNet(cellchat, mode = "comparison", measure = "count",
               color.use = c("#00BFC4","#F8766D"),
               sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE)

gg1 + gg2

pdf(file = paste0(data.dir,"/","C_W_rankNet.pdf"),width = 10 ,height = 10)
print(gg1_c + gg1 )
dev.off()

library(ComplexHeatmap)
i = 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 7, height = 23)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 7, height = 23)

# Compare outgoing and incoming signals across populations.
pdf("outgoing_signaling.pdf",width = 10 ,height = 15)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 7, height = 23, color.heatmap = "GnBu")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 7, height = 23, color.heatmap = "GnBu")
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

pdf("incoming_signaling.pdf",width = 10 ,height = 15)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "all", signaling = pathway.union, title = names(object.list)[i], width = 7, height = 23, color.heatmap = "OrRd")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway.union, title = names(object.list)[i+1], width = 7, height = 23, color.heatmap = "OrRd")
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

pdf("all_signaling.pdf",width = 10 ,height = 15)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()
