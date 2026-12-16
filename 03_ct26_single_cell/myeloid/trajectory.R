# Explore myeloid trajectories in the annotated subset with Monocle.

library(Seurat)
sce.all.int <- readRDS("sub_Monocyte/Monocyte_celltype.sce.all.int.RDS")

library(Seurat)
library(monocle)
library(dplyr)
seu.obj = sce.all.int
DimPlot(seu.obj,label = T)
table(Idents(seu.obj))

# Select the populations used in this trajectory analysis.
cell.sort =  c('pDC_CD8T', 'Hypoxic TAMs')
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

# Keep differential tests for the selected pair together.
fdif = paste0(paste(cell.sort, collapse = "_"),".diff_test_res.Rdata")
if(!file.exists(fdif)){
  diff_test_res <- differentialGeneTest(sc_cds,
                                        fullModelFormulaStr = " ~ celltype + Group",
                                        reducedModelFormulaStr = " ~ Group",
                                        cores = 12)
  save(diff_test_res,sc_cds,file = fdif)
}

load(fdif)
ordering_genes <- row.names (subset(diff_test_res, qval < 0.01))
head(ordering_genes)

sc_cds <- setOrderingFilter(sc_cds, ordering_genes)
plot_ordering_genes(sc_cds)

sc_cds <- reduceDimension(sc_cds,residualModelFormulaStr = "~Group")
sc_cds <- orderCells(sc_cds)

library(ggsci)
p1 = plot_cell_trajectory(sc_cds) + scale_color_npg()
p2 = plot_cell_trajectory(sc_cds, color_by = 'Pseudotime')
p3 = plot_cell_trajectory(sc_cds, color_by = 'celltype')  + scale_color_npg()
p4 = plot_cell_trajectory(sc_cds, color_by = 'Group')
final_plot <- (p2 + p1) / (p3 + p4);final_plot

if(F){
  sc_cds <- orderCells(sc_cds, root_state = 4)

  p2 = plot_cell_trajectory(sc_cds, color_by = "Pseudotime")
  final_plot <- (p2 + p1) / (p3 + p4);final_plot
}
library(ggsci)
library(patchwork)

pdf(paste0(paste(cell.sort, collapse = "_"),".Pseudotime.pdf"),width = 7.8 ,height = 6.6)
final_plot
dev.off()

library(ggplot2)
library(ggsci)

df = data.frame(table(sc_cds@phenoData@data$Group,sc_cds@phenoData@data$State))

colnames(df) = c("Group",'cell_State','CellNumber')

colors <- pal_npg("nrc")(length(levels(sc_cds@phenoData@data[["State"]])))

plot_sample<-ggplot(df,aes(x=Group,weight=CellNumber,fill=cell_State))+
  geom_bar(position="fill")+
  scale_fill_manual(values=colors) +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "transparent",colour = NA),
        axis.line.x = element_line(colour = "black") ,
        axis.line.y = element_line(colour = "black") ,
        plot.title = element_text(lineheight=.8, face="bold", hjust=0.5, size =16)
  )+labs(y="Percentage")+RotatedAxis() ;plot_sample

pdf(paste0(paste(cell.sort, collapse = "_"),".Percentage_cellstate.pdf"),width = 2.6,height = 3.6)
plot_sample
dev.off()

gene_to_cluster = diff_test_res %>% arrange(qval) %>% head(72) %>% pull(gene_short_name);head(gene_to_cluster)
Pheatmap = plot_pseudotime_heatmap(sc_cds[gene_to_cluster,],
                                   num_clusters = nlevels(Idents(scRNA)),
                                   show_rownames = TRUE,
                                   cores = 12,return_heatmap = TRUE,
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
