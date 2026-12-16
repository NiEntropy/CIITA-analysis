# Score tumor epithelial cells and compare the two CT26 groups.

archived_symbols <- list(
  MHC_I = c(    "TAP1" , "TAP2" , "PSMB8", "PSMB9"  ),
  MHC_II = c(    "HLA-DPA1" ,"HLA-DRA" , "CD74"  ),
  Antigen_Processing = c(    "CALR" , "CANX",  "PDIA3" ,"ERAP2", "HSPA5"  ),
  Chemotaxis = c(    "CXCL9" , "CXCL11" ,"CCL5"  ),
  Inflammation = c(    "STAT1" ,"IRF1" , "IFI16", "ISG15" ,"GBP1"  ,"JAK1"  ))

# Load the merged object and select epithelial cells.
sce.all = readRDS(file.path(Sys.getenv("CIITA_MODULE"), "rename.sce.all.int.rds"))

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(stringi)

Idents(sce.all) <- "celltype"
tumor_epi <- subset(sce.all, idents = "Epi")

print("Number of epithelial cells")
print(ncol(tumor_epi))

print("Epithelial cell counts by group")
print(table(tumor_epi$Group))

mouse_symbols <- list(
  MHC_I = c("Tap1", "Tap2", "Psmb8", "Psmb9"),

  MHC_II = c("H2-Aa", "H2-Ab1",  "Cd74"),  # "H2-Ea", "H2-Eb1",

  Antigen_Processing = c("Calr", "Canx", "Pdia3", "Erap1", "Hspa5"),

  Chemotaxis = c("Cxcl9", "Cxcl11", "Ccl5"),

  Inflammation = c("Stat1", "Irf1", "Ifi204", "Isg15", "Gbp1", "Gbp2", "Jak1")
)

mouse_symbols <- lapply(mouse_symbols, function(x) intersect(x, rownames(tumor_epi)))

archived_symbols <- lapply(archived_symbols, function(x) intersect(x, rownames(tumor_epi)))

# The source contains two dictionaries. Never switch between them implicitly.
symbol_set <- Sys.getenv("CIITA_CT26_SYMBOLS", "archived")
modules <- switch(symbol_set, archived = archived_symbols, mouse = mouse_symbols,
                  stop("CIITA_CT26_SYMBOLS must be archived or mouse."))
if (any(lengths(modules) == 0L)) {
  stop("Empty CT26 modules. Check assay symbols and the module notes in docs/inputs.md.")
}
message("CT26 dictionary in use: ", symbol_set)
tumor_epi <- AddModuleScore(
  object = tumor_epi,
  features = modules,
  ctrl = 100,
  name = "TSES_Module",
  assay = "RNA"
)

module_names <- names(modules)
for(i in 1:length(module_names)){
  colnames(tumor_epi@meta.data)[which(colnames(tumor_epi@meta.data) == paste0("TSES_Module", i))] <- module_names[i]
}

tumor_epi@meta.data$TSES_Score <- rowMeans(scale(tumor_epi@meta.data[, module_names]), na.rm = TRUE)

cell_meta <- tumor_epi@meta.data

colnames(cell_meta) <- stri_replace_all_fixed(colnames(cell_meta), " ", "_")

cell_meta$Group <- factor(cell_meta$Group, levels = c("NC", "OE"))

p_tses <- ggplot(cell_meta, aes(x = Group, y = TSES_Score, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.7, color = "black") +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.8) +
  stat_compare_means(method = "wilcox.test",
                     comparisons = list(c("NC", "OE")),
                     label = "p.signif") +
  theme_minimal() +
  scale_fill_manual(values = c("NC" = "#4A7BB0", "OE" = "#E15759")) +
  labs(title = "Cell-level TSES Score: NC vs OE",
       x = "Experimental Group",
       y = "TSES Score (Z-score Mean)") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    legend.position = "none"
  )

print(p_tses)

ggsave("TSES_score_NC_vs_OE.pdf", plot = p_tses,  width = 2.5, height = 3)
