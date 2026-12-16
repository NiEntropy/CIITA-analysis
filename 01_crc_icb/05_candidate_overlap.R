# Intersect tumor-cell and TCGA candidate lists and draw the overlap.

library(dplyr)
project_dir <- getwd()
plot_data <- readRDS("ranked_candidates.rds")

intermediate_dir <- file.path(project_dir, "02_data", "02_intermediate")
candidate_result_dir <- file.path(project_dir, "03_results", "04_candidate_genes")
immune_function_dir <- file.path(project_dir, "03_results", "05_immune_function")
dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(candidate_result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(immune_function_dir, recursive = TRUE, showWarnings = FALSE)

# Preserve the curated ranking when supplied. Never substitute the unreviewed table.
ranking <- file.path(Sys.getenv("CIITA_MODULE"), "CRC_Cor_TSES_all_genes_v2.xlsx")
if (file.exists(ranking)) {
  CRC_GENE <- openxlsx::read.xlsx(ranking, sheet = 1)
} else {
  ranking <- file.path(dirname(Sys.getenv("CIITA_MODULE")), "04_tcga", "CRC_Cor_TSES_all_genes_v2.csv")
  CRC_GENE <- read.csv(ranking)
}
stopifnot("gene" %in% names(CRC_GENE), nrow(CRC_GENE) >= 50)

CRC_GENE$gene[1:50]

# Compare the top 50 robust positive genes with the first 50 TCGA CRC entries.
TOPGEN = plot_data %>%
  filter(Significance == "Robust Positive") %>%
  arrange(desc(Spearman_R_pb)) %>%
  slice_head(n = 50)

Cor_TSES_all_genes = intersect(TOPGEN$Gene,CRC_GENE$gene[1:50])

saveRDS(Cor_TSES_all_genes,file = file.path(intermediate_dir, "intersectr_Cor_TSES_all_genes.rds"))

Cor_TSES_all_genes = intersect(TOPGEN$Gene,CRC_GENE$gene[1:50])
Cor_TSES_all_genes

library(ggVennDiagram)
library(ggplot2)

genes_list <- list(
  "CRC-scRNA" = TOPGEN$Gene,
  "TCGA-CRC" = CRC_GENE$gene[1:50]
)

p <- ggVennDiagram(genes_list,
                   label_alpha = 0,
                   edge_size = 0.5) +
  scale_fill_gradient(low = "#EADCF8", high = "#5DADE2") +
  theme(legend.position = "none") +
  ggtitle("Conserved Core of the Tumor Self-Exposure Program") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))

print(p)
 ggsave(file.path(candidate_result_dir, "TSES_Venn_Diagram.pdf"), p, width = 6, height = 5)

 library(gt)

# These qualitative annotations were supplied manually and are independent of the rank calculation.
 tses_data <- data.frame(
   Gene = c("CIITA", "HLA-DMA", "HLA-DRB1", "GBP4", "PARP14", "PARP9",
            "UBE2L6", "SAMD9L", "TRIM69", "PLAAT4", "LAP3", "HLA-E"),
   Presentation = c("★★★★★", "★★★★★", "★★★★★", "△", "△", "△",
                    "△", "△", "×", "×", "△", "△"),
   Recruitment = c("★★★", "×", "×", "×", "△", "△",
                   "×", "×", "△", "△", "×", "-"),
   Activation = c("★★★★", "△", "△", "★★★★", "★★★★", "★★★★",
                  "★★★★", "★★★", "★★★", "△", "△", "-"),
   Localization = c("master regulator", "MHC-II machinery", "MHC-II", "IFN effector",
                    "IFN regulator", "IFN regulator", "ISG pathway", "IFN effector",
                    "innate sensing", "lipid immunity", "processing", "checkpoint")
 )

 tses_table <- gt(tses_data) %>%
   tab_header(
     title = md("**TSES Intersection Genes: Immune Functional Profiling**")
   ) %>%
   cols_label(
     Gene = md("**Gene**"),
     Presentation = md("**Presentation**"),
     Recruitment = md("**Recruitment**"),
     Activation = md("**Activation**"),
     Localization = md("**Localization**")
   ) %>%
   cols_align(
     align = "left",
     columns = c(Gene, Localization)
   ) %>%
   cols_align(
     align = "center",
     columns = c(Presentation, Recruitment, Activation)
   ) %>%
   tab_options(
     table.border.top.color = "black",
     table.border.top.width = px(2),
     table.border.bottom.color = "black",
     table.border.bottom.width = px(2),
     heading.border.bottom.color = "black",
     column_labels.border.top.color = "black",
     column_labels.border.bottom.color = "black",
     column_labels.border.bottom.width = px(2),
     table.width = pct(80)
   ) %>%
   tab_style(
     style = list(
       cell_text(weight = "bold")
     ),
     locations = cells_body(
       rows = Gene == "CIITA"
     )
   )

 print(tses_table)

 gtsave(tses_table, filename = file.path(immune_function_dir, "TSES_Immune_Function_Table.docx"))

 gtsave(tses_table, filename = file.path(immune_function_dir, "TSES_Immune_Function_Table.html"))

 gtsave(tses_table,
        filename = file.path(immune_function_dir, "TSES_Immune_Function_Table.pdf"),
        vwidth = 1000,
        vheight = 500,
        zoom = 1)
