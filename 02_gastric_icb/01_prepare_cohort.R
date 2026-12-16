# Map Entrez IDs to symbols and align expression columns with patient records.

md <- data.table::fread("Kim2018_PD1_Gastric_RNASeq/ICB.Kim2018_Pembrolizumab_Gastric.clinical")
exp <- data.table::fread("Kim2018_PD1_Gastric_RNASeq/ICB.Kim2018_Pembrolizumab_Gastric.self_subtract")

library(clusterProfiler)
library(org.Hs.eg.db)

test_genes <- exp$Entrez

# Map human Entrez identifiers to gene symbols.
SYMBOL_ID <- bitr(test_genes, fromType="ENTREZID", toType="SYMBOL", OrgDb=org.Hs.eg.db)
SYMBOL_ID <- na.omit(SYMBOL_ID)

exp_1 <- exp[match(SYMBOL_ID$ENTREZID, test_genes),]
identical(as.character(exp_1$Entrez),SYMBOL_ID$ENTREZID)
exp_1$SYMBOL_ID <- SYMBOL_ID$SYMBOL
exp_1 <- na.omit(exp_1)
library(tibble)
exp <- exp_1[,-1]
  exp <- column_to_rownames(exp, var="SYMBOL_ID")

# Match the clinical rows to the expression columns before saving.
 md <-  md[match(colnames(exp),md$patient),]

 identical(md$patient,colnames(exp))

 save(exp,md,file = "R1_EXP_MD.RDATA")
