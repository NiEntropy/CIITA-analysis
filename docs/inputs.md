# Inputs, outputs and run order

Paths below are relative to the module's own working directory. Use the same module names under `work/` or the directory selected by `CIITA_WORK`. Keep source data elsewhere and stage working copies here. Repeated runs can replace outputs with the same name. Use the [script index](scripts.md) to locate source files.

## 01 CRC ICB

**Cohort** — GSE236581. The scoring workflow starts with annotated tumor epithelial cells. It does not perform annotation from raw reads.

1. Supply `tumor_epi.rds`, a normalized Seurat object with gene symbols in the RNA assay. Metadata must include `Ident`, `Patient`, `Response`, `Treatment`, `MajorCellType`, `Tissue`, `TRG_status`, `Tumor_Regression_Ratio`, `Treatment_Regimen`, `TNM` and `Tumor_stage`. The archived response factor includes CR, PR and SD. Unrecognized values become missing.
2. Run `01_score_tses.R`. It intersects each module with the measured genes, computes five Seurat module scores and averages their standardized values per cell. It writes `modules.rds`, `patient_tses.rds`, `patient_tses.xlsx` and `seurat_obj_with_CIITA_TSES.rds`. The historical column name `mean_Antigen_Dispaly` is retained for compatibility.
3. Run `02_patient_roc.R` for patient-level discrimination or `03_patient_counts.R` for cell counts. The auxiliary ROC exports are kept separate from those in the scoring script.
4. Run `04_tses_correlations.R` for cell-level screening and patient-level validation. It writes `ranked_candidates.rds`. Run `05_candidate_overlap.R` with the ordered TCGA CRC table `CRC_Cor_TSES_all_genes_v2.xlsx` (first worksheet, column `gene`) or the reviewed v2 CSV generated in module 04. The two Venn labels follow the source of each list. The qualitative immune-function table contains manual annotations. PDF and Word export may require a browser and Pandoc.
5. Run `06_anchor_gsea.R` with `h.all.v2026.1.Hs.symbols.gmt` from MSigDB. The separate sensitivity analysis under `exploratory/` uses treatment metadata and is not required for scoring.

**Optional starting point** — If the prepared subset is absent, set `CIITA_PREPARE_CRC=1` to use `data/process/all_GSE236581crc_ICB.rds`. This activates the archived preprocessing alternative, selecting tumor epithelial cells from identifiers with more than 40 cells. The original script had this block disabled. Confirm cohort membership before comparing scores with a saved analysis. The later pseudobulk screen independently requires at least 20 cells per identifier.

## 02 Gastric ICB

**Cohort** — PRJEB25780, Kim et al. The scripts expect processed clinical and expression tables. Place the following files in `Kim2018_PD1_Gastric_RNASeq/`.

- `ICB.Kim2018_Pembrolizumab_Gastric.clinical` with patient and response fields
- `ICB.Kim2018_Pembrolizumab_Gastric.self_subtract` with an Entrez column followed by sample columns

Run scripts 01, 02 and 03 in order. The first produces `R1_EXP_MD.RDATA` containing `exp` and `md`. The second writes `TSES_26/Gastric_TSES_Final_Results.csv`. The third checks sample identities, scores and responses against that file before drawing component ROC curves. Response 1 denotes a responder. Leave `KIM2018_COHORT_DIR` unset unless using a separate cohort directory.

## 03 CT26 single cell

**Core analysis** — Place one 10x matrix directory per sample under `RAW/`. Keep the original sample identifiers. The study annotation assigns `oe-1` and `oe-2` to OE and the remaining study samples to NC. Review these assignments for any new input.

- Run `01_process_cells.R` in stages to inspect QC, Harmony integration, markers, cluster labels and T-cell subtypes. Files in `helpers/` run in the calling session. The numeric cluster assignments are specific to the saved clustering. Check the identities against marker expression before reuse.
- Run `02_annotate_myeloid.R` with `sce.all.int.rds`. The merge script requires that parent object, `sub_sce/T_celltype.sce.all.int.RDS` and `sub_Monocyte/Monocyte_celltype.sce.all.int.RDS`.
- Run `03_merge_annotations.R` to create `rename.sce.all.int.rds`. This annotated object is also a valid starting point for downstream analyses. The proportion plots use the original full sample totals of 24,787 NC cells and 19,338 OE cells, including for subtype plots. The optional dot plot reads a vector of symbols from `markers.rds`.
- The myeloid and T-cell trajectory scripts use the respective subset objects. Differential expression uses the merged object. Its enrichment panel also reads `differential_expression/enrichment/T_up_PathAnalysis/T_up.xlsx`, worksheet 2.

**Epithelial score** — The archived code defines both human-style and mouse gene symbols. The original scoring call uses the first list. The default `CIITA_CT26_SYMBOLS=archived` preserves this choice and stops if any module has no matches. Use `CIITA_CT26_SYMBOLS=mouse` only when the mouse dictionary matches the intended analysis. This choice can change scores. The dictionary used for the published panel has not been independently established.

**CellChat and Olink** — Treat the CellChat scripts as analysis sections. The database subset models write to `database_subsets/`. The comparison expects matched `NC_res_cellchat.rds` and `OE_res_cellchat.rds` in `all_networks/`. Check the database and group definitions before reusing models across analyses. An optional diagnostic for `nc-1` is enabled by `CIITA_SINGLE_SAMPLE=1`. Set `CIITA_WORKERS` to control parallel workers. The comparison saves `all_networks/merged_cellchat.rds` for plotting. The pathway script uses `CIITA_SIGNALING` to specify a pathway present in the fitted model. Plot sections assume the study's cell-type order and available interactions.

The Olink script uses the merged CellChat object, the annotated Seurat object and `olink_dat/ttest_result_OE_vs_NC_annotation_all.xls`. The assay was performed externally. This code explores expression of selected proteins' corresponding genes.

## 04 TCGA

1. Place `all_cancers_tpm_data.rds` and `all_cancers_meta.rds` in this directory. Use the TCGAplot-compatible expression and sample annotations with tumor status, cancer type, sample identifiers and survival fields. Run `01_score_tses.R` for standardized scores, `TCGA_pan_cancer_TSES_scores.csv` and `tcga_objects.rds`.
2. Run `02_survival.R` for the survival plots and Cox tables. Cohorts require at least 20 complete records and five events. The minimum group fraction is 0.25. COAD and READ use cancer-specific cutpoints before pooling.
3. Run `03_gene_correlations.R` with the saved objects. After computing the CRC ranking it reads `CRC_cor_TSES_all_genes.xlsx` from the original review step. The reviewed worksheet is external. Its row order affects the top 50 list. The resulting `CRC_Cor_TSES_all_genes_v2.csv` can be used by module 01.
4. Run `04_adjust_for_microenvironment.R` with `immuscore.rds`, a data frame with sample IDs as row names and columns `ImmuneScore` and `StromalScore`. The script matches the first 12 characters of the identifiers.
5. The other scripts explore TCGAplot associations. The MHC analyses read `gencode.v26.annotation.txt` and `mhc_gene_sets.xlsx` (worksheet 2). The COAD candidate analysis also reads `MHCII.pos_gene.rds`. The candidate lists vary by script. Platform-generated TIDE plots are outside this repository.

## 05 CT26 bulk

Use `data/OEvsNC_deg_all.xls` and `data/ct26_oe_enrichment.xlsx` for the provider-based plots. The enrichment script refers to specific rows in worksheets 1 and 2. Check the row order and the six expression columns before using a new export.

The two module layouts independently read `expression.rds`, a numeric matrix with gene symbols as row names and columns NC1, NC2, NC3, OE1, OE2 and OE3. The default assumes linear normalized expression. Both layouts write to `plot_20250625/TSES_modules/` and share some filenames. Keep each layout's exports separately if both are needed.

## 06 PBMC

**Expression and enrichment** — Novogene supplied expression estimates, differential analysis and enrichment reports for the HCT116 study. Copy the contents of the human result folder into `provider/` while preserving the following paths.

- `3.Quant/1.Count/gene_fpkm.xls`
- `4.Differential/1.deglist/CIITA_OEvsNC/CIITA_OEvsNC_deg.xls`
- `5.Enrichment/3.Reactome/CIITA_OEvsNC/GSEA/` with the ranked gene list, the CIITA_OE report and the three pathway subdirectories listed in `draw_main_gsea.py`

Run `draw_immune_program_heatmap.py` for the expression panels. Run `draw_main_gsea.py` and `draw_gsea_vector_40mm.py` for enrichment curves. Some output filenames retain earlier figure numbers.

**TCR repertoire** — Supply one TRUST4 AIRR file per sample in `raw/`, named `<sample>_airr.tsv`. The identifiers are NC1, NC2, NC3, CIITA_OE1, CIITA_OE2 and CIITA_OE3. Optional provider QC inputs are `1.QC/4.Stat/data_table.xls` and `7.SNP/1.snpsite/all_sample_SNP.vcf`. Run `analyze_trust4.py`, then `reanalyze_prism_ttest.py`, then `build_composite_pdfs.py`. Use `draw_requested_vector_pdfs.py` after generating both the immune heatmap and TCR tables. The PDF exporter reads existing raster figures. Outputs include tables, figures and PDF files. Set `CIITA_FONTS` to a directory with Arial font files for matching typography. Fallback fonts can change the layout.

## 07 MAGeCK

Place `TSES_SAM_Mus.csv`, `C1_1.fq.gz` and `N2_1.fq.gz` in this directory. The archived commands compare C1 as the test sample with N2 as the control. Check the sample sheet before assigning biological group labels. Outputs go to `results/`.

## 08 Melanoma ICB

**Cohort** — GSE78220. Provide `ph_dat.epx_2024-11-1.RData` containing a gene-by-sample expression matrix named `exp` and a clinical table named `ph_dat` with patient IDs as row names, response, survival status, survival time and age. The script compares complete responses with partial responses and progressive disease.

The archived `surv_cutpoint` call sets `minprop = 0.30`. The saved plot shows 20 and 7 patients. The smaller displayed group contains 7 of 27 patients, below 30%. Check the fitted cutpoint, tied scores, group assignment rule and final cohort before treating the plot as reproduced. The recorded parameter is preserved.
