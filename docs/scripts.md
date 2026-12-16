# Analysis script index

The table lists the 51 study scripts by module. Numbering indicates the suggested reading order. Use the [input guide](inputs.md) to identify optional branches, dependencies and shared objects. Files under helpers are sourced by other scripts.

| Script | Purpose |
| --- | --- |
| [01_crc_icb/01_score_tses.R](../01_crc_icb/01_score_tses.R) | Compute five module scores and summarize TSES by patient in GSE236581. |
| [01_crc_icb/02_patient_roc.R](../01_crc_icb/02_patient_roc.R) | Compare patient-level ROC curves for TSES and its components. |
| [01_crc_icb/03_patient_counts.R](../01_crc_icb/03_patient_counts.R) | Summarize epithelial cell counts by CIITA status and patient. |
| [01_crc_icb/04_tses_correlations.R](../01_crc_icb/04_tses_correlations.R) | Compare cell-level and patient-level Spearman correlations with TSES. |
| [01_crc_icb/05_candidate_overlap.R](../01_crc_icb/05_candidate_overlap.R) | Intersect tumor-cell and TCGA candidate lists and draw the overlap. |
| [01_crc_icb/06_anchor_gsea.R](../01_crc_icb/06_anchor_gsea.R) | Test pathway enrichment for genes ranked against each anchor. |
| [01_crc_icb/exploratory/module_sensitivity.R](../01_crc_icb/exploratory/module_sensitivity.R) | Explore the sensitivity of TSES to candidate gene sets. |
| [02_gastric_icb/01_prepare_cohort.R](../02_gastric_icb/01_prepare_cohort.R) | Map Entrez IDs to symbols and align expression columns with patient records. |
| [02_gastric_icb/02_score_tses.R](../02_gastric_icb/02_score_tses.R) | Score gastric tumors and compare responses to pembrolizumab. |
| [02_gastric_icb/03_module_roc.R](../02_gastric_icb/03_module_roc.R) | Check module scores against the gastric cohort results and export ROC curves. |
| [03_ct26_single_cell/01_process_cells.R](../03_ct26_single_cell/01_process_cells.R) | Read 10x matrices, filter cells, integrate samples and annotate CT26 cell populations. |
| [03_ct26_single_cell/02_annotate_myeloid.R](../03_ct26_single_cell/02_annotate_myeloid.R) | Recluster myeloid cells and assign study-specific subtype labels. |
| [03_ct26_single_cell/03_merge_annotations.R](../03_ct26_single_cell/03_merge_annotations.R) | Merge T-cell and myeloid annotations into the full CT26 object. |
| [03_ct26_single_cell/04_cell_proportions.R](../03_ct26_single_cell/04_cell_proportions.R) | Compare cell-type proportions across CT26 groups. |
| [03_ct26_single_cell/05_score_epithelial_cells.R](../03_ct26_single_cell/05_score_epithelial_cells.R) | Score tumor epithelial cells and compare the two CT26 groups. |
| [03_ct26_single_cell/cellchat/compare_database_subsets.R](../03_ct26_single_cell/cellchat/compare_database_subsets.R) | Compare CellChat database subsets and inspect group-specific networks. |
| [03_ct26_single_cell/cellchat/compare_groups.R](../03_ct26_single_cell/cellchat/compare_groups.R) | Infer CellChat networks by group and compare NC with Ciita overexpression. |
| [03_ct26_single_cell/cellchat/ligand_receptor_changes.R](../03_ct26_single_cell/cellchat/ligand_receptor_changes.R) | Inspect differential ligand-receptor interactions in the merged networks. |
| [03_ct26_single_cell/cellchat/plot_genes.R](../03_ct26_single_cell/cellchat/plot_genes.R) | Plot selected genes across annotated CT26 populations. |
| [03_ct26_single_cell/cellchat/plot_pathways.R](../03_ct26_single_cell/cellchat/plot_pathways.R) | Visualize selected pathways from the comparative CellChat session. |
| [03_ct26_single_cell/differential_expression.R](../03_ct26_single_cell/differential_expression.R) | Compare CT26 groups within annotated cell populations and plot pathway results. |
| [03_ct26_single_cell/helpers/check_markers.R](../03_ct26_single_cell/helpers/check_markers.R) | Review lineage markers and export cluster summaries for the active Seurat object. |
| [03_ct26_single_cell/helpers/harmony.R](../03_ct26_single_cell/helpers/harmony.R) | Normalize and integrate samples with Harmony, then inspect clustering resolutions. |
| [03_ct26_single_cell/helpers/libraries.R](../03_ct26_single_cell/helpers/libraries.R) | Load packages used by the CT26 single-cell analysis. |
| [03_ct26_single_cell/helpers/qc.R](../03_ct26_single_cell/helpers/qc.R) | Calculate quality metrics and filter CT26 single cells. |
| [03_ct26_single_cell/myeloid/plot_subtypes.R](../03_ct26_single_cell/myeloid/plot_subtypes.R) | Display myeloid markers and subtype distributions. |
| [03_ct26_single_cell/myeloid/trajectory.R](../03_ct26_single_cell/myeloid/trajectory.R) | Explore myeloid trajectories in the annotated subset with Monocle. |
| [03_ct26_single_cell/olink/serum_and_cell_expression.R](../03_ct26_single_cell/olink/serum_and_cell_expression.R) | Compare serum Olink measurements with expression in CT26 cell populations. |
| [03_ct26_single_cell/t_cells/plot_subtypes.R](../03_ct26_single_cell/t_cells/plot_subtypes.R) | Display T-cell markers and subtype distributions. |
| [03_ct26_single_cell/t_cells/trajectory.R](../03_ct26_single_cell/t_cells/trajectory.R) | Explore CD8 T-cell trajectories with Monocle. |
| [04_tcga/01_score_tses.R](../04_tcga/01_score_tses.R) | Standardize expression within each cancer type and compute TCGA TSES. |
| [04_tcga/02_survival.R](../04_tcga/02_survival.R) | Estimate cancer-specific TSES cutpoints and summarize survival. |
| [04_tcga/03_gene_correlations.R](../04_tcga/03_gene_correlations.R) | Rank genes by association with TSES across TCGA and within colorectal cancer. |
| [04_tcga/04_adjust_for_microenvironment.R](../04_tcga/04_adjust_for_microenvironment.R) | Estimate the association between CIITA and TSES after adjustment for tumor composition. |
| [04_tcga/ciita_pan_cancer.R](../04_tcga/ciita_pan_cancer.R) | Plot expression, immune associations and molecular features across TCGA cohorts. |
| [04_tcga/coad_candidates.R](../04_tcga/coad_candidates.R) | Explore COAD candidates and associations with MHC class II expression. |
| [04_tcga/mhc_i_correlations.R](../04_tcga/mhc_i_correlations.R) | Evaluate correlations with MHC class I genes in each cancer type. |
| [04_tcga/mhc_ii_correlations.R](../04_tcga/mhc_ii_correlations.R) | Evaluate correlations with MHC class II genes and inspect selected survival curves. |
| [05_ct26_bulk/01_enrichment_and_heatmaps.R](../05_ct26_bulk/01_enrichment_and_heatmaps.R) | Plot CT26 differential expression and enrichment using provider tables. |
| [05_ct26_bulk/02_horizontal_heatmaps.R](../05_ct26_bulk/02_horizontal_heatmaps.R) | Draw CT26 module heatmaps side by side and audit the matched genes. |
| [05_ct26_bulk/03_combined_heatmaps.R](../05_ct26_bulk/03_combined_heatmaps.R) | Draw CT26 module heatmaps in a combined layout and export the gene audit. |
| [06_pbmc/analyze_trust4.py](../06_pbmc/analyze_trust4.py) | Summarize TRUST4 clonotypes, repertoire diversity and overlap across PBMC samples. |
| [06_pbmc/build_composite_pdfs.py](../06_pbmc/build_composite_pdfs.py) | Combine repertoire statistics and plots into publication panels. |
| [06_pbmc/draw_gsea_vector_40mm.py](../06_pbmc/draw_gsea_vector_40mm.py) | Render individual Reactome enrichment curves as vector PDFs. |
| [06_pbmc/draw_immune_program_heatmap.py](../06_pbmc/draw_immune_program_heatmap.py) | Plot immune program expression and annotate provider-supplied differential results. |
| [06_pbmc/draw_main_gsea.py](../06_pbmc/draw_main_gsea.py) | Reconstruct selected Reactome enrichment curves from the provider report. |
| [06_pbmc/draw_requested_vector_pdfs.py](../06_pbmc/draw_requested_vector_pdfs.py) | Export vector versions of the PBMC expression and repertoire panels. |
| [06_pbmc/export_figures_pdf.py](../06_pbmc/export_figures_pdf.py) | Convert PBMC raster figures to individual and combined PDF files. |
| [06_pbmc/reanalyze_prism_ttest.py](../06_pbmc/reanalyze_prism_ttest.py) | Compute unpaired t tests and prepare tables for the repertoire panels. |
| [07_mageck/mageck_count_test.sh](../07_mageck/mageck_count_test.sh) | Count guide reads and compare C1 against N2 using MAGeCK. |
| [08_melanoma_icb/01_score_and_survival.R](../08_melanoma_icb/01_score_and_survival.R) | Score the GSE78220 cohort and evaluate response and survival. |
