# CIITA and tumor self-exposure

Analysis code for the CIITA study. The scripts calculate the Tumor Self-Exposure Score (TSES), assess its association with treatment response and survival, and characterize immune changes in experimental tumors and peripheral blood.

This repository contains 51 study scripts across eight modules. It includes analysis and plotting code. Sequencing reads, clinical records, third-party reports, fitted objects and rendered figures are supplied separately by the respective data holders.

## Find an analysis

| Module | Study question | Manuscript panels |
| --- | --- | --- |
| [CRC and immune checkpoint blockade](01_crc_icb/) | How does TSES in tumor epithelial cells relate to response in GSE236581? Which genes track with the score? | Fig. 1a,b,e,g and Extended Data Figs. 1a, 2f |
| [Gastric cancer](02_gastric_icb/) | How well do the score and its components distinguish responses in PRJEB25780? | Fig. 1c |
| [CT26 single-cell RNA-seq](03_ct26_single_cell/) | How do cell composition, epithelial programs and intercellular signaling vary between groups? Includes exploratory serum Olink comparisons. | Fig. 3b–g and Extended Data Fig. 4 |
| [TCGA](04_tcga/) | How do CIITA and TSES relate to immune features, tumor composition and survival across cancers? | Fig. 1d,f,k,l and Extended Data Figs. 1b,f–h, 2d,e,g,h |
| [CT26 bulk RNA-seq](05_ct26_bulk/) | Which immune programs and enriched pathways distinguish NC and Ciita overexpression? | Fig. 2c and Extended Data Fig. 3c |
| [HCT116 PBMC and TCR](06_pbmc/) | How do transcript abundance, Reactome enrichment and receptor repertoires differ between groups? | Fig. 6h–n and Extended Data Fig. 8 |
| [MAGeCK](07_mageck/) | How does guide abundance differ between the two screen samples? | Fig. 1i |
| [Melanoma](08_melanoma_icb/) | How does TSES relate to response and survival in GSE78220? | Extended Data Fig. 1c–e |

The panel references follow the study draft. [Browse the complete script index](docs/scripts.md) or [check inputs, run order and limitations](docs/inputs.md).

## Getting started

Run commands from the repository root. Use a separate R session for each analysis. The launcher resolves helper scripts relative to this repository and runs each analysis in its own working directory. By default, inputs and outputs share the folder `work/<module>/`. Set `CIITA_WORK` to an absolute path to use an external working directory.

Start with checks that require no study data. The package check reports missing packages by module and does not install them.

```sh
Rscript --vanilla tools/check.R --packages
python tools/check.py
bash -n 07_mageck/mageck_count_test.sh
```

### R analyses

Install the [R packages for the selected module](docs/r-packages.tsv). The inventory lists direct references in the scripts. Some packages are distributed through Bioconductor or their authors' repositories. Historical software versions were not fully recorded. The CRC scripts use Seurat layer accessors, while some CT26 analyses use the older assay slots and Monocle 2 interfaces.

For example, place the prepared epithelial Seurat object at `work/01_crc_icb/tumor_epi.rds`. Run the scoring script before the patient-level ROC analysis.

```sh
Rscript --vanilla run.R 01_crc_icb/01_score_tses.R
Rscript --vanilla run.R 01_crc_icb/02_patient_roc.R
```

The first script writes patient summaries, module definitions and a scored Seurat object. The second writes ROC curves and tables under `work/01_crc_icb/ROC_patient_summary/`. See the [CRC input specification](docs/inputs.md#01-crc-icb) for metadata fields and the optional preprocessing branch.

### Python analyses

Use Python 3.10 or later in an isolated environment. After preparing the six TRUST4 AIRR tables described in the [PBMC guide](docs/inputs.md#06-pbmc), run the repertoire analysis and group comparisons.

```sh
python -m pip install -r requirements.txt
python 06_pbmc/analyze_trust4.py
python 06_pbmc/reanalyze_prism_ttest.py
```

The expression heatmap and enrichment plots use separate provider files. They can be generated independently of the TCR analysis.

### Screen analysis

Use Bash with MAGeCK available on the executable search path. Supply the three [screen inputs](docs/inputs.md#07-mageck) before running the script.

```sh
bash 07_mageck/mageck_count_test.sh
```

## Interpreting this archive

The study uses both independent analyses and interactive figure scripts. A public accession identifies the source cohort. Some scripts start from annotated or processed objects that must match the schemas in the input guide. The repository checks validate structure and syntax. They do not establish numerical agreement with every manuscript panel.

Two points affect interpretation. The CT26 epithelial score has two archived gene dictionaries. The melanoma survival split needs reconciliation with the plotted group counts. The [input guide](docs/inputs.md) documents both cases, the original settings and the limits of the available records.
