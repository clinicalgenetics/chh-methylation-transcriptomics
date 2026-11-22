# Blood DNA methylation and multi-lineage transcriptomics in cartilage-hair hypoplasia

Analysis code for:

> Vats S, Vakkilainen S, Muurinen M, Skoog T, Katayama S, Einarsdottir E, Honkanen J, Salo H,
> Kere J, Pekkinen M, Mäkitie O. Blood DNA methylation and multi-lineage transcriptomics reveal an
> accelerated immune aging-like state in cartilage-hair hypoplasia. *

The notebooks reproduce the results, figures and supplementary tables of the manuscript from
EPIC IDAT files and RNA-seq count tables. Rendered notebooks are in [`docs/`](docs/).

## Repository layout

```
analysis/   R Markdown notebooks, run in order (01 → 10)
R/          plotting helpers; eeaa_chen.R (EEAA of Chen et al., the EEAA() code of methylclock 1.99.4, MIT)
data/       input data (not distributed; see "Input data")
results/    outputs, created by the notebooks
docs/       rendered notebooks (HTML); each ends with its session information
run_all.R   renders analysis/ in order into docs/
```

## Notebooks

| Notebook | Content |
|---|---|
| `01_preprocessing_qc.Rmd` | IDAT import (RnBeads, hg38), normalisation, probe/sample filtering, replicate removal, β and M-values |
| `02_dma_cases_vs_controls.Rmd` | Patients vs unrelated controls: limma, BACON, ORA (missMethyl), methylGSA, promoters, DMRcate, eFORGE input |
| `03_dma_cases_vs_siblings.Rmd` | Patients vs siblings with kindred blocking; *RMRP* allele dosage; methylGSA; promoters; DMRcate |
| `04_concordance_contrasts.Rmd` | Agreement between the two contrasts; locus data for DMRs called in both |
| `05_fibroblast_rnaseq.Rmd` | Re-analysis of CHH fibroblast STRT RNA-seq (ENA PRJEB23608): QC, DESeq2, GSEA |
| `06_sorted_blood_rnaseq.Rmd` | Sorted CD8⁺, CD4⁺ and CD14⁺ STRT RNA-seq: QC, DESeq2, GSEA |
| `07_cross_omics_overlap.Rmd` | Methylation–expression overlap at gene, gene-set and promoter level |
| `08_epigenetic_clocks_clinical.Rmd` | IEAA, EEAA (Chen et al.), PhenoAA, HannumAA, DunedinPACE (QC-filtered β; all-CpG sensitivity); group comparisons; birth length |
| `09_figures.Rmd` | All figure panels at final size, from the objects written by 02–08 |
| `10_supplementary_tables.Rmd` | Additional file 2 (Tables S1–S21, one sheet each) from the outputs of 02–09 |

Notebooks 02–08 write figure inputs to `results/objects/*.rds`; `09_figures.Rmd` only reads them.

## Figures

| Figure | Notebook | Output (under `results/`) |
|---|---|---|
| 1A–F | 09 | `figures/Fig1*.png` |
| 2A–D | 09 | `figures/Fig2*.png` |
| 3A–F | 09 | `figures/Fig3*.png` |
| 4A–D | 09 | `figures/Fig4*.png` |
| 5A–C | 09 | `figures/Fig5*.png` |
| S1 | 01 | `FigS1*.pdf` |
| S2A–C / S2D | 02 / 03 | `DMA_cases_controls/FigS2A-C_QQ_casecontrol.pdf`, `DMA_cases_siblings/FigS2D_QQ_casesibling.pdf` |
| S3, S4, S5, S6, S7, S9 | 09 | `figures/FigS*.png` |
| S8A / S8B | 05 / 06 | `rnaseq_fib_output/FigS8A_fibroblast_well_QC.pdf`, `deseq2_bloodcells/FigS8B_blood_well_QC.pdf` |

## Supplementary tables

`10_supplementary_tables.Rmd` writes Additional file 2 to `results/supplementary/Additional_file_2.xlsx`:
one sheet per table (Table S1 to Table S21), each with a title row, a note row and one or more blocks.

| Table | Built from (under `results/`) |
|---|---|
| S1 | compiled separately (title-only sheet) |
| S2 | installed package versions |
| S3, S4 | `DMA_cases_controls/DMP_patientVScontrols_BACON_anno.csv`, `DMA_cases_siblings/DMP_patientVSsiblings_anno.csv` (FDR < 0.05) |
| S5, S6 | `concordance_CC_vs_Sib/methylGSA_{GO,Hallmark}_significant_both_contrasts.csv` |
| S7 | `DMA_cases_controls/DMProm_patientVScontrols_BACON_anno.csv`, `GSEA_*_promoters_BACON.csv` |
| S8 | `DMA_cases_controls/DMR_CASESVSCONTROLS_hg38.csv`, `DMA_cases_siblings/DMR_CASESVSSIBLINGS_hg38.csv` (filtered) |
| S9 | `Clocks_clinical/*.csv` |
| S10, S13 | `figures/TableS10_cpg_context_enrichment.csv`, `figures/TableS13_fetal_thymus_probes.csv` |
| S11, S12 | `eforge/eforge_{hyper,hypo}.850k.erc2-DHS.chart` |
| S14–S16 | `deseq2_bloodcells/` |
| S17–S19 | `rnaseq_fib_output/` |
| S20, S21 | `concordance_omics/` |

## Input data

Individual-level methylation, genotype and clinical data cannot be shared publicly (ethics
approval and participant consent); they are available from the corresponding author on
reasonable request, subject to the required approvals. Expected files:

| Path | Content |
|---|---|
| `data/idats/` | EPIC IDAT files |
| `data/epic_sample_info.xlsx` | `project_id`, `sample_ID`, `Sentrix_ID`, `Sentrix_Position`, `group`, `gender`, `Sample_Plate` |
| `data/clinical.xlsx` | `sample_ID`, `Age_at_sampling`, `kindred_number`, `birth_length_sd` |
| `data/cell_type_estimates.csv` | `Sample_Name`, `Bcell`, `CD4T`, `CD8T`, `Mono`, `NK`, `Neu` (FlowSorted.Blood.EPIC) |
| `data/case_sibling_info.csv` | `sample_id`, `status`, `kindred_number`, `rmrp_mutation` |
| `data/rnaseq_fib_feature_count/featureCounts_gene.txt` | featureCounts, fibroblast library (RHH2) |
| `data/featureCounts_bloodcells/featureCounts_RHH3_gene.txt`, `coldata_RHH3.txt` | featureCounts and well sheet, sorted blood-cell library (RHH3) |
| `data/strt_well_qc.csv` | STRTprep per-well QC metrics (RHH2, RHH3) |
| `data/strt_sample_design.csv` | STRT well design sheet (RHH2) |

Public inputs:

| Path | Source |
|---|---|
| `data/infinium-methylationepic-v-1-0-b5-manifest-file.csv` | Illumina MethylationEPIC v1.0 B5 manifest |
| `data/Vakkilainen2019_TableS4.csv` | Vakkilainen *et al.* 2019, Supplementary Table S4 (fibroblast DE genes) |
| `results/hg19ToHg38.over.chain` | UCSC liftOver chain, https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz (decompressed) |
| fibroblast BAM files | ENA PRJEB23608 (counted with featureCounts v2.1.1, GENCODE v44lift37) |

Steps run outside R:

- Cell-type proportions (`data/cell_type_estimates.csv`) were estimated with FlowSorted.Blood.EPIC.
- eFORGE v2.0 (https://eforge.altiusinstitute.org; Illumina EPIC, consolidated Roadmap DHS) was run
  on `results/DMA_cases_controls/eFORGE_{hyper,hypo}_top1000.txt`; the DHS chart files are placed in
  `results/eforge/` as `eforge_hyper.850k.erc2-DHS.chart` and `eforge_hypo.850k.erc2-DHS.chart`.
- featureCounts quantification of the STRT BAM files.

## Reproducing the analysis

1. Clone the repository and open it as an RStudio project (paths resolve from the repository root
   via [`here`](https://here.r-lib.org)).
2. Place the input files as listed above.
3. Restore the package environment: `renv::restore()`.
4. `source("run_all.R")`, or knit the notebooks in order.

Thresholds (FDR < 0.05, |Δβ| ≥ 0.02) and the random seed (123) are notebook parameters.

## Software

R 4.5.0 with Bioconductor. Main packages: RnBeads, limma, bacon, DMRcate, missMethyl, methylGSA,
clusterProfiler, ReactomePA, msigdbr, DESeq2, methylCIPHER, DunedinPACE, lme4/lmerTest, nlme,
openxlsx, janitor, readxl, data.table, dplyr, tidyr, ggplot2, patchwork, ggrepel, cowplot, ragg, here, rmarkdown. Exact versions: `renv.lock` and the session information at the end of each notebook.

Code development was assisted by an AI tool (Claude, Anthropic); all analyses were designed,
reviewed and run by the authors.

## Licence

MIT (see `LICENSE`).

## Contact

Sakshi Vats, Department of Molecular Medicine and Surgery, Karolinska Institutet, Stockholm, Sweden.
