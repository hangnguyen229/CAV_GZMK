# GZMK expression in human cardiac allograft vasculopathy

## Single-cell RNA sequencing and T-cell receptor analysis

This workflow characterizes graft-infiltrating immune cells in five explanted cardiac allografts with cardiac allograft vasculopathy (CAV). It resolves CD4 T-cell, CD8 T-cell and NK-cell states and compares graft CD8 T-cell receptor (TCR) sequences with matched blood repertoires in three recipients.

The documentation accompanies five R scripts. It covers Figures 1B–E, 1G–H, S1A–F, 3A and S3. It excludes the study schematic, Figure 1F, the retired clonotype composition panel and other experimental platforms.

## Files in the documentation bundle

| File | Contents |
|---|---|
| [input_data.md](input_data.md) | Required inputs, paths, formats, external references and intermediate objects |
| [sample_metadata.csv](sample_metadata.csv) | Nine libraries, five case codes, sample fractions, QC settings, archived immune-cell counts and TCR pairing |
| [script_to_figure.csv](script_to_figure.csv) | Panel, generating script, calculation, denominator, output path and source table |
| [package_versions.csv](package_versions.csv) | R packages and versions recorded in the analysis environment |
| [sessionInfo.txt](sessionInfo.txt) | R version, operating system, platform, numerical libraries and loaded namespaces |

The documentation archive contains no patient-level sequencing records, RDS objects or R scripts. Place these six files alongside the five analysis scripts when preparing the code release.

## Cohort and numbering

Use the case code to link analyses. The TCR panels renumber the three recipients with paired blood data. Total and CD45-enriched libraries from one explant represent the same biological sample.

| Case | Figures 1 and S1 | Libraries | Archived immune cells | Figures 3A and S3 |
|---|---|---|---:|---|
| CAV113 | Explant 1 | EZ02 | 5,921 | — |
| CAV115 | Explant 2 | EZ04, EZ05 | 2,381 | Explant 1 |
| CAV118 | Explant 3 | EZ06, EZ07 | 6,570 | Explant 2 |
| CAV119 | Explant 4 | EZ08, EZ09 | 1,811 | — |
| CAV124 | Explant 5 | EZ16, EZ17 | 4,990 | Explant 3 |
| **Total** | **5 explants** | **9 libraries** | **21,673** | **3 paired recipients** |

## Run the analysis

Use a writable copy of the input directory. The scripts write intermediate objects and can replace existing files, including combine.rds and cd45all.rds. Keep the archived objects separate. Prepare the directory names in [input_data.md](input_data.md) before running script 01.

The recorded environment used R 4.4.1 on macOS 15.8.1. Install the direct dependencies listed in package_versions.csv and their dependencies, including the Bioconductor packages SingleR, celldex, SingleCellExperiment and scRepertoire. Script 02 requires access to external reference data and ScType code. Script 05 uses Cairo PDF support.

Start a fresh R session with the input root as the working directory. The example assumes that the five scripts are in a subdirectory named scripts. If they are in the input root, set script_dir to ".". Run the steps in order in the same session. Review the cluster identities at each annotation step before continuing.

```r
script_dir <- "scripts"
source(file.path(script_dir, "01_scRNAseq_preprocessing.R"))
source(file.path(script_dir, "02_scRNAseq_integration_annotation.R"))
source(file.path(script_dir, "03_scRNAseq_CD45_processing.R"))
source(file.path(script_dir, "04_scRNAseq_CD4_CD8_NK_processing.R"))
source(file.path(script_dir, "05_TCR_manuscript_figures.R"))
```

| Step | Analysis | Principal output |
|---|---|---|
| 01 | Import nine libraries, estimate ambient RNA in eight with SoupX and filter cells | One Seurat object per library |
| 02 | Merge libraries, integrate with Harmony, cluster on dimensions 1–22 and review SingleR, ScType and marker evidence | combine.rds |
| 03 | Select immune cells, integrate by library with CCA, cluster on dimensions 1–13 at resolution 0.5 and annotate 13 clusters | cd45all.rds, Figures 1B–E and S1A–C |
| 04 | Integrate by case within each lineage and annotate subtypes | cd4.rds, cd8.rds, NK.rds, Figures 1G–H and S1D–F |
| 05 | Link graft V(D)J contigs to CD8 cells and test paired blood overlap | Rebuilt CD8 metadata, Figures 3A and S3 |

The first four scripts share objects and directory variables. Script 05 can run independently once cd8.rds, all four graft contig files and the blood TSV are available. Scripts 03 and 04 save PDFs and CSVs to Manuscript_panels. Script 05 saves PDFs to TCR_manuscript_figures. Its filename Figure_S3B.pdf corresponds to the single retained Figure S3.

## Interpretation and checks

- Figure 1C averages the five within-explant proportions with equal weights. Figure 1D ranks positive markers by average log2 fold change among scaled genes, retains ties at rank ten, and standardizes gene expression across three population means.
- Script 04 selects CD3E-positive cells from the annotated T-cell populations. CD8A or CD8B detection assigns cells to CD8. The remaining cells form the operational CD4 group without requiring detectable CD4. NK cells must lack detectable CD3G and CD3D. The CD4, CD8 and NK analyses use 18, 15 and 5 CCA dimensions and resolutions 0.5, 0.5 and 0.2, respectively.
- The archived lineage objects contain 5,663 CD4, 4,058 CD8 and 2,715 NK cells. Their additional expression filters and reassignment rules differ from the major population labels in Figure 1C. The figure code displays archived CD8 TPEX labels as CD8 late-TEM.
- Figure 3A counts distinct graft beta CDR3 nucleotide sequences separately within each recipient and GZMK group. A match requires the exact nucleotide string within a blood rearrangement from the same recipient. A sequence can contribute to both groups.
- Figure S3 counts evaluable graft CTaa clonotypes with at least two GZMK-positive cells. Detection requires a matching beta chain from at least one positive member. This denominator differs from Figure 3A.

| Paired recipient | Figure 3A GZMK+ | Figure 3A GZMK− | Figure S3 |
|---|---:|---:|---:|
| CAV115 | 11/33 | 3/83 | 2/4 |
| CAV118 | 11/51 | 7/61 | 4/9 |
| CAV124 | 42/73 | 36/71 | 15/18 |

## Reproducibility and data access

The five scripts parsed successfully. Script 05 was tested with archived inputs and reproduced the counts above. The cell counts are reference checks from archived objects. The complete pipeline from Cell Ranger matrices was not rerun. Numeric cluster IDs can change after reclustering. Check marker expression and cell membership before reusing hard-coded labels.

The software snapshot records the environment available on December 22, 2026. It does not establish historical package versions. The package list is an inventory rather than a dependency lockfile. The ScType branch and reference data are not version-pinned in the scripts.

The analysis requires human sequencing data distributed separately from this documentation. Dataset accession numbers and access procedures were not supplied. Add the approved data availability statement and repository identifiers before public release.
