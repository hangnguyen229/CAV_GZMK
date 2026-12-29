# Bulk RNA-seq of GZMK-treated human vascular smooth muscle cells

The script follows the 21 December manuscript. It compares GZMK with time-matched controls at 1, 3, 6, 12, 24 and 48 hours, with three wells per condition and time point.

| Panel | Analysis and output |
| --- | --- |
| 5A | PCA of the 500 most variable genes after variance stabilization, with treatment centroids connected in time order |
| 5B | Six DESeq2 Wald contrasts and volcano plots |
| 5C–D | Three temporal clusters, trajectories and Hallmark overrepresentation |
| 6A and 6D | Normalized IL6 and ACAN counts and time-matched comparisons |
| S6A–D | PC1 module profiles, GO biological processes, PC2 module profiles and 50 genes with the largest absolute PC2 loadings |
| S7A–C | Two-cluster heatmap, trajectories and Hallmark overrepresentation |
| S8A | CollecTRI and decoupleR ULM activities for the 16 manuscript TFs. The limma F-test jointly tests treatment and its interactions with time. |
| S8B | Coauthor diagram with manual annotations and optional GENIE3 inference |

## Repository files

- [Sample mapping](sample_metadata.csv) links every well to the count workbook.
- [Panel mapping](script_to_figure.csv) identifies plotting blocks, output names and copied artwork.
- [Software versions](package_versions.csv) lists R 4.4.1 and 20 packages by use. [Session details](sessionInfo.txt) describe the local documentation session on 22 December 2026. These records cannot establish the historical coauthor environments.
- [Input guide](input_data.md) covers file layout, count units, sample design and external resources.

## Running the script

Use a clean R session in a new directory. Running the script replaces files with matching names in figures/ and results/. Place the following inputs there. This archive contains code and documentation. Supply the inputs described in [input_data.md](input_data.md).

- Expression_Profile.GRCh38.gene.xlsx, first sheet with Gene_ID, Gene_Symbol, gene_biotype and 36 read-count columns such as 1h_C_1_Read_Count and 1h_GZMK_1_Read_Count.
- h.all.v2026.1.Hs.symbols.gmt, human MSigDB Hallmark sets.
- GZMK from Miguel/results/01_processed_data.rds and 02_clustering_results.rds. Set coauthor_dir to the coauthors' folder path if stored elsewhere.
- The original S8B PDF under the coauthors' Figures directory if copying the model. Its full name is specified in the script.
- For S8A, provide CollecTRI_network_used.csv with source, target and mor columns or allow decoupleR to retrieve the human network online.

Dependencies include DESeq2, readxl, ggplot2, ggrepel, dplyr, cluster, ComplexHeatmap, circlize, tidyverse, pheatmap, clusterProfiler, org.Hs.eg.db, enrichplot, decoupleR and limma. Optional rebuilds require DEGreport and GENIE3.

Run `source("Bulk_RNAseq_manuscript.R")`. The default uses the saved coauthor objects for S6 and S8. Setting rebuild_modules to TRUE repeats the symbol-level interaction test and temporal clustering. Check module membership against the archived results before using rebuilt IDs. Setting rebuild_network to TRUE exports inferred edges and regulators. The final S8B layout and biological annotations require the original artwork.

## Checks and differences from the manuscript artwork

- Panels were run in sections. The consolidated script passed a syntax check. A complete single-session run remains unverified. Module and network rebuilds were not run. S6B uses the original coauthor Figures/GO_clusters_PC1.pdf. Set rebuild_go to TRUE for a new enrichment analysis. This recalculation was not verified.
- The main analysis retained 2,025 temporal profiles after time-specific testing. Mean silhouette widths were 0.408 for two clusters and 0.340 for three. The manuscript uses three clusters in Figure 5 and two in S7.
- Figure 5B uses ggplot2 and highlights adjusted P < 0.05 with absolute log2 fold change > 1, following the Methods. The earlier plotting code colored points by adjusted P alone. Gene labels follow the archived selection.
- S6 plotting code was reconstructed from the saved coauthor results. Module IDs were taken from the panels. S6D matches all 50 original genes. GO terms can change with annotation versions.
- S8A uses recalculated scores from locally cached CollecTRI records. Fourteen of the 16 highest-ranked TFs matched the archived list. The plot retains the original 16, including PGR and FOXD1. Confirm scores with the original network before replacing the manuscript panel. The recalculated ranking is in results/04_Dynamic_TF_Activities_FDR05.csv.


## Interpreting the outputs

The main analysis retains genes with at least 10 reads in at least three wells. Positive log2 fold changes indicate higher expression with GZMK. Temporal clustering uses gene-wise standardized differences between treated and control mean variance-stabilized expression at each time. Results are written to results/ and PDFs to figures/. At the end of a successful run the script records results/sessionInfo.txt.

Set rebuild_go to TRUE to compute S6B with the installed annotation database. The default copies existing artwork for S6B and S8B only if the source PDFs are present. Check both files after running. The sample mapping and panel mapping are documentation and are not required by the script.
