# Input data and sample identifiers

## Gene counts

Place `Expression_Profile.GRCh38.gene.xlsx` in the working directory. The analysis starts with gene-level counts. Read alignment and quantification are upstream of this repository.

The first worksheet contains one row per gene. Preserve Gene_ID, Gene_Symbol, Description and gene_biotype where available. Gene_ID and Gene_Symbol are required. Retain gene_biotype to reproduce the protein-coding restriction for temporal clustering. Use finite nonnegative integer counts. TPM and FPKM are unsuitable inputs.

The 36 count columns follow `<time>h_<treatment>_<well>_Read_Count`. For example, `12h_GZMK_2_Read_Count` is well 2 after 12 hours of GZMK treatment. C indicates time-matched control. The six time points are 1, 3, 6, 12, 24 and 48 hours. Each condition has three wells at each time point.

[Sample mapping](sample_metadata.csv) gives the exact workbook header and one-based column index. sample_id removes the count suffix. time_h and time give elapsed hours. group is the DESeq2 condition and time combination. Well numbers identify wells within a condition and time point. They do not establish donor identity or pairing. The script derives metadata from column names and does not import this CSV.

## Resources and saved objects

Paths are relative to the working directory. Change coauthor_dir in the script if the coauthor directory is elsewhere.

| Path | Purpose |
| --- | --- |
| h.all.v2026.1.Hs.symbols.gmt | Human MSigDB Hallmark gene sets for 5D and S7C. Obtain the indicated release from [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/). |
| GZMK from Miguel/results/01_processed_data.rds | Supplementary variance-stabilized expression, sample metadata and PCA |
| GZMK from Miguel/results/02_clustering_results.rds | DEGreport module membership, normalized expression and divergent modules |
| GZMK from Miguel/Figures/GO_clusters_PC1.pdf | Original S6B artwork copied by default when present |
| GZMK from Miguel/Figures/Inferred Transcriptional Cascade of GZMK-Induced TFs Divergent Temporal Trajectories.pdf | Original annotated S8B model copied when present |
| CollecTRI_network_used.csv | Optional human TF network for S8A and network inference. Columns source and target contain gene symbols and mor encodes regulatory direction. Without this file the script requests CollecTRI online. |

The two RDS files are required by default. With rebuild_modules enabled, the script retains the highest-total-count row for each nonempty gene symbol, tests the time-by-treatment interaction using DESeq2 and clusters significant genes with DEGreport. Verify module IDs after rebuilding. The main gene-ID analysis uses separate time-matched contrasts.

## Availability

This code archive excludes the workbook, external resources, saved objects and artwork. No public data accession or archived network version was verified for this release.
