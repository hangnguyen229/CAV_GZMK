# Input data and directory layout

All paths below are relative to the R working directory. The workflow starts from Cell Ranger outputs. FASTQ processing is outside the five R scripts. The sample manifest provides the directory names and library identifiers used by the code.

## 1. Gene expression matrices

For each directory in the input_directory column of [sample_metadata.csv](sample_metadata.csv), provide the following files.

| Relative path within each library | Required for | Format and purpose |
|---|---|---|
| filtered_feature_bc_matrix/ | All nine libraries | Cell Ranger feature-by-barcode matrix for called cells |
| raw_feature_bc_matrix/ | All except EZ02b | Unfiltered droplets for SoupX |
| analysis/clustering/kmeans_10_clusters/clusters.csv | All except EZ02b | Cell Ranger k-means assignments with Barcode and Cluster columns |

Each matrix directory contains matrix.mtx, barcodes.tsv and features.tsv, normally gzip-compressed. Preserve feature names and barcode suffixes. EZ02 uses the folder EZ02b. Its filtered input must return a Gene Expression entry when read with Seurat Read10X.

The working copy must use the paths in script 01. The following source folders had prefixed names during review. Copy or link each directory to the expected path in the working copy.

| Observed source directory | Path used by script 01 |
|---|---|
| EZ04/EZ04 filtered_feature_bc_matrix | EZ04/filtered_feature_bc_matrix |
| EZ06/EZ06 filtered_feature_bc_matrix | EZ06/filtered_feature_bc_matrix |
| EZ08/EZ08 filtered_feature_bc_matrix | EZ08/filtered_feature_bc_matrix |
| EZ16/EZ16 filtered_feature_bc_matrix | EZ16/filtered_feature_bc_matrix |

For the eight SoupX libraries, the archived CSV barcodes matched the filtered matrices in order. The current script uses CSV row names when supplying cluster assignments. Verify correspondence after any re-export or reordering.

For the eight corrected libraries, genes must occur in at least five cells. Retain cells with more than 300 and fewer than 5,000 detected features and less than 10% mitochondrial expression. EZ02 uses min.cells = 3 and min.features = 50 at object creation followed by more than 200 and fewer than 5,000 detected features and the same mitochondrial threshold.

## 2. Annotation references

- SingleR uses celldex::HumanPrimaryCellAtlasData() and label.main. The reference may need to be downloaded on first use.
- Script 02 sources R/gene_sets_prepare.R and R/sctype_score_.R and reads ScTypeDB_full.xlsx from the [ScType repository](https://github.com/IanevskiAleksandr/sc-type). It uses the Immune system gene sets. The script references the master branch. An exact historical commit was not available.
- Manual annotation keys in scripts 02–04 apply to the original cluster solutions. Confirm that corresponding cells and markers agree after a rerun.

## 3. T-cell receptor data

Script 05 reads cd8.rds from the input root. Its cell names must retain the lower-case library prefixes in the manifest, followed by an underscore and Cell Ranger barcode. The object requires a normalized RNA data layer containing GZMK and GZMB and the metadata fields caseID and celltype.

Supply the complete, unmodified Cell Ranger V(D)J filtered contig CSVs. Preserve the barcode, chain, gene assignments, CDR3 amino acid and nucleotide sequences, productive status and supporting read and UMI counts.

| Library | Path read by script 05 | Paired blood comparison |
|---|---|---|
| EZ05 | EZ05/EZ05-TCR/outs/filtered_contig_annotations.csv | CAV115 |
| EZ07 | EZ07/EZ07_TCR/filtered_contig_annotations.csv | CAV118 |
| EZ09 | EZ09/filtered_contig_annotations.csv | Excluded from paired analysis |
| EZ17 | EZ17/EZ17_TCR/filtered_contig_annotations.csv | CAV124 |

The blood input is CAV115_118_124_blood_08-16-2026_10-14-24_PM.tsv at the input root. It is a tab-delimited bulk TCR beta repertoire export. Script 05 extracts a CAV case code from sample_name and matches the graft nucleotide sequence against rearrangement. All three paired cases must have nonempty rearrangements.

The script creates and rereads CD8_Seurat_metadata_TCRseq_rebuilt.csv. The fields are cell_barcode, caseID, celltype, CTaa, CTnt, CTgene and GZMK_GZMB_Group. TCR fields encode alpha and beta portions separated by an underscore and multiple beta chains separated by semicolons. The rebuilt file contains cell-level receptor data and should be handled under the study's data-sharing arrangements.

## 4. Reading the manifest and version files

- library_id identifies the sequencing library. barcode_prefix is the prefix assigned at merge. initial_caseID is the label before integration. case_id is the recipient code used for downstream grouping.
- fig1_S1_explant and fig3A_S3_explant are separate figure labels. A blank TCR label means that the library does not contribute V(D)J records to the paired comparison. VDJ_used identifies contig inputs, including EZ09.
- library_PCs gives the number of dimensions used for the initial per-library UMAP and neighbors. archived_CD45_cells counts retained immune cells by barcode prefix in the final CD45 object, not Cell Ranger calls.
- Cell Ranger versions come from available library web summaries. Unverified means no matching version was confirmed. Not used means the library supplied no contigs to script 05. GEX and V(D)J versions may differ.
- In package_versions.csv, Direct indicates packages attached or explicitly called by the scripts. Environment records other namespaces and selected analysis dependencies. Optional marks additional algorithms checked locally. built_with_R is the R version used to build each package. See sessionInfo.txt for the running R version.
