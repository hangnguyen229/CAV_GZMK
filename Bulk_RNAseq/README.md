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

