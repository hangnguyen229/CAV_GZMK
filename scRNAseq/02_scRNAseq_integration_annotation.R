# Cardiac allograft scRNA-seq | Integration and cell type annotation
# Run after scRNAseq_preprocessing.R in the same R session.

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(patchwork)
library(viridis)
library(SingleR)
library(celldex)
library(HGNChelper)
library(openxlsx)

# 1. Merge the nine libraries and integrate with Harmony ---------------------

combine <- merge(
  x = ez02,
  y = c(ez04, ez05, ez06, ez07, ez08, ez09, ez16, ez17),
  add.cell.ids = c(
    "ez02", "ez04", "ez05", "ez06", "ez07", "ez08", "ez09", "ez16", "ez17"
  )
)

combine <- NormalizeData(combine) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)

combine <- IntegrateLayers(
  object = combine,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  verbose = FALSE
)

ElbowPlot(combine, ndims = 50)

combine <- combine %>%
  RunUMAP(reduction = "harmony", dims = 1:22) %>%
  FindNeighbors(reduction = "harmony", dims = 1:22) %>%
  FindClusters(resolution = 0.5)

DimPlot(combine, label = TRUE) & coord_fixed()
DimPlot(combine, group.by = "orig.ident") & coord_fixed()
DimPlot(combine, group.by = "caseID") & coord_fixed()
DimPlot(combine, split.by = "orig.ident", label = FALSE) & coord_fixed()
FeaturePlot(combine, "PTPRC", split.by = "orig.ident")

# 2. Identify positive markers for each cluster -----------------------------

combine <- JoinLayers(combine)
Idents(combine) <- "seurat_clusters"

all_marker <- FindAllMarkers(combine, min.pct = 0.25, only.pos = TRUE)
cluster0 <- FindMarkers(combine, ident.1 = 0, min.pct = 0.25, only.pos = TRUE)

# Retain up to five genes per cluster in the order returned by FindAllMarkers.
top5 <- all_marker %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup()

DoHeatmap(combine, features = top5$gene) + scale_fill_viridis()
FeaturePlot(combine, c("CXCL8", "TNF", "SOCS3", "TNFAIP3"))

# 3. Annotate individual cells with the Human Primary Cell Atlas ------------

combiner <- as.SingleCellExperiment(combine)
ref.combine <- HumanPrimaryCellAtlasData()
pred.combiner <- SingleR(
  test = combiner,
  ref = ref.combine,
  assay.type.test = 1,
  labels = ref.combine$label.main
)

combine[["SingleR.labels2"]] <- pred.combiner$labels
DimPlot(combine, reduction = "umap", group.by = "SingleR.labels2", label = TRUE)

# 4. Score clusters with ScType immune cell markers -------------------------

sctype_url <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master"
source(paste0(sctype_url, "/R/gene_sets_prepare.R"))
source(paste0(sctype_url, "/R/sctype_score_.R"))

db_ <- paste0(sctype_url, "/ScTypeDB_full.xlsx")
tissue <- "Immune system"
gs_list <- gene_sets_prepare(db_, tissue)

scRNAseqData_scaled <- as.matrix(
  LayerData(combine, assay = "RNA", layer = "scale.data")
)

es.max <- sctype_score(
  scRNAseqData = scRNAseqData_scaled,
  scaled = TRUE,
  gs = gs_list$gs_positive,
  gs2 = gs_list$gs_negative
)

# Sum scores across cells and retain the ten highest scores per cluster.
clusters <- unique(combine$seurat_clusters)
cluster_results <- do.call(rbind, lapply(clusters, function(cl) {
  cells <- colnames(combine)[combine$seurat_clusters == cl]
  scores <- sort(rowSums(es.max[, cells, drop = FALSE]), decreasing = TRUE)

  head(data.frame(
    cluster = cl,
    type = names(scores),
    scores = scores,
    ncells = length(cells)
  ), 10)
}))

# Keep the first label in a tie. Flag scores below one quarter of cluster size.
sctype_scores <- cluster_results %>%
  group_by(cluster) %>%
  slice_max(scores, n = 1, with_ties = FALSE) %>%
  ungroup()

sctype_scores$type[sctype_scores$scores < sctype_scores$ncells / 4] <- "Unknown"
print(sctype_scores[, 1:3])

combine$sctype_classification <- sctype_scores$type[
  match(combine$seurat_clusters, sctype_scores$cluster)
]

DimPlot(
  combine, reduction = "umap", group.by = "sctype_classification",
  label = TRUE, repel = TRUE
)

# 5. Review lineage markers and quality metrics -----------------------------

FeaturePlot(combine, c("CD19", "MS4A1", "MZB1", "SDC1"), label = TRUE) &
  coord_fixed()
FeaturePlot(combine, c("CD4", "CD8A", "CD3E"), label = TRUE) &
  coord_fixed()
FeaturePlot(combine, c("KLRG1", "KLRK1", "NCR3", "CD1D"), label = TRUE) &
  coord_fixed()
FeaturePlot(combine, c("C1QA", "S100A9", "ACTA2", "VCAM1"), label = TRUE) &
  coord_fixed()
FeaturePlot(combine, c("nFeature_RNA", "nCount_RNA", "percent.MT"), label = TRUE) &
  coord_fixed()
FeaturePlot(combine, "PTPRC", label = FALSE, split.by = "caseID")

# 6. Assign manual cell types for the original 16-cluster solution ----------

# Confirm marker expression before reusing these labels after reclustering.
new.cluster.ids <- c(
  "0"  = "T cell",
  "1"  = "T cell",
  "2"  = "T cell",
  "3"  = "Macrophages",
  "4"  = "Fibroblast",
  "5"  = "NK",
  "6"  = "Endothelial",
  "7"  = "T cell",
  "8"  = "B cell/PC",
  "9"  = "Neutrophils",
  "10" = "SMC",
  "11" = "Monocytes",
  "12" = "Endothelial",
  "13" = "Others",
  "14" = "SMC",
  "15" = "Cardiomyocytes"
)

stopifnot(setequal(levels(Idents(combine)), names(new.cluster.ids)))
combine <- RenameIdents(combine, new.cluster.ids)
combine$celltype <- Idents(combine)

p1 <- DimPlot(combine, reduction = "umap", label = TRUE, pt.size = 0.5) &
  NoLegend() & coord_fixed()

DimPlot(combine, reduction = "umap", label = FALSE, pt.size = 0.5)
DimPlot(
  combine, reduction = "umap", label = TRUE, pt.size = 0.5, split.by = "group"
) & NoLegend()

FeaturePlot(
  combine,
  c("MKI67", "IL6", "IFNG", "TGFB1", "GZMK", "GZMB",
    "PRF1", "IL21", "IL1B", "IL10", "IL15", "IL18"),
  label = FALSE
) & coord_fixed()

FeaturePlot(
  combine,
  c("CXCL8", "IL6", "C3AR1", "C5AR1", "ICAM1", "VCAM1", "SELE"),
  label = FALSE
) & coord_fixed()

# 7. Compare each selected cell type with all remaining cells ---------------

mac <- FindMarkers(combine, ident.1 = "Macrophages", min.pct = 0.25, only.pos = TRUE)
neu <- FindMarkers(combine, ident.1 = "Neutrophils", min.pct = 0.25, only.pos = TRUE)
NK <- FindMarkers(combine, ident.1 = "NK", min.pct = 0.25, only.pos = TRUE)
Fibro <- FindMarkers(combine, ident.1 = "Fibroblast", min.pct = 0.25, only.pos = TRUE)
SMC <- FindMarkers(combine, ident.1 = "SMC", min.pct = 0.25, only.pos = TRUE)
endo <- FindMarkers(combine, ident.1 = "Endothelial", min.pct = 0.25, only.pos = TRUE)
bcell <- FindMarkers(combine, ident.1 = "B cell/PC", min.pct = 0.25, only.pos = TRUE)

# 8. Label libraries and save the integrated object -------------------------

Idents(combine) <- "group"
DimPlot(combine, split.by = "group")

# Match library names independently of capitalization and factor order.
sample_labels <- c(
  EZ02 = "EZ02 (113_CD45)",
  EZ04 = "EZ04 (115_total)",
  EZ05 = "EZ05 (115_CD45)",
  EZ06 = "EZ06 (118_total)",
  EZ07 = "EZ07 (118_CD45)",
  EZ08 = "EZ08 (119_total)",
  EZ09 = "EZ09 (119_CD45)",
  EZ16 = "EZ16 (124_total)",
  EZ17 = "EZ17 (124_CD45)"
)

stopifnot(setequal(toupper(combine$group), names(sample_labels)))
combine$caseID <- factor(
  unname(sample_labels[toupper(combine$group)]),
  levels = unname(sample_labels)
)
Idents(combine) <- "caseID"

DimPlot(combine)
DimPlot(combine, split.by = "caseID")
p2 <- FeaturePlot(combine, "GZMK", label = TRUE) & coord_fixed()

saveRDS(combine, file.path(data_dir, "combine.rds"))
