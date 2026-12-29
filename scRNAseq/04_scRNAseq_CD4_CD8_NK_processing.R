# Cardiac allograft scRNA-seq | CD4 T, CD8 T and NK cell processing
# Run after scRNAseq_CD45_processing.R with cd45all and data_dir in memory.
# Existing cd4.rds, cd8.rds and NK.rds files in data_dir are replaced.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# 1. Select cells from the annotated immune compartment ---------------------

DefaultAssay(cd45all) <- "RNA"
Idents(cd45all) <- "cell_type"

# Use the retained T-cell annotations, including cycling T cells.
Tcell.cleanup <- subset(
  cd45all, idents = c("CD4 T cells", "CD8 T cells", "Cycling T cells")
)
Tcell.cleanup <- subset(Tcell.cleanup, subset = CD3E > 0)

# The CD4 group is defined by exclusion. CD4 detection is not required.
cd8 <- subset(Tcell.cleanup, subset = CD8A > 0 | CD8B > 0)
cd4 <- subset(Tcell.cleanup, subset = CD8A > 0 | CD8B > 0, invert = TRUE)

NK <- subset(cd45all, idents = "NK cells")
NK <- subset(NK, subset = CD3G == 0 & CD3D == 0)

# Exclude these genes from the features used for scaling and PCA.
stress_list <- c(
  "MALAT1", "HSPA1B", "HSP90AA1", "DNAJB1", "JUNB", "FOS", "FOSB", "EGR1",
  "ATF3", "GADD45B", "IER2", "ZFP36", "RHOB", "NR4A1", "UBC"
)

# Each block removes TCR genes matching the original pattern and integrates
# RNA layers by case. Annotation keys assume the original cluster numbering.

# 2. CD4 T cells ------------------------------------------------------------

cd4 <- JoinLayers(cd4)
cd4[["RNA"]] <- split(cd4[["RNA"]], f = cd4$caseID)
cd4 <- cd4[!grepl("^TR[ABDG][VJC]", rownames(cd4)), ]

cd4 <- NormalizeData(cd4)
cd4 <- FindVariableFeatures(cd4)
features <- setdiff(VariableFeatures(cd4), stress_list)
cd4 <- ScaleData(cd4, features = features)
cd4 <- RunPCA(cd4, features = features)

cd4 <- IntegrateLayers(
  object = cd4,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE
)

cd4 <- FindNeighbors(cd4, reduction = "integrated.cca", dims = 1:18)
cd4 <- FindClusters(cd4, resolution = 0.5, cluster.name = "cca_clusters")
cd4 <- RunUMAP(
  cd4, reduction = "integrated.cca", dims = 1:18, reduction.name = "umap.cca"
)
cd4 <- JoinLayers(cd4)

cd4_labels <- c(
  "0" = "CD4 TEM",
  "1" = "CD4 PEX",
  "2" = "TFH",
  "3" = "CD4 Naive",
  "4" = "CD4 CTL",
  "5" = "TREG",
  "6" = "CYCLING"
)

if (!setequal(as.character(cd4$cca_clusters), names(cd4_labels))) {
  stop("CD4 T cells have unexpected cluster IDs. Review the annotation key.")
}

cd4$celltype <- factor(
  unname(cd4_labels[as.character(cd4$cca_clusters)]),
  levels = c(
    "CD4 Naive", "CD4 TEM", "CD4 CTL", "TFH", "TREG", "CD4 PEX", "CYCLING"
  )
)
Idents(cd4) <- "celltype"

saveRDS(cd4, file.path(data_dir, "cd4.rds"))

# 3. CD8 T cells ------------------------------------------------------------

cd8 <- JoinLayers(cd8)
cd8[["RNA"]] <- split(cd8[["RNA"]], f = cd8$caseID)
cd8 <- cd8[!grepl("^TR[ABDG][VJC]", rownames(cd8)), ]

cd8 <- NormalizeData(cd8)
cd8 <- FindVariableFeatures(cd8)
features <- setdiff(VariableFeatures(cd8), stress_list)
cd8 <- ScaleData(cd8, features = features)
cd8 <- RunPCA(cd8, features = features)

cd8 <- IntegrateLayers(
  object = cd8,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE
)

cd8 <- FindNeighbors(cd8, reduction = "integrated.cca", dims = 1:15)
cd8 <- FindClusters(cd8, resolution = 0.5, cluster.name = "cca_clusters")
cd8 <- RunUMAP(
  cd8, reduction = "integrated.cca", dims = 1:15, reduction.name = "umap.cca"
)
cd8 <- JoinLayers(cd8)

cd8_labels <- c(
  "0" = "CD8 TEM",
  "1" = "CD8 late-TEM",
  "2" = "CD8 TEMRA",
  "3" = "CD8 Naive",
  "4" = "CD8 TEX",
  "5" = "CD8 Naive",
  "6" = "CD8 Tc17",
  "7" = "CD8 late-TEM",
  "8" = "CD8 TEX"
)

if (!setequal(as.character(cd8$cca_clusters), names(cd8_labels))) {
  stop("CD8 T cells have unexpected cluster IDs. Review the annotation key.")
}

cd8$celltype <- factor(
  unname(cd8_labels[as.character(cd8$cca_clusters)]),
  levels = c(
    "CD8 Naive", "CD8 TEM", "CD8 late-TEM", "CD8 TEMRA", "CD8 TEX", "CD8 Tc17"
  )
)
Idents(cd8) <- "celltype"

saveRDS(cd8, file.path(data_dir, "cd8.rds"))

# 4. NK cells ------------------------------------------------------------

NK <- JoinLayers(NK)
NK[["RNA"]] <- split(NK[["RNA"]], f = NK$caseID)
NK <- NK[!grepl("^TR[ABDG][VJC]", rownames(NK)), ]

NK <- NormalizeData(NK)
NK <- FindVariableFeatures(NK)
features <- setdiff(VariableFeatures(NK), stress_list)
NK <- ScaleData(NK, features = features)
NK <- RunPCA(NK, features = features)

NK <- IntegrateLayers(
  object = NK,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  k.weight = 50,
  verbose = FALSE
)

NK <- FindNeighbors(NK, reduction = "integrated.cca", dims = 1:5)
NK <- FindClusters(NK, resolution = 0.2, cluster.name = "cca_clusters")
NK <- RunUMAP(
  NK, reduction = "integrated.cca", dims = 1:5, reduction.name = "umap.cca"
)
NK <- JoinLayers(NK)

NK_labels <- c(
  "0" = "CD56lo CD16hi",
  "1" = "CD56hi CD16lo",
  "2" = "Intermediate"
)

if (!setequal(as.character(NK$cca_clusters), names(NK_labels))) {
  stop("NK cells have unexpected cluster IDs. Review the annotation key.")
}

NK$celltype <- factor(
  unname(NK_labels[as.character(NK$cca_clusters)]),
  levels = c(
    "CD56lo CD16hi", "Intermediate", "CD56hi CD16lo"
  )
)
Idents(NK) <- "celltype"

saveRDS(NK, file.path(data_dir, "NK.rds"))


cases <- c("CAV113", "CAV115", "CAV118", "CAV119", "CAV124")
markers <- list(
  cd4 = c("SELL", "CCR7", "GPR183", "CD44", "GNLY", "PRF1", "CD200", "CXCL13",
          "BCL6", "CTLA4", "FOXP3", "CD83", "TOB1", "NR4A1", "MKI67"),
  cd8 = c("SELL", "CCR7", "GZMK", "GZMB", "GNLY", "PRF1", "TBX21", "KLRG1",
          "PDCD1", "TOX", "LAG3", "CTLA4", "CCR6", "RORC"),
  NK = c("NCAM1", "CCL3", "FCGR3A", "IL7R")
)
panels <- c(cd4 = "S1D", cd8 = "S1E", NK = "S1F")

for (lineage in names(markers)) {
  obj <- readRDS(file.path(data_dir, paste0(lineage, ".rds")))
  DefaultAssay(obj) <- "RNA"
  # The archived CD8 object calls clusters 1 and 7 TPEX; the manuscript uses late-TEM.
  if (lineage == "cd8") {
    obj$celltype <- factor(sub("CD8 TPEX", "CD8 late-TEM", as.character(obj$celltype)),
                           levels = c("CD8 Naive", "CD8 TEM", "CD8 late-TEM",
                                      "CD8 TEMRA", "CD8 TEX", "CD8 Tc17"))
  }
  Idents(obj) <- "celltype"
  print(table(obj$cca_clusters, obj$celltype))
  print(table(obj$caseID))
  stopifnot(setequal(as.character(obj$caseID), cases), !anyNA(obj$celltype))
  panel <- unname(panels[lineage])
  palette <- setNames(switch(lineage,
                             cd4 = c("#6388b4", "#ffae34", "#ef6f6a", "#8cc2ca", "#55ad89", "#c3bc3f", "#bb7693"),
                             cd8 = c("#b66353", "#31a1b3", "#f47942", "#bfbb60", "#849db1", "#638b66"),
                             NK = c("#997900", "#E27C00", "#1C795F")), levels(Idents(obj)))
  
  # Export coordinates and normalized expression without cell barcodes.
  xy <- Embeddings(obj, "umap.cca")[colnames(obj), 1:2]
  df <- data.frame(caseID = obj$caseID, subtype = Idents(obj),
                   UMAP1 = xy[, 1], UMAP2 = xy[, 2],
                   FetchData(obj, vars = c("GZMK", "GZMB"), layer = "data"))
  write.csv(df, file.path(out, paste0("1GH_", lineage, ".csv")), row.names = FALSE)
  p <- DimPlot(obj, reduction = "umap.cca", cols = palette, pt.size = 0.4) +
    coord_equal() + theme_void() + ggtitle(lineage)
  ggsave(file.path(out, paste0("1G_", lineage, ".pdf")), p, width = 6, height = 4)
  q <- FeaturePlot(obj, features = c("GZMK", "GZMB"), reduction = "umap.cca",
                   order = TRUE, pt.size = 0.4) &
    scale_colour_gradient(low = "grey90", high = "red", limits = c(0, 5),
                          oob = scales::squish) & coord_equal() & theme_void()
  ggsave(file.path(out, paste0("1H_", lineage, ".pdf")), q, width = 8, height = 4)
  
  # Each denominator is the number of cells of this lineage in one explant.
  counts <- df %>% count(caseID, subtype, name = "cells") %>%
    complete(caseID, subtype, fill = list(cells = 0L)) %>%
    group_by(caseID) %>% mutate(total = sum(cells), fraction = cells / total) %>%
    ungroup()
  write.csv(counts, file.path(out, paste0(panel, "_proportions.csv")), row.names = FALSE)
  bars <- ggplot(counts, aes(caseID, fraction, fill = subtype)) +
    geom_col(width = 0.75, position = position_stack(reverse = TRUE)) + scale_fill_manual(values = palette) +
    scale_x_discrete(labels = setNames(paste("Explant", 1:5), cases)) +
    scale_y_continuous(labels = scales::percent) + theme_classic() +
    labs(x = NULL, y = "Fraction within lineage", fill = NULL) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  dots <- DotPlot(obj, features = markers[[lineage]], cols = c("lightblue", "red")) +
    scale_y_discrete(limits = rev(levels(Idents(obj)))) + RotatedAxis() + labs(x = NULL, y = NULL)
  write.csv(dots$data, file.path(out, paste0(panel, "_markers.csv")), row.names = FALSE)
  ggsave(file.path(out, paste0(panel, ".pdf")), dots + bars +
           plot_layout(widths = c(2, 1)), width = 14, height = 4.2)
}



