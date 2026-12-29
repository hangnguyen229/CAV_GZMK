# Cardiac allograft scRNA-seq | Immune cell integration and annotation
# Run after scRNAseq_integration_annotation.R in the same R session.

library(Seurat)
library(dplyr)
library(stringr)


out <- file.path(data_dir, "Manuscript_panels")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 1. Select immune clusters from the integrated allograft object ------------

Idents(combine) <- "seurat_clusters"

cd45all <- subset(combine, idents = c(0, 1, 2, 3, 5, 7, 8, 9, 11))

# Collapse total and CD45 libraries to the same explant for donor-level analysis.
cd45all$caseID_clean <- str_extract(cd45all$caseID, "(?<=\\().+?(?=\\))") %>%
  str_extract("^\\d+")
cd45all$caseID_clean <- paste0("CAV", cd45all$caseID_clean)
cd45all$caseID <- cd45all$caseID_clean
cd45all$ExplantID <- dplyr::recode(
  cd45all$caseID,
  "CAV113" = "Explant 1",
  "CAV115" = "Explant 2",
  "CAV118" = "Explant 3",
  "CAV119" = "Explant 4",
  "CAV124" = "Explant 5"
)
stopifnot(all(cd45all$ExplantID %in% paste("Explant", 1:5)))

# 2. Integrate RNA layers by library using canonical correlation analysis ----

cd45all[["RNA"]] <- split(cd45all[["RNA"]], f = cd45all$group)

DefaultAssay(cd45all) <- "RNA"

cd45all <- NormalizeData(cd45all)
cd45all <- FindVariableFeatures(cd45all)

variable_features <- VariableFeatures(cd45all)
cd45all <- ScaleData(cd45all, features = variable_features)
cd45all <- RunPCA(cd45all, features = variable_features)

cd45all <- IntegrateLayers(
  object = cd45all,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE
)

cd45all <- FindNeighbors(cd45all, reduction = "integrated.cca", dims = 1:13)
cd45all <- FindClusters(cd45all, resolution = 0.5, cluster.name = "cca_clusters")
cd45all <- RunUMAP(cd45all, reduction = "integrated.cca", dims = 1:13, reduction.name = "umap.cca")
Idents(cd45all) <- "cca_clusters"

# 3. Annotation mapping


cd45all <- JoinLayers(cd45all)

new.cluster.ids <- c(
  "0"  = "CD8 T cells",
  "1"  = "CD4 T cells",
  "2"  = "Macrophages",
  "3"  = "NK cells",
  "4"  = "CD8 T cells",
  "5"  = "CD4 T cells",
  "6"  = "CD4 T cells",
  "7"  = "B cells/PCs",
  "8"  = "Monocytes",
  "9"  = "CD8 T cells",
  "10" = "NK cells",
  "11" = "DCs",
  "12" = "Cycling T cells"
)
if (!setequal(as.character(cd45all$cca_clusters), names(new.cluster.ids))) {
  stop("Retained CCA clusters differ from the annotation key. Check the cluster assignments.")
}

cell_type_levels <- c(
  "CD8 T cells", "CD4 T cells", "NK cells", "B cells/PCs",
  "Macrophages", "Monocytes", "DCs", "Cycling T cells"
)

cd45all$cell_type <- factor(
  unname(new.cluster.ids[as.character(cd45all$cca_clusters)]),
  levels = cell_type_levels
)
Idents(cd45all) <- "cell_type"

saveRDS(cd45all, file.path(data_dir, "cd45all.rds"))


DefaultAssay(cd45all) <- "RNA"
Idents(cd45all) <- "cell_type"
cd45all_cols <- c(
  "CD8 T cells" = "#edc948",
  "CD4 T cells" = "#4e79A7",
  "NK cells" = "#59a14f",
  "B cells/PCs" = "#e15759",
  "Macrophages" = "#f28e2b",
  "Monocytes" = "#76b7b2",
  "DCs" = "#b07aa1",
  "Cycling T cells" = "#ff9da7"
)

# Shared coordinates and per-cell normalized RNA expression
xy <- Embeddings(cd45all, "umap.cca")[colnames(cd45all), 1:2]
cells <- data.frame(explant = cd45all$ExplantID, cluster = cd45all$cca_clusters,
                    cell_type = cd45all$cell_type, UMAP1 = xy[,1], UMAP2 = xy[,2],
                    FetchData(cd45all, vars = c("GZMK", "GZMB"), layer = "data"))
write.csv(cells, file.path(out, "1BE_S1AC_cells.csv"), row.names = FALSE)
print(table(cells$cluster, cells$cell_type))

p <- DimPlot(cd45all, reduction = "umap.cca", cols = cd45all_cols,
             group.by = "cell_type", pt.size = 0.25) + coord_equal() + theme_void()
ggsave(file.path(out, "1B.pdf"), p, width = 7, height = 4)
counts <- cells %>% count(explant, cell_type, name = "cells") %>%
  group_by(explant) %>% mutate(total = sum(cells), fraction = cells / total) %>% ungroup()
write.csv(counts, file.path(out, "1C.csv"), row.names = FALSE)
# The sixth bar is the unweighted mean of the five explant proportions.
average <- counts %>% group_by(cell_type) %>%
  summarise(fraction = mean(fraction), .groups = "drop") %>% mutate(explant = "Average")
write.csv(average, file.path(out, "1C_average.csv"), row.names = FALSE)
bars <- bind_rows(counts, average) %>%
  mutate(explant = factor(explant, levels = c(paste("Explant", 1:5), "Average")),
         cell_type = factor(cell_type, levels = names(cd45all_cols)))
p <- ggplot(bars, aes(explant, fraction, fill = cell_type)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) + scale_fill_manual(values = cd45all_cols) +
  scale_y_continuous(labels = scales::percent) + theme_classic() +
  labs(x = NULL, y = "Fraction of immune cells", fill = NULL)
ggsave(file.path(out, "1C.pdf"), p, width = 7, height = 4)

p <- FeaturePlot(cd45all, features = c("GZMK", "GZMB"), reduction = "umap.cca",
                 pt.size = 0.25) & coord_equal() & theme_void() &
  scale_colour_gradient(low = "grey90", high = "red", limits = c(0, 5), oob = scales::squish)
ggsave(file.path(out, "1E.pdf"), p, width = 9, height = 4)

# Figure 1F pools cells across explants. Each ring has its own denominator.
tnk <- cells %>% filter(cell_type %in% c("CD8 T cells", "CD4 T cells", "NK cells"))
# The left ring uses all three lineages as its denominator.
overview <- tnk %>% mutate(segment = if_else(GZMK > 0, as.character(cell_type), "GZMK- cells")) %>%
  count(segment, name = "cells") %>% mutate(total = sum(cells), fraction = cells / total)
rings <- tnk %>%
  mutate(status = case_when(
    GZMK > 0 & GZMB > 0 ~ "GZMK+ GZMB+",
    GZMK > 0 ~ "GZMK+ GZMB-",
    GZMB > 0 ~ "GZMK- GZMB+",
    TRUE ~ "GZMK- GZMB-"
  )) %>% count(status, cell_type, name = "cells") %>%
  group_by(status) %>% mutate(total = sum(cells), fraction = cells / total) %>% ungroup()
write.csv(overview, file.path(out, "1F_RDS_check.csv"), row.names = FALSE)
write.csv(rings, file.path(out, "1F.csv"), row.names = FALSE)
# Published layout uses percentages transcribed from Extended data.xlsx, Fig 1F.
# The underlying 44% calculation is unresolved. Keep the RNA-based check separate.
reported <- data.frame(segment = c("CD4 T cells", "CD8 T cells", "NK cells", "GZMK- cells"),
                       fraction = c(0.0491, 0.2260, 0.1649, 0.5600))
write.csv(reported, file.path(out, "1F_reported.csv"), row.names = FALSE)
left <- ggplot(reported, aes(2, fraction, fill = segment)) + geom_col(width = 1) +
  coord_polar(theta = "y") + xlim(0.35, 2.55) + theme_void() +
  scale_fill_manual(values = c(cd45all_cols, "GZMK- cells" = "grey80")) +
  labs(title = "GZMK+ cells among T and NK cells", fill = NULL) +
  theme(legend.position = "bottom", plot.title = element_text(size = 11))
right <- ggplot(rings, aes(2, fraction, fill = cell_type)) + geom_col(width = 1) +
  coord_polar(theta = "y") + xlim(0.35, 2.55) + facet_wrap(~status, nrow = 2) +
  scale_fill_manual(values = cd45all_cols) + theme_void() + NoLegend()
ggsave(file.path(out, "1F.pdf"), left + right, width = 10, height = 5)

p <- DimPlot(cd45all, reduction = "umap.cca", group.by = "cca_clusters",
             label = TRUE, pt.size = 0.25) + NoLegend() + theme_void() + coord_equal()
ggsave(file.path(out, "S1A.pdf"), p, width = 5, height = 4)
features <- list(
  "T cell" = c("CD4", "CD8A", "CD8B", "CD3D", "CD3E", "CD3G"),
  "NK cell" = c("NCAM1", "FCGR3A", "NCR1"),
  "B cell/PC" = c("CD19", "MS4A1", "MZB1"),
  "Macrophage" = c("CD68", "MSR1", "MRC1"),
  "Monocyte" = c("FCN1", "LYZ", "S100A9"),
  "DC" = c("CLEC9A", "ITGAX", "CD1C"),
  "Cycling T cells" = c("MKI67", "PCLAF")
)

marker_genes <- unname(unlist(features))
p <- DotPlot(cd45all, features = marker_genes, cols = c("lightblue", "red")) +
  RotatedAxis() + labs(x = NULL, y = NULL)
write.csv(p$data, file.path(out, "S1B.csv"), row.names = FALSE)
ggsave(file.path(out, "S1B.pdf"), p, width = 11, height = 4)
p <- DimPlot(cd45all, reduction = "umap.cca", split.by = "ExplantID",
             cols = cd45all_cols, pt.size = 0.25, ncol = 5) + theme_void() + coord_equal()
ggsave(file.path(out, "S1C.pdf"), p, width = 15, height = 4)

# Figure 1D. Compare each annotation to all other cells, then retain the
# highest log2 fold changes among scaled genes, including ties at rank ten.
cd45all.markers <- FindAllMarkers(cd45all, only.pos = TRUE, min.pct = 0.3)

selected.celltypes <- c("CD8 T cells", "CD4 T cells", "NK cells")
scaled.genes <- rownames(LayerData(cd45all, assay = "RNA", layer = "scale.data"))

# Retain ties at the tenth highest average log2 fold change.
top10.markers <- cd45all.markers %>%
  dplyr::filter(
    cluster %in% selected.celltypes &
      gene %in% scaled.genes
  ) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()
top10.genes <- unique(top10.markers$gene)

avg.exp <- AverageExpression(
  cd45all, group.by = "cell_type", assays = "RNA", layer = "data"
)$RNA

# Standardize each gene across the three population means.
mat <- as.matrix(avg.exp[top10.genes, selected.celltypes, drop = FALSE])
mat.z <- t(scale(t(mat)))
annotation_col <- data.frame(
  CellType = factor(selected.celltypes, levels = selected.celltypes),
  row.names = selected.celltypes
)
ann_colors <- list(CellType = cd45all_cols[selected.celltypes])

marker_heatmap <- pheatmap::pheatmap(
  mat.z,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  fontsize_row = 8,
  fontsize_col = 10,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  border_color = "grey10",
  show_colnames = FALSE
)
ggsave(file.path(out, "1D.pdf"), marker_heatmap$gtable, width = 6, height = 6)
write.csv(top10.markers, file.path(out, "1D_markers.csv"), row.names = FALSE)
write.csv(data.frame(gene = rownames(mat.z), mat.z, check.names = FALSE),
          file.path(out, "1D_zscores.csv"), row.names = FALSE)
