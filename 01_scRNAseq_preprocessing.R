# Single-cell RNA sequencing of cardiac allografts
# Per-library preprocessing and quality control
#
# Run from the directory containing the Cell Ranger output folders.


library(SoupX)
library(Seurat)
library(dplyr)
library(patchwork)

data_dir <- "."
cluster_file <- "analysis/clustering/kmeans_10_clusters/clusters.csv"

# EZ04 | CAV115_total ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ04")
ez04_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez04_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez04_sc <- SoupChannel(ez04_raw, ez04_filtered, calcSoupProfile = FALSE)
ez04_sc <- estimateSoup(ez04_sc)
ez04_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez04_sc <- setClusters(
  ez04_sc,
  setNames(ez04_metadata$Cluster, rownames(ez04_metadata))
)
ez04_sc <- autoEstCont(ez04_sc)
ez04_out <- adjustCounts(ez04_sc)

ez04 <- CreateSeuratObject(counts = ez04_out, project = "ez04", min.cells = 5)
ez04$group <- "EZ04"
ez04$caseID <- "CAV115_total"

# Inspect library complexity and mitochondrial transcript fraction.
ez04[["percent.MT"]] <- PercentageFeatureSet(ez04, pattern = "^MT-")
VlnPlot(ez04, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez04, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez04, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez04 <- subset(
  ez04,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez04, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez04, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez04, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez04 <- NormalizeData(ez04) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez04)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez04 <- ez04 %>%
  RunUMAP(dims = 1:12) %>%
  FindNeighbors(dims = 1:12) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez04)
FeaturePlot(
  ez04,
  c("CD19", "CD4", "CD8A", "XCL2", "IGKC", "CD163", "MKI67"),
  label = TRUE
)

saveRDS(ez04, file.path(sample_dir, "ez04.rds"))

# EZ05 | CAV115_CD45 ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ05")
ez05_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez05_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez05_sc <- SoupChannel(ez05_raw, ez05_filtered, calcSoupProfile = FALSE)
ez05_sc <- estimateSoup(ez05_sc)
ez05_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez05_sc <- setClusters(
  ez05_sc,
  setNames(ez05_metadata$Cluster, rownames(ez05_metadata))
)
ez05_sc <- autoEstCont(ez05_sc)
ez05_out <- adjustCounts(ez05_sc)

ez05 <- CreateSeuratObject(counts = ez05_out, project = "ez05", min.cells = 5)
ez05$group <- "ez05"
ez05$caseID <- "CAV115_CD45"

# Inspect library complexity and mitochondrial transcript fraction.
ez05[["percent.MT"]] <- PercentageFeatureSet(ez05, pattern = "^MT-")
VlnPlot(ez05, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez05, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez05, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez05 <- subset(
  ez05,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez05, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez05, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez05, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez05 <- NormalizeData(ez05) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez05)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez05 <- ez05 %>%
  RunUMAP(dims = 1:12) %>%
  FindNeighbors(dims = 1:12) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez05)
FeaturePlot(
  ez05,
  c("CD19", "CD4", "CD8A", "XCL2", "IGKC", "CD163"),
  label = TRUE
)

saveRDS(ez05, file.path(sample_dir, "ez05.rds"))

# EZ06 | CAV118_total ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ06")
ez06_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez06_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez06_sc <- SoupChannel(ez06_raw, ez06_filtered, calcSoupProfile = FALSE)
ez06_sc <- estimateSoup(ez06_sc)
ez06_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez06_sc <- setClusters(
  ez06_sc,
  setNames(ez06_metadata$Cluster, rownames(ez06_metadata))
)
ez06_sc <- autoEstCont(ez06_sc)
ez06_out <- adjustCounts(ez06_sc)

ez06 <- CreateSeuratObject(counts = ez06_out, project = "ez06", min.cells = 5)
ez06$group <- "ez06"
ez06$caseID <- "CAV118_total"

# Inspect library complexity and mitochondrial transcript fraction.
ez06[["percent.MT"]] <- PercentageFeatureSet(ez06, pattern = "^MT-")
VlnPlot(ez06, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez06, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez06, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez06 <- subset(
  ez06,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez06, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez06, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez06, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez06 <- NormalizeData(ez06) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez06)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez06 <- ez06 %>%
  RunUMAP(dims = 1:14) %>%
  FindNeighbors(dims = 1:14) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez06)
FeaturePlot(
  ez06,
  c("CD19", "CD4", "CD8A", "XCL2", "IGKC", "CD163"),
  label = TRUE
)

saveRDS(ez06, file.path(sample_dir, "ez06.rds"))

# EZ07 | CAV118_CD45 ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ07")
ez07_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez07_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez07_sc <- SoupChannel(ez07_raw, ez07_filtered, calcSoupProfile = FALSE)
ez07_sc <- estimateSoup(ez07_sc)
ez07_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez07_sc <- setClusters(
  ez07_sc,
  setNames(ez07_metadata$Cluster, rownames(ez07_metadata))
)
ez07_sc <- autoEstCont(ez07_sc)
ez07_out <- adjustCounts(ez07_sc)

ez07 <- CreateSeuratObject(counts = ez07_out, project = "ez07", min.cells = 5)
ez07$group <- "ez07"
ez07$caseID <- "CAV118_CD45"

# Inspect library complexity and mitochondrial transcript fraction.
ez07[["percent.MT"]] <- PercentageFeatureSet(ez07, pattern = "^MT-")
VlnPlot(ez07, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez07, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez07, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez07 <- subset(
  ez07,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez07, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez07, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez07, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez07 <- NormalizeData(ez07) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez07)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez07 <- ez07 %>%
  RunUMAP(dims = 1:15) %>%
  FindNeighbors(dims = 1:15) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez07)
FeaturePlot(
  ez07,
  c("IGHG1", "CD4", "CD8A", "XCL2", "IGKC", "CD163"),
  label = TRUE
)

saveRDS(ez07, file.path(sample_dir, "ez07.rds"))

# EZ08 | CAV119_total ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ08")
ez08_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez08_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez08_sc <- SoupChannel(ez08_raw, ez08_filtered, calcSoupProfile = FALSE)
ez08_sc <- estimateSoup(ez08_sc)
ez08_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez08_sc <- setClusters(
  ez08_sc,
  setNames(ez08_metadata$Cluster, rownames(ez08_metadata))
)
ez08_sc <- autoEstCont(ez08_sc)
ez08_out <- adjustCounts(ez08_sc)

ez08 <- CreateSeuratObject(counts = ez08_out, project = "ez08", min.cells = 5)
ez08$group <- "ez08"
ez08$caseID <- "CAV119_total"

# Inspect library complexity and mitochondrial transcript fraction.
ez08[["percent.MT"]] <- PercentageFeatureSet(ez08, pattern = "^MT-")
VlnPlot(ez08, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez08, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez08, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez08 <- subset(
  ez08,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez08, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez08, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez08, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez08 <- NormalizeData(ez08) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez08)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez08 <- ez08 %>%
  RunUMAP(dims = 1:8) %>%
  FindNeighbors(dims = 1:8) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez08)
FeaturePlot(
  ez08,
  c("CD19", "CD4", "CD8A", "XCL2", "IGKC", "CD163"),
  label = TRUE
)

saveRDS(ez08, file.path(sample_dir, "ez08.rds"))

# EZ09 | CAV119_CD45 ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ09")
ez09_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez09_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez09_sc <- SoupChannel(ez09_raw, ez09_filtered, calcSoupProfile = FALSE)
ez09_sc <- estimateSoup(ez09_sc)
ez09_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez09_sc <- setClusters(
  ez09_sc,
  setNames(ez09_metadata$Cluster, rownames(ez09_metadata))
)
ez09_sc <- autoEstCont(ez09_sc)
ez09_out <- adjustCounts(ez09_sc)

ez09 <- CreateSeuratObject(counts = ez09_out, project = "ez09", min.cells = 5)
ez09$group <- "ez09"
ez09$caseID <- "CAV119_CD45"

# Inspect library complexity and mitochondrial transcript fraction.
ez09[["percent.MT"]] <- PercentageFeatureSet(ez09, pattern = "^MT-")
VlnPlot(ez09, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez09, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez09, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez09 <- subset(
  ez09,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez09, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez09, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez09, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez09 <- NormalizeData(ez09) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez09)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez09 <- ez09 %>%
  RunUMAP(dims = 1:8) %>%
  FindNeighbors(dims = 1:8) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez09)
FeaturePlot(
  ez09,
  c("PTPRC", "CD4", "CD8A", "XCL2", "IGKC", "CD163"),
  label = TRUE
)

# Identify positive markers for clusters 4–6 combined.
cluster4.markers <- FindMarkers(
  ez09, ident.1 = c(4, 5, 6), min.pct = 0.25, only.pos = TRUE
)

saveRDS(ez09, file.path(sample_dir, "ez09.rds"))

# EZ16 | CAV124_total ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ16")
ez16_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez16_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez16_sc <- SoupChannel(ez16_raw, ez16_filtered, calcSoupProfile = FALSE)
ez16_sc <- estimateSoup(ez16_sc)
ez16_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez16_sc <- setClusters(
  ez16_sc,
  setNames(ez16_metadata$Cluster, rownames(ez16_metadata))
)
ez16_sc <- autoEstCont(ez16_sc)
ez16_out <- adjustCounts(ez16_sc)

ez16 <- CreateSeuratObject(counts = ez16_out, project = "ez16", min.cells = 5)
ez16$group <- "ez16"
ez16$caseID <- "CAV124_total"

# Inspect library complexity and mitochondrial transcript fraction.
ez16[["percent.MT"]] <- PercentageFeatureSet(ez16, pattern = "^MT-")
VlnPlot(ez16, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez16, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez16, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez16 <- subset(
  ez16,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez16, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez16, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez16, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez16 <- NormalizeData(ez16) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez16)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez16 <- ez16 %>%
  RunUMAP(dims = 1:12) %>%
  FindNeighbors(dims = 1:12) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez16)
FeaturePlot(
  ez16,
  c("PTPRC", "CD4", "CD8A", "XCL2", "IGKC", "CD163"),
  label = TRUE
)

saveRDS(ez16, file.path(sample_dir, "ez16.rds"))

# EZ17 | CAV124_CD45 ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ17")
ez17_filtered <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
ez17_raw <- Read10X(data.dir = file.path(sample_dir, "raw_feature_bc_matrix"))

# Estimate ambient RNA contamination and adjust counts.
ez17_sc <- SoupChannel(ez17_raw, ez17_filtered, calcSoupProfile = FALSE)
ez17_sc <- estimateSoup(ez17_sc)
ez17_metadata <- read.csv(file = file.path(sample_dir, cluster_file))
ez17_sc <- setClusters(
  ez17_sc,
  setNames(ez17_metadata$Cluster, rownames(ez17_metadata))
)
ez17_sc <- autoEstCont(ez17_sc)
ez17_out <- adjustCounts(ez17_sc)

ez17 <- CreateSeuratObject(counts = ez17_out, project = "ez17", min.cells = 5)
ez17$group <- "ez17"
ez17$caseID <- "CAV124_CD45"

# Inspect library complexity and mitochondrial transcript fraction.
ez17[["percent.MT"]] <- PercentageFeatureSet(ez17, pattern = "^MT-")
VlnPlot(ez17, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez17, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez17, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez17 <- subset(
  ez17,
  subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez17, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez17, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez17, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez17 <- NormalizeData(ez17) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez17)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez17 <- ez17 %>%
  RunUMAP(dims = 1:15) %>%
  FindNeighbors(dims = 1:15) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez17)
FeaturePlot(
  ez17,
  c("CD19", "CD4", "CD8A", "XCL2", "IGHG1", "CD163"),
  label = TRUE
)

saveRDS(ez17, file.path(sample_dir, "ez17.rds"))

# EZ02 | CAV113_CD45 ----------------------------------------------------------

sample_dir <- file.path(data_dir, "EZ02b")
EZ02data <- Read10X(data.dir = file.path(sample_dir, "filtered_feature_bc_matrix"))
EZ02data <- EZ02data$`Gene Expression`

ez02 <- CreateSeuratObject(
  counts = EZ02data, project = "ez02", min.cells = 3, min.features = 50
)
ez02$group <- "ez02"
ez02$caseID <- "CAV113_CD45"

# Inspect library complexity and mitochondrial transcript fraction.
ez02[["percent.MT"]] <- PercentageFeatureSet(ez02, pattern = "^MT-")
VlnPlot(ez02, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez02, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez02, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ez02 <- subset(
  ez02,
  subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.MT < 10
)

# Repeat quality control after filtering.
VlnPlot(ez02, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3)
plot1 <- FeatureScatter(ez02, feature1 = "nFeature_RNA", feature2 = "percent.MT")
plot2 <- FeatureScatter(ez02, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize expression and perform principal component analysis.
ez02 <- NormalizeData(ez02) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)
ElbowPlot(ez02)

# Compute UMAP coordinates and cluster cells using the selected PCs.
ez02 <- ez02 %>%
  RunUMAP(dims = 1:12) %>%
  FindNeighbors(dims = 1:12) %>%
  FindClusters(resolution = 0.5)

DimPlot(ez02)
FeaturePlot(
  ez02,
  c("CD19", "CD4", "CD8A", "XCL2", "IGHG1", "CD163"),
  label = TRUE
)

saveRDS(ez02, file.path(sample_dir, "ez02.rds"))



