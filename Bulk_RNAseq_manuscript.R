# GZMK stimulation of human vascular smooth muscle cells
# Figures 5A-D, 6A,D, S6A-D, S7A-C and S8A-B
# Start in a clean R session with the workbook and Hallmark GMT in the working directory.
coauthor_dir <- "GZMK from Miguel"
rebuild_modules <- FALSE  # TRUE reruns the coauthors' LRT and DEGreport analysis
rebuild_go <- FALSE       # TRUE recalculates GO with the installed annotation database
rebuild_network <- FALSE  # TRUE estimates GENIE3 weights for the S8B model

# VSMC time course | Gene-level counts and time-matched Wald tests
library(DESeq2)
library(readxl)
library(ggplot2)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
input_file <- "Expression_Profile.GRCh38.gene.xlsx"
times <- c(1, 3, 6, 12, 24, 48)
min_count <- 10
min_wells <- 3
# 1. Import and validate exact sample design.
dat <- as.data.frame(readxl::read_excel(input_file, sheet = 1))
stopifnot(all(c("Gene_ID", "Gene_Symbol") %in% names(dat)))
count_columns <- grep("_Read_Count$", names(dat), value = TRUE)
sample_ids <- sub("_Read_Count$", "", count_columns)
expected <- unlist(lapply(times, function(t) {
  c(paste0(t, "h_C_", 1:3), paste0(t, "h_GZMK_", 1:3))
}))
if (length(sample_ids) != 36L || anyDuplicated(sample_ids) || !setequal(sample_ids, expected)) {
  stop("Sample names do not match the expected 36-well design. Inspect column names.")
}
count_columns <- paste0(expected, "_Read_Count")
counts_all <- as.matrix(dat[, count_columns, drop = FALSE])
storage.mode(counts_all) <- "double"
if (any(!is.finite(counts_all)) || any(counts_all < 0) || any(counts_all != floor(counts_all))) {
  stop("Read_Count columns must contain finite, nonnegative integer counts. Do not round TPM/FPKM.")
}
if (max(counts_all) > .Machine$integer.max) stop("Counts exceed R integer range.")
gene_ids <- as.character(dat$Gene_ID)
if (anyNA(gene_ids) || any(gene_ids == "") || anyDuplicated(gene_ids)) stop("Invalid/duplicate gene IDs.")
storage.mode(counts_all) <- "integer"
rownames(counts_all) <- gene_ids
colnames(counts_all) <- expected
parts <- strsplit(expected, "_", fixed = TRUE)
meta <- data.frame(sample_id = expected,
                   time_h = as.numeric(sub("h", "", vapply(parts, `[`, "", 1))),
                   treatment = factor(vapply(parts, `[`, "", 2), levels = c("C", "GZMK")),
                   well = vapply(parts, `[`, "", 3), row.names = expected)
meta$time <- factor(meta$time_h, levels = times)
meta$group <- factor(paste0(meta$treatment, "_", meta$time_h, "h"),
                     levels = unlist(lapply(times, function(t) paste0(c("C_", "GZMK_"), t, "h"))))
# well labels are descriptive only; they do not define pairing.
annotation <- dat[, intersect(c("Gene_ID", "Gene_Symbol", "Description", "gene_biotype"), names(dat)), drop = FALSE]
annotation$Gene_ID <- gene_ids
annotate <- function(x) {
  x <- as.data.frame(x)
  cbind(annotation[match(rownames(x), annotation$Gene_ID), , drop = FALSE], x)
}
keep <- rowSums(counts_all >= min_count) >= min_wells
counts_filtered <- counts_all[keep, , drop = FALSE]
if (nrow(counts_filtered) < 2) stop("Too few genes remain after filtering.")
dds <- DESeqDataSetFromMatrix(countData = counts_filtered, colData = meta, design = ~ group)
dds <- DESeq(dds, minReplicatesForReplace = Inf) # flag count outliers; no automatic replacement
norm_counts <- counts(dds, normalized = TRUE)
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)

# Positive log2 fold changes indicate higher expression after GZMK treatment.
tables <- list()
for (t in times) {
  contrast <- c("group", paste0("GZMK_", t, "h"), paste0("C_", t, "h"))
  tab <- annotate(results(dds, contrast = contrast, alpha = 0.05))
  tab$time_h <- t
  tab$DE <- !is.na(tab$padj) & tab$padj < 0.05 & abs(tab$log2FoldChange) > 1
  tables[[as.character(t)]] <- tab
}
all_de <- do.call(rbind, tables)
write.csv(meta, "results/samples.csv", row.names = FALSE)
write.csv(all_de, "results/Wald_tests.csv", row.names = FALSE)
saveRDS(list(meta = meta, vsd = vsd, all_de = all_de, norm_counts = norm_counts,
             annotation = annotation), "results/main.rds")


# Figure 5A–B and Figure 6A,D | PCA, volcano plots and normalized counts
library(DESeq2)
library(ggplot2)
data <- readRDS("results/main.rds")
meta <- data$meta
vsd <- data$vsd
norm_counts <- data$norm_counts
annotation <- data$annotation
all_de <- data$all_de
times <- sort(unique(meta$time_h))
fdr_cutoff <- 0.05
panel_dir <- "results"
save_panel <- function(plot, name, width, height) {
  ggsave(file.path("figures", paste0(name, ".pdf")), plot,
         width = width, height = height, bg = "white")
}

# Figure 5A. Use the 500 most variable genes.
pc <- plotPCA(vsd, intgroup = c("treatment", "time"), returnData = TRUE)
pct <- round(100 * attr(pc, "percentVar"), 1)
write.csv(pc, "results/Fig5A_coordinates.csv", row.names = FALSE)
# Calculate centroids for each treatment and time point
pc$time_h <- as.numeric(as.character(pc$time))

centroids <- aggregate(
  cbind(PC1, PC2) ~ treatment + time_h, pc, mean
)

centroids <- centroids[
  order(centroids$treatment, centroids$time_h),
]

# Define time-point colors
time_colors <- setNames(
  c("#E41A1C", "#4DAF4A", "#377EB8",
    "#984EA3", "#FF7F00", "#A65628"),
  times
)

# PCA plot without ellipses or text labels
p_pca <- ggplot(pc, aes(PC1, PC2)) +
  geom_point(
    aes(color = time, shape = treatment),
    size = 2.7
  ) +
  scale_color_manual(
    values = time_colors,
    labels = paste(times, "h")
  ) +
  scale_shape_manual(
    values = c(C = 16, GZMK = 17),
    labels = c("Control", "GZMK")
  ) +
  labs(
    x = sprintf("PC1: %.1f%% variance", pct[1]),
    y = sprintf("PC2: %.1f%% variance", pct[2]),
    color = "Time",
    shape = "Treatment"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(face = "bold")
  )

# Save PCA plot
p_trajectory <- p_pca +
  geom_path(
    data = centroids,
    aes(group = treatment, linetype = treatment),
    linewidth = 0.5, color = "lightgrey"
  ) +
  geom_point(
    data = centroids,
    aes(shape = treatment),
    size = 2.6
  ) +
  scale_linetype_manual(
    values = c(C = "dashed", GZMK = "solid"),
    guide = "none"
  )

# Save PCA plot with trajectories
save_panel(
  p_trajectory,
  "Fig5A_PCA_centroid_trajectories", 8, 6
)

write.csv(centroids, file.path(panel_dir, "Fig5A_PCA_centroids.csv"), row.names = FALSE)

# Figure 5B. Original Wald log2FC and -log10 adjusted P, with shared axes.
# Reconstructed from the saved plot settings and the archived label table.
volcano <- all_de[is.finite(all_de$log2FoldChange) & is.finite(all_de$padj), ]
zero_floor <- min(volcano$padj[volcano$padj > 0])
volcano$y <- -log10(pmax(volcano$padj, zero_floor))
volcano$time_label <- factor(paste(volcano$time_h, "h"), levels = paste(times, "h"))
volcano$significant <- volcano$DE
# Use the label selections saved with the manuscript export. Recompute the
# position and significance of every displayed point from the current fit.
volcano_label_ids <- list(
  `1` = c("64332", "1326", "145694", "2633", "1959", "389792", "3397", "57561", "6615", "54541", "176", "3569"),
  `3` = c("5021", "389136", "51421", "11080", "122786", "3156", "57178", "170689", "6574", "4005", "176", "3569"),
  `6` = c("5021", "10979", "389136", "122786", "7791", "1545", "170689", "4005", "85379", "3725", "176", "3569"),
  `12` = c("5021", "10979", "9890", "60", "51232", "3725", "25937", "1545", "84858", "10234", "176", "3569"),
  `24` = c("800", "5021", "6876", "59", "3685", "6387", "694", "3725", "5737", "57326", "176", "3569"),
  `48` = c("800", "2273", "10398", "4637", "3685", "6387", "4144", "4681", "4313", "23452", "176", "3569")
)
label_keys <- unlist(lapply(names(volcano_label_ids), function(t) {
  paste(t, volcano_label_ids[[t]], sep = ":")
}), use.names = FALSE)
volcano_labels <- volcano[
  paste(volcano$time_h, volcano$Gene_ID, sep = ":") %in% label_keys &
    abs(volcano$log2FoldChange) <= 10 & volcano$y <= 150, ]
p_volcano <- ggplot(volcano, aes(log2FoldChange, y)) +
  geom_point(aes(color = significant), size = 0.45, alpha = 0.85) +
  ggrepel::geom_text_repel(data = volcano_labels, aes(label = Gene_Symbol), seed = 123,
                          size = 2.1, max.overlaps = Inf, min.segment.length = 0) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"), guide = "none") +
  facet_wrap(~ time_label, ncol = 3) + coord_cartesian(xlim = c(-10, 10), ylim = c(0, 150)) +
  labs(x = "Log2 fold change (GZMK/control)", y = "-log10 adjusted P value") +
  theme_bw() + theme(panel.grid = element_blank(), axis.title = element_text(face = "bold"))
save_panel(p_volcano, "Fig5B_volcano", 11, 5.4)
write.csv(volcano_labels, file.path(panel_dir, "Fig5B_labels.csv"), row.names = FALSE)

# Figure 6A/D. Individual normalized counts, treatment means and Wald/BH marks.
# When duplicate symbols occur, use the retained gene with the highest mean count.
for (gene in c("IL6", "ACAN")) {
  ids <- intersect(annotation$Gene_ID[which(annotation$Gene_Symbol == gene)], rownames(norm_counts))
  if (!length(ids)) stop("No retained gene ID for ", gene)
  ids <- sort(ids)
  id <- ids[which.max(rowMeans(norm_counts[ids, , drop = FALSE]))]
  z <- transform(meta, normalized_count = unname(norm_counts[id, ]),
                 time_label = factor(time_h, levels = times))
  means <- aggregate(normalized_count ~ time_label + treatment, z, mean)
  peaks <- aggregate(normalized_count ~ time_h, z, max)
  stars <- merge(peaks, all_de[all_de$Gene_ID == id, c("time_h", "padj")], by = "time_h")
  stars <- stars[!is.na(stars$padj) & stars$padj < fdr_cutoff, ]
  stars$time_label <- factor(stars$time_h, levels = times)
  stars$y <- stars$normalized_count + 0.07 * max(z$normalized_count)
  p_gene <- ggplot(z, aes(time_label, normalized_count, color = treatment)) +
    geom_point(alpha = 0.58, position = position_jitter(width = 0.06, height = 0, seed = 123), size = 2.5) +
    geom_line(data = means, aes(group = treatment), linewidth = 0.8) +
    geom_point(data = means, size = 2.8) +
    geom_text(data = stars, aes(time_label, y, label = "*"), inherit.aes = FALSE, size = 5) +
    scale_color_manual(values = c(C = "#4C78A8", GZMK = "#B52F32"), labels = c("Control", "GZMK")) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Time (h)", y = "DESeq2-normalized counts", color = NULL, title = gene) +
    theme_classic(base_size = 13) +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(face = "bold"))
  panel <- if (gene == "IL6") "Fig6A_IL6" else "Fig6D_ACAN"
  if (gene == "ACAN") p_gene <- p_gene + theme(legend.position = "none")
  save_panel(p_gene, panel, 5, 4.5)
  z$Gene_ID <- id
  z$padj <- all_de$padj[match(paste(id, z$time_h), paste(all_de$Gene_ID, all_de$time_h))]
  write.csv(z, file.path(panel_dir, paste0(panel, "_data.csv")), row.names = FALSE)
}


# Figures 5C–D and S7A–C | Control-corrected temporal profiles
library(DESeq2)
library(dplyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

dat <- readRDS("results/main.rds")
de <- dat$all_de
meta <- dat$meta
v <- assay(dat$vsd)
times <- sort(unique(meta$time_h))
eligible <- rownames(v)
if ("gene_biotype" %in% names(de) && any(de$gene_biotype == "protein_coding", na.rm = TRUE)) {
  eligible <- intersect(eligible, de$Gene_ID[which(de$gene_biotype == "protein_coding")])
}
de <- de[de$Gene_ID %in% eligible, ]
hits <- de[de$DE, ]
ids <- unique(hits$Gene_ID[order(hits$time_h, hits$padj, -abs(hits$log2FoldChange), hits$Gene_ID)])
response <- lfc <- matrix(NA_real_, length(ids), length(times),
                          dimnames = list(ids, paste(times, "h")))
for (j in seq_along(times)) {
  at <- meta$time_h == times[j]
  response[, j] <- rowMeans(v[ids, at & meta$treatment == "GZMK"]) -
    rowMeans(v[ids, at & meta$treatment == "C"])
  tab <- de[de$time_h == times[j], ]
  lfc[, j] <- tab$log2FoldChange[match(ids, tab$Gene_ID)]
}
ids <- ids[which(apply(response, 1, sd) > 1e-8)]
lfc <- lfc[ids, ]
Z <- t(scale(t(response[ids, ])))
symbols <- dat$annotation$Gene_Symbol[match(ids, dat$annotation$Gene_ID)]
stopifnot(all(is.finite(Z)), all(is.finite(lfc)))
message(length(ids), " variable temporal profiles")
write.csv(Z, "results/temporal_zscores.csv")

# Evaluate k = 2 through 8 using Euclidean distance.
distances <- dist(Z)
fits <- list()
widths <- numeric(7)
for (k in 2:8) {
  set.seed(123 + k)
  fit <- kmeans(Z, centers = k, nstart = 50, iter.max = 200)
  fits[[as.character(k)]] <- fit
  widths[k - 1] <- mean(cluster::silhouette(fit$cluster, distances)[, 3])
}
write.csv(data.frame(k = 2:8, mean_silhouette = widths),
          "results/silhouette.csv", row.names = FALSE)

# Restrict the background to tested genes with a Hallmark annotation.
gmt <- strsplit(readLines("h.all.v2026.1.Hs.symbols.gmt"), "\t")
sets <- setNames(lapply(gmt, function(x) unique(x[-(1:2)])), vapply(gmt, "[", "", 1))
tested <- de$Gene_Symbol[!is.na(de$padj) & is.finite(de$log2FoldChange)]
universe <- intersect(unique(tested), unique(unlist(sets)))
sets <- lapply(sets, intersect, y = universe)
sets <- sets[lengths(sets) >= 15 & lengths(sets) <= 500]
write.csv(data.frame(symbol = universe), "results/Hallmark_background.csv", row.names = FALSE)

genes_to_label <- c(
  # C1
  "CXCL8", "CXCL12", "TGFB2", "COL3A1", "MMP2",
  
  # C2
  "IL6", "CCL2", "NFKB2", "CCN2", "SERPINE1",
  
  # C3
  "ACAN", "HAPLN1", "ADAMTS4", "ICAM1", "MYH11"
)
for (k in c(3, 2)) {
  prefix <- if (k == 3) "Fig5" else "FigS7"
  fit <- fits[[as.character(k)]]
  # Match the original label order by peak time (k = 3) or 24 h centroid (k = 2).
  ord <- if (k == 3) order(max.col(fit$centers, ties.method = "first"), 1:3) else
    order(fit$centers[, "24 h"])
  cl <- match(fit$cluster, ord)
  distance <- rowSums((Z - fit$centers[fit$cluster, ])^2)
  idx <- order(cl, distance, ids)
  group <- factor(paste0("C", cl))
  palette <- setNames(c("#F8766D", "#B79F00", "#00BA7D")[1:k], levels(group))
  write.csv(data.frame(Gene_ID = ids, Gene_Symbol = symbols, cluster = group, lfc)[idx, ],
            paste0("results/", prefix, "_clusters.csv"), row.names = FALSE)

  # Heatmap uses Wald log2 fold changes. Only the color scale saturates at ±2.
  mark <- which(symbols[idx] %in% genes_to_label)
  labels <- rowAnnotation(gene = anno_mark(at = mark, labels = symbols[idx][mark],
                          labels_gp = grid::gpar(fontsize = 8)))
  hm <- Heatmap(lfc[idx, ], name = "log2FC", row_split = group[idx],
                cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE,
                column_names_rot = 0, row_title = NULL, use_raster = FALSE,
                col = colorRamp2(c(-2, 0, 2), c("#3776B1", "white", "#BD2636")),
                left_annotation = rowAnnotation(cluster = group[idx], col = list(cluster = palette)),
                right_annotation = labels)
  pdf(if (k == 3) "figures/Fig5C_heatmap.pdf" else "figures/FigS7A.pdf", 6, 7)
  draw(hm)
  dev.off()

  trends <- data.frame(cluster = rep(group, length(times)),
                       time = factor(rep(times, each = length(ids)), levels = times),
                       effect = as.vector(lfc)) %>%
    group_by(cluster, time) %>%
    summarise(med = median(effect), lo = quantile(effect, 0.25),
              hi = quantile(effect, 0.75), .groups = "drop")
  write.csv(trends, paste0("results/", prefix, "_trajectories.csv"), row.names = FALSE)
  p <- ggplot(trends, aes(time, med, color = cluster, fill = cluster, group = cluster)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey65") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
    geom_line() + geom_point() + facet_wrap(~ cluster, ncol = 1) +
    scale_color_manual(values = palette) + scale_fill_manual(values = palette) +
    labs(x = "Time (h)", y = "log2 fold change (GZMK / control)") +
    theme_classic() + theme(legend.position = "none")
  ggsave(if (k == 3) "figures/Fig5C_trajectories.pdf" else "figures/FigS7B.pdf",
         p, width = 3.6, height = 7)

  # One-sided hypergeometric tests. Pool clusters and pathways within each k.
  ora <- list()
  for (g in levels(group)) {
    genes <- intersect(symbols[group == g], universe)
    overlap <- vapply(sets, function(s) length(intersect(s, genes)), integer(1))
    N <- length(universe)
    n <- length(genes)
    ora[[g]] <- data.frame(cluster = g, term = names(sets), overlap, n, N,
                           size = lengths(sets), fold = (overlap / n) / (lengths(sets) / N),
                           p = phyper(overlap - 1, lengths(sets), N - lengths(sets), n,
                                      lower.tail = FALSE))
  }
  ora <- bind_rows(ora) %>% mutate(FDR = p.adjust(p, "BH"))
  write.csv(ora, paste0("results/", prefix, "_Hallmark.csv"), row.names = FALSE)
  top <- ora %>% dplyr::filter(FDR < 0.05) %>% group_by(cluster) %>%
    arrange(FDR, p, desc(fold), .by_group = TRUE) %>% slice_head(n = 5) %>% ungroup() %>%
    mutate(key = factor(paste(cluster, term), levels = rev(paste(cluster, term))))
  p <- ggplot(top, aes(fold, key, fill = -log10(FDR))) + geom_col() +
    facet_grid(cluster ~ ., scales = "free_y", space = "free_y") +
    scale_y_discrete(labels = function(x) gsub("_", " ", sub("^C[0-9]+ HALLMARK_", "", x))) +
    scale_fill_gradient(low = "#F8C9C1", high = "#B40020") +
    labs(x = "Fold enrichment", y = NULL, fill = "-log10 FDR") + theme_classic()
  ggsave(if (k == 3) "figures/Fig5D.pdf" else "figures/FigS7C.pdf",
         p, width = 8, height = 2.4 * k)
}

# Supplementary analyses adapted from the coauthors' scripts 01-04
# Keep this symbol-level analysis independent of the gene-ID analysis above.
library(tidyverse)
if (rebuild_modules) {
  library(DEGreport)
  expr <- read_excel(input_file)
  count_cols <- grep("_Read_Count$", colnames(expr), value = TRUE)

  counts <- expr %>%
    dplyr::select(Gene_Symbol, all_of(count_cols)) %>%
    dplyr::filter(!is.na(Gene_Symbol) & Gene_Symbol != "") %>%
    mutate(total = rowSums(across(-Gene_Symbol))) %>%
    arrange(desc(total)) %>%
    distinct(Gene_Symbol, .keep_all = TRUE) %>%
    dplyr::select(-total) %>%
    column_to_rownames("Gene_Symbol") %>%
    as.matrix()

  storage.mode(counts) <- "integer"

  # 2. Build metadata
  sample_info <- data.frame(sample = colnames(counts), row.names = colnames(counts)) %>%
    mutate(
      Treatment = factor(ifelse(grepl("_GZMK_", sample), "GZMK", "Control"), levels = c("Control", "GZMK")),
      Time = factor(gsub("_.*", "", sample), levels = c("1h", "3h", "6h", "12h", "24h", "48h"))
    )

  # 3. DESeq2 Likelihood Ratio Test (Time * Treatment interaction)
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = sample_info, design = ~ Time * Treatment)
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ Time + Treatment)

  lrt_sig <- as.data.frame(results(dds_lrt)) %>%
    dplyr::filter(!is.na(padj) & padj < 0.05)

  # 4. Variance Stabilizing Transformation & PCA
  vsd <- vst(dds)
  pca <- prcomp(t(assay(vsd)))
  percentVar <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
  data_obj <- list(vsd = vsd, lrt_sig = lrt_sig, pca = pca, sample_info = sample_info)
  mat_lrt <- assay(vsd)[rownames(lrt_sig), ]
  clusters <- degPatterns(
    ma = mat_lrt,
    metadata = sample_info,
    time = "Time",
    col = "Treatment",
    minc = 15,
    plot = FALSE
  )

  df_norm <- as.data.frame(clusters$normalized) %>% mutate(cluster = as.character(cluster))
  df_cl_genes <- as.data.frame(clusters$df) %>% mutate(cluster = as.character(cluster))

  # 2. Objective divergence filtering (n >= 30, r < 0.5, dZ > 1.0 excluding 1h baseline)
  med_agg <- df_norm %>%
    group_by(cluster, Time, Treatment) %>%
    summarise(med = median(value), .groups = "drop") %>%
    pivot_wider(names_from = Treatment, values_from = med)

  div_metrics <- med_agg %>%
    group_by(cluster) %>%
    summarise(
      cor_curves = cor(Control, GZMK, use = "complete.obs"),
      mean_diff_active = mean(abs(GZMK[Time != "1h"] - Control[Time != "1h"]), na.rm = TRUE),
      net_direction = mean(GZMK[Time != "1h"] - Control[Time != "1h"], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(df_cl_genes %>% dplyr::count(cluster, name = "num_genes"), by = "cluster") %>%
    dplyr::filter(num_genes >= 30 & cor_curves < 0.5 & mean_diff_active > 1.0) %>%
    arrange(desc(mean_diff_active))
  clust_obj <- list(clusters = clusters, div_modules = div_metrics)
  write.csv(lrt_sig, "results/LRT_significant.csv")
} else {
  data_obj <- readRDS(file.path(coauthor_dir, "results/01_processed_data.rds"))
  clust_obj <- readRDS(file.path(coauthor_dir, "results/02_clustering_results.rds"))
}

# Figure S6 | Reconstructed from the coauthors' saved modules and PC loadings
# These module IDs correspond to the panels in the manuscript.
modules <- list(S6A = c(33,2,19,9,3,63,4,95,77,51),
                S6C = c(5,7,14,1,48,34,108,10,31,122,78))
z <- as.data.frame(clust_obj$clusters$normalized)
for (panel in names(modules)) {
  tab <- z %>%
    dplyr::filter(cluster %in% modules[[panel]]) %>%
    mutate(cluster = factor(cluster, levels = modules[[panel]]))
  stopifnot(all(table(tab$cluster) > 0))
  members <- distinct(tab, cluster, genes)
  write.csv(members, paste0("results/Fig", panel, "_genes.csv"), row.names = FALSE)
  if (panel == "S6A") pc1 <- members
  sizes <- table(members$cluster)
  labs_cl <- setNames(paste0("Module ", names(sizes), " (n = ", sizes, ")"), names(sizes))
  p <- ggplot(tab, aes(Time, value, colour = Treatment)) +
    geom_boxplot(outlier.shape = NA) +
    stat_summary(aes(group = Treatment), fun = median, geom = "line") +
    stat_summary(fun = median, geom = "point") +
    facet_wrap(~cluster, ncol = 4, scales = "free_y", labeller = as_labeller(labs_cl)) +
    scale_colour_manual(values = c(Control = "#E64B35", GZMK = "#00A087")) +
    labs(x = "Time", y = "Standardized expression") + theme_bw()
  ggsave(paste0("figures/Fig", panel, ".pdf"), p, width = 13, height = 8)
}

# S6D | Fifty genes with the largest absolute PC2 loadings
loading <- data_obj$pca$rotation[, "PC2"]
genes <- names(head(sort(abs(loading), decreasing = TRUE), 50))
ann <- data_obj$sample_info[, c("Treatment", "Time")]
ann <- ann[order(ann$Treatment, ann$Time), ]
hm <- t(scale(t(assay(data_obj$vsd)[genes, rownames(ann)])))
write.csv(hm, "results/FigS6D_zscores.csv")
pheatmap::pheatmap(hm, annotation_col = ann, cluster_cols = FALSE,
                   show_colnames = FALSE, filename = "figures/FigS6D.pdf", width = 8, height = 10)

# S6B | GO biological processes for the PC1 modules
if (rebuild_go) {
  go <- clusterProfiler::compareCluster(genes ~ cluster, data = pc1, fun = "enrichGO",
    OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
    pAdjustMethod = "BH", pvalueCutoff = 0.05)
  write.csv(as.data.frame(go), "results/FigS6B_GO.csv", row.names = FALSE)
  ggsave("figures/FigS6B.pdf", enrichplot::dotplot(go, showCategory = 5), width = 11, height = 10)
} else {
  go_pdf <- file.path(coauthor_dir, "Figures", "GO_clusters_PC1.pdf")
  if (file.exists(go_pdf)) file.copy(go_pdf, "figures/FigS6B_original.pdf", overwrite = TRUE)
}

# S8B is an annotated model assembled by the coauthors.
model <- file.path(coauthor_dir, "Figures",
  "Inferred Transcriptional Cascade of GZMK-Induced TFs Divergent Temporal Trajectories.pdf")
if (file.exists(model)) file.copy(model, "figures/FigS8B.pdf", overwrite = TRUE)

# S8A | Joint test of treatment and treatment-by-time coefficients
library(decoupleR)
library(limma)
vsd <- data_obj$vsd
sample_info <- data_obj$sample_info
net <- if (file.exists("CollecTRI_network_used.csv")) {
  read.csv("CollecTRI_network_used.csv")
} else {
  get_collectri(organism = "human", split_complexes = FALSE)
}
acts <- run_ulm(
  mat = assay(vsd), net = net,
  .source = "source", .target = "target", .mor = "mor", minsize = 5
)

tf_mat <- acts %>%
  pivot_wider(id_cols = "source", names_from = "condition", values_from = "score") %>%
  column_to_rownames("source") %>%
  as.matrix()

meta_tf <- sample_info[colnames(tf_mat), , drop = FALSE]
# 3. Longitudinal Differential Activity via limma F-test (~ Time * Treatment)
design_tf <- model.matrix(~ Time * Treatment, data = meta_tf)
fit_tf <- eBayes(lmFit(tf_mat, design_tf))

coefs_gzmk <- grep("TreatmentGZMK", colnames(design_tf))
res_tf <- topTable(fit_tf, coef = coefs_gzmk, number = Inf, sort.by = "F") %>%
  rownames_to_column("TF")

tfs_sig_05 <- res_tf %>% dplyr::filter(adj.P.Val < 0.05)
write.csv(tfs_sig_05, "results/04_Dynamic_TF_Activities_FDR05.csv", row.names = FALSE)

# Use the original panel order from TFs_dinamic_activity_decoupleR.csv.
# Resource updates can change the ranking and activity estimates.
top16_tfs <- c("MYOCD", "SRF", "NFE2L3", "JDP2", "ESR2", "ZEB2", "MAFG", "SMAD2",
               "NFE2L2", "SOX17", "BATF", "ERG", "FOXO3", "PGR", "SREBF1", "FOXD1")
stopifnot(all(top16_tfs %in% rownames(tf_mat)))
df_long_tf <- as.data.frame(t(tf_mat[top16_tfs, , drop = FALSE])) %>%
  mutate(Sample = rownames(meta_tf), Time = meta_tf$Time, Treatment = meta_tf$Treatment) %>%
  pivot_longer(cols = all_of(top16_tfs), names_to = "TF", values_to = "Activity") %>%
  mutate(TF = factor(TF, levels = top16_tfs))

write.csv(df_long_tf, "results/FigS8A_activity.csv", row.names = FALSE)
p_tf_curves <- ggplot(df_long_tf, aes(x = Time, y = Activity, color = Treatment, fill = Treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_boxplot(alpha = 0.25, outlier.shape = NA, position = position_dodge(width = 0.6)) +
  stat_summary(fun = median, geom = "line", aes(group = Treatment), linewidth = 1.1) +
  stat_summary(fun = median, geom = "point", size = 2.3) +
  facet_wrap(~ TF, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c("Control" = "#E64B35", "GZMK" = "#00A087")) +
  scale_fill_manual(values = c("Control" = "#E64B35", "GZMK" = "#00A087")) +
  labs(title = "Temporal Dynamics of Transcription Factor Activity (decoupleR + CollecTRI)",
       x = "Time Post-Treatment", y = "Inferred TF Activity (ULM Score)") +
  theme_bw(base_size = 11) +
  theme(strip.text = element_text(face = "bold"))

ggsave("figures/FigS8A_recalculated.pdf", p_tf_curves, width = 14, height = 10)

# S8B | Differential network inference. The final diagram includes manual annotations.
if (rebuild_network) {
  library(GENIE3)
  tfs_limma_sig <- res_tf %>% dplyr::filter(adj.P.Val < 0.01 & TF %in% rownames(vsd))
  tiempos_ord <- levels(meta_tf$Time)

  dif_abs <- sapply(tiempos_ord, function(t_val) {
    c_gzmk <- rownames(meta_tf)[meta_tf$Time == t_val & meta_tf$Treatment == "GZMK"]
    c_ctrl <- rownames(meta_tf)[meta_tf$Time == t_val & meta_tf$Treatment == "Control"]
    abs(rowMeans(tf_mat[tfs_limma_sig$TF, c_gzmk, drop = FALSE]) - rowMeans(tf_mat[tfs_limma_sig$TF, c_ctrl, drop = FALSE]))
  })

  c_gzmk_post <- rownames(meta_tf)[meta_tf$Treatment == "GZMK" & meta_tf$Time != "1h"]
  c_ctrl_post <- rownames(meta_tf)[meta_tf$Treatment == "Control" & meta_tf$Time != "1h"]
  delta_net <- rowMeans(tf_mat[tfs_limma_sig$TF, c_gzmk_post, drop = FALSE]) -
    rowMeans(tf_mat[tfs_limma_sig$TF, c_ctrl_post, drop = FALSE])

  meta_limma <- tfs_limma_sig %>%
    mutate(
      Peak_Order = max.col(dif_abs, ties.method = "first"),
      Peak_Time = tiempos_ord[Peak_Order],
      Delta_Act = delta_net,
      State = ifelse(Delta_Act >= 0, "Activated", "Repressed"),
      Window = case_when(
        Peak_Order %in% c(1, 2) ~ "1_Early",
        Peak_Order == 3         ~ "2_Mid",
        Peak_Order == 4         ~ "3_Transition",
        Peak_Order %in% c(5, 6) ~ "4_Late"
      )
    )

  top20_tfs <- meta_limma %>%
    group_by(Window) %>%
    slice_max(order_by = F, n = 5, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(Peak_Order, desc(F))

  div_genes <- clust_obj$clusters$df %>%
    dplyr::filter(cluster %in% clust_obj$div_modules$cluster) %>%
    pull(genes) %>%
    as.character()

  genes_net <- intersect(unique(c(div_genes, meta_limma$TF)), rownames(vsd))
  mat_expr <- assay(vsd)[genes_net, ]

  run_genie3_cond <- function(trt) {
    mat_avg <- sapply(tiempos_ord, function(t_val) {
      rowMeans(mat_expr[, rownames(meta_tf)[meta_tf$Treatment == trt & meta_tf$Time == t_val], drop = FALSE])
    })
    set.seed(123)
    GENIE3(exprMatrix = mat_avg, regulators = meta_limma$TF, nCores = 1, verbose = FALSE)
  }

  lg <- getLinkList(run_genie3_cond("GZMK")) %>% dplyr::rename(From = regulatoryGene, To = targetGene, W_GZMK = weight)
  lc <- getLinkList(run_genie3_cond("Control")) %>% dplyr::rename(From = regulatoryGene, To = targetGene, W_Ctrl = weight)

  edges_top20 <- lg %>%
    dplyr::filter(From %in% top20_tfs$TF & To %in% top20_tfs$TF & From != To) %>%
    left_join(lc, by = c("From", "To")) %>%
    mutate(Gain = W_GZMK - replace_na(W_Ctrl, 0), Pct = percent_rank(Gain) * 100) %>%
    left_join(top20_tfs %>% dplyr::select(TF, F_Ord = Peak_Order), by = c("From" = "TF")) %>%
    left_join(top20_tfs %>% dplyr::select(TF, T_Ord = Peak_Order), by = c("To" = "TF")) %>%
    dplyr::filter(F_Ord <= T_Ord & Pct >= 80)
  write.csv(edges_top20, "results/FigS8B_edges.csv", row.names = FALSE)
  write.csv(top20_tfs, "results/FigS8B_regulators.csv", row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
