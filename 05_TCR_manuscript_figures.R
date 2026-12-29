# Graft and blood TCR analysis | Figures 3A, S3
# Run from the folder containing the two input files. Only figure PDFs are saved.

library(Seurat)
library(scRepertoire)
library(readr)

data_dir <- "."
cd8 <- readRDS(file.path(data_dir, "cd8.rds"))
DefaultAssay(cd8) <- "RNA"
contigs <- list(
  read.csv(file.path(data_dir, "EZ05/EZ05-TCR/outs/filtered_contig_annotations.csv")),
  read.csv(file.path(data_dir, "EZ07/EZ07_TCR/filtered_contig_annotations.csv")),
  read.csv(file.path(data_dir, "EZ09/filtered_contig_annotations.csv")),
  read.csv(file.path(data_dir, "EZ17/EZ17_TCR/filtered_contig_annotations.csv"))
)
tcr <- combineTCR(
  contigs, samples = c("ez05", "ez07", "ez09", "ez17"),
  removeNA = TRUE, removeMulti = FALSE, filterMulti = FALSE
)
cd8 <- combineExpression(tcr, cd8, cloneCall = "CTaa", group.by = "none", proportion = TRUE)
expr <- FetchData(cd8, vars = c("GZMK", "GZMB"), layer = "data")
meta <- cd8[[]][, c("caseID", "celltype", "CTaa", "CTnt", "CTgene")]
stopifnot(identical(rownames(meta), rownames(expr)))
meta$cell_barcode <- rownames(meta)
meta$GZMK_GZMB_Group <- paste(ifelse(expr$GZMK > 0, "GZMK+", "GZMK-"),
                              ifelse(expr$GZMB > 0, "GZMB+", "GZMB-"))
print(table(meta$caseID, !is.na(meta$CTaa)))
write_csv(meta, file.path(data_dir, "CD8_Seurat_metadata_TCRseq_rebuilt.csv"))

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)

data_dir <- "."
output_dir <- file.path(data_dir, "TCR_manuscript_figures")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

explant_labels <- c(CAV115 = "Explant 1", CAV118 = "Explant 2", CAV124 = "Explant 3")
cases_to_analyze <- names(explant_labels)

# Prepare graft CD8 cells and paired blood repertoires -----------------------

graft <- read_csv(
  file.path(data_dir, "CD8_Seurat_metadata_TCRseq_rebuilt.csv"),
  col_types = cols(.default = col_character())
) %>%
  filter(caseID %in% cases_to_analyze) %>%
  mutate(GZMK_group = str_extract(GZMK_GZMB_Group, "GZMK[+-]"),
         GZMK_positive = GZMK_group == "GZMK+")

stopifnot(!anyNA(graft$GZMK_group), !anyDuplicated(graft[c("caseID", "cell_barcode")]))

blood <- read_tsv(
  file.path(data_dir, "CAV115_118_124_blood_08-16-2026_10-14-24_PM.tsv"),
  col_types = cols(.default = col_character())
) %>%
  mutate(caseID = str_extract(sample_name, "CAV[0-9]+"),
         rearrangement = str_to_upper(str_trim(rearrangement))) %>%
  filter(caseID %in% cases_to_analyze, !is.na(rearrangement), rearrangement != "")

stopifnot(setequal(unique(blood$caseID), cases_to_analyze))
blood_by_case <- split(blood$rearrangement, blood$caseID)

# Separate paired chains at the underscore and multiple beta chains at semicolons.
chains <- graft %>%
  filter(!is.na(CTaa), !is.na(CTnt), !is.na(CTgene)) %>%
  transmute(
    caseID, CTaa, GZMK_group,
    TRB_nt = str_remove(CTnt, "^[^_]*_"),
    TRB_aa = str_remove(CTaa, "^[^_]*_"),
    TRB_gene = str_remove(CTgene, "^[^_]*_")
  ) %>%
  separate_rows(TRB_nt, TRB_aa, TRB_gene, sep = ";") %>%
  mutate(across(c(TRB_nt, TRB_aa, TRB_gene), ~ str_to_upper(str_trim(.x)))) %>%
  filter(str_detect(TRB_nt, "^[ACGT]+$"), !TRB_aa %in% c("", "NA"), !is.na(TRB_aa))

# Figure 3A | Unique graft beta CDR3 nucleotide sequences detected in blood ----
# Each sequence is counted once per explant and GZMK group.
matches <- chains %>% distinct(caseID, TRB_nt)
matches$detected <- FALSE
for (i in seq_len(nrow(matches))) {
  paired_blood <- blood_by_case[[matches$caseID[i]]]
  matches$detected[i] <- any(str_detect(paired_blood, fixed(matches$TRB_nt[i])))
}

chains <- left_join(chains, matches, by = c("caseID", "TRB_nt"))
gzmk_overlap_summary <- chains %>%
  distinct(caseID, GZMK_group, TRB_nt, detected) %>%
  group_by(caseID, GZMK_group) %>%
  summarise(unique_clones = n(), matched_clones = sum(detected), .groups = "drop") %>%
  mutate(
    fraction_matched = matched_clones / unique_clones,
    explant = factor(explant_labels[caseID], levels = rev(unname(explant_labels))),
    GZMK_group = factor(GZMK_group, levels = c("GZMK+", "GZMK-")),
    count_label = paste0(matched_clones, "/", unique_clones, " (",
                         scales::percent(fraction_matched, accuracy = 0.1), ")")
  )

bar_data <- gzmk_overlap_summary %>%
  filter(unique_clones > 0) %>%
  transmute(
    explant,
    GZMK_group,
    `Detected in paired blood` = fraction_matched,
    `Not detected in paired blood` = 1 - fraction_matched
  ) %>%
  pivot_longer(
    cols = c(`Detected in paired blood`, `Not detected in paired blood`),
    names_to = "detection_status",
    values_to = "fraction"
  ) %>%
  mutate(
    detection_status = factor(
      detection_status,
      levels = c("Detected in paired blood", "Not detected in paired blood")
    )
  )

# Assign group-specific colors to the blood-detected portions
bar_data_colored <- bar_data %>%
  mutate(
    fill_group = case_when(
      detection_status == "Not detected in paired blood" ~
        "Not detected in paired blood",

      as.character(GZMK_group) == "GZMK+" ~ "GZMK+ CD8",
      as.character(GZMK_group) == "GZMK-" ~ "GZMK- CD8"
    ),
    fill_group = factor(fill_group, levels = c("GZMK+ CD8", "GZMK- CD8", "Not detected in paired blood"))
  )

p_gzmk_overlap <- ggplot(bar_data_colored, aes(x = explant, y = fraction, fill = fill_group)) +
  geom_col(
    position = position_stack(reverse = TRUE),
    width = 0.65,
    color = "white",
    linewidth = 0.4
  ) +
  geom_text(
    data = gzmk_overlap_summary,
    aes(x = explant, y = 1.03, label = count_label),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.6
  ) +
  facet_wrap(
    ~ GZMK_group,
    nrow = 1,
    drop = FALSE,
    labeller = as_labeller(c("GZMK+" = "GZMK+ CD8", "GZMK-" = "GZMK- CD8"))
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = c(
      "GZMK+ CD8" = "#009E73",
      "GZMK- CD8" = "#D55E00",
      "Not detected in paired blood" = "#D9E2E8"
    ),
    drop = FALSE,
    name = NULL,
    labels = c(
      "GZMK+ CD8" = "GZMK+ CD8",
      "GZMK- CD8" = "GZMK- CD8",
      "Not detected in paired blood" = "Not detected\nin paired blood"
    )
  ) +
  coord_flip(ylim = c(0, 1.55), clip = "off") +
  labs(x = NULL, y = "Percentage of unique graft TCRβ clonotypes detected in paired blood") +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 13, margin = margin(b = 12)),
    axis.text.y = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.text = element_text(size = 11),
    panel.spacing = grid::unit(1.2, "lines"),
    plot.margin = margin(10, 15, 10, 10)
  )

ggsave(file.path(output_dir, "Figure_3A.pdf"), p_gzmk_overlap,
       width = 12, height = 4.5, device = cairo_pdf)

# Count GZMK-positive cells within each graft clonotype
all_clones <- graft %>%
  filter(!is.na(CTaa), CTaa != "NA") %>%
  group_by(caseID, CTaa) %>%
  summarise(
    GZMK_positive_cells = sum(GZMK_positive),
    .groups = "drop"
  )

# Figure S3 | Graft clonotypes with at least two GZMK-positive cells --------
# Count each eligible CTaa once. Only beta chains from its GZMK-positive
# cells contribute to blood detection. Exclude clones without a usable chain.
blood_plot_labels <- chains %>%
  filter(GZMK_group == "GZMK+", str_detect(TRB_gene, "TRBV|TRBJ")) %>%
  semi_join(filter(all_clones, GZMK_positive_cells >= 2), by = c("caseID", "CTaa")) %>%
  group_by(caseID, CTaa) %>%
  summarise(shared = any(detected), .groups = "drop") %>%
  group_by(caseID) %>%
  summarise(evaluable = n(), detected = sum(shared), .groups = "drop") %>%
  complete(caseID = cases_to_analyze, fill = list(evaluable = 0L, detected = 0L)) %>%
  mutate(
    caseID = factor(caseID, levels = cases_to_analyze),
    label = if_else(evaluable == 0, "No evaluable clones",
                    paste0(detected, "/", evaluable, "\n",
                           scales::percent(detected / evaluable, accuracy = 0.1)))
  )

blood_plot_data <- blood_plot_labels %>%
  filter(evaluable > 0) %>%
  transmute(
    caseID,
    evaluable,
    `Detected in paired blood` = detected,
    `Not detected in paired blood` = evaluable - detected
  ) %>%
  pivot_longer(
    cols = c(
      `Detected in paired blood`,
      `Not detected in paired blood`
    ),
    names_to = "blood_status",
    values_to = "number_of_clones"
  ) %>%
  mutate(
    fraction = number_of_clones / evaluable,
    blood_status = factor(
      blood_status,
      levels = c(
        "Detected in paired blood",
        "Not detected in paired blood"
      )
    )
  )

p3 <- ggplot(
  blood_plot_data,
  aes(caseID, fraction, fill = blood_status)
) +
  geom_col(
    position = position_stack(reverse = TRUE),
    width = 0.65
  ) +
  geom_text(
    data = blood_plot_labels,
    aes(caseID, 1.04, label = label),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  scale_x_discrete(labels = explant_labels, drop = FALSE) +
  scale_fill_manual(
    values = c(
      "Detected in paired blood" = "#952790",
      "Not detected in paired blood" = "grey85"
    ),
    drop = FALSE,
    name = NULL
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format()
  ) +
  coord_cartesian(ylim = c(0, 1.18)) +
  labs(
    x = NULL,
    y = "Percentage of evaluable graft clonotypes"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right")

ggsave(file.path(output_dir, "Figure_S3B.pdf"), p3,
       width = 6, height = 4.5, device = cairo_pdf)

