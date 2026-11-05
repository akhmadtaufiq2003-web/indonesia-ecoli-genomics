#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ape)
  library(cowplot)
  library(scales)
})

# ============================================================
# Virulence architecture figure — 189 E. coli isolates
# ============================================================

ROOT <- path.expand("~/THESIS_WGS")

class_file <- file.path(
  ROOT,
  "22_virulencefinder_189",
  "consolidated",
  "virulence_molecular_classification_189.tsv"
)

tree_meta_file <- file.path(
  ROOT,
  "00_metadata",
  "tree_annotation_189.tsv"
)

tree_file <- file.path(
  ROOT,
  "19_pangenome_189",
  "bactopia-runs",
  "pangenome-20261007-212807",
  "core-genome.treefile"
)

outdir <- file.path(
  ROOT,
  "22_virulencefinder_189",
  "figures"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(outdir, "Figure_virulence_architecture_189.pdf")
out_png <- file.path(outdir, "Figure_virulence_architecture_189.png")
out_prev <- file.path(outdir, "virulence_marker_prevalence_by_group.tsv")
out_stats <- file.path(outdir, "virulence_repertoire_summary_by_group.tsv")

# -----------------------------
# Read data
# -----------------------------

dat <- read_tsv(class_file, show_col_types = FALSE)
meta <- read_tsv(tree_meta_file, show_col_types = FALSE)
tr <- read.tree(tree_file)

stopifnot(nrow(dat) == 189)

# Harmonize metadata
dat <- dat %>%
  left_join(
    meta %>%
      select(
        Experiment_Accession,
        Phylogroup_meta = Phylogroup,
        ST_meta = ST
      ),
    by = "Experiment_Accession"
  ) %>%
  mutate(
    Phylogroup = ifelse(
      is.na(Phylogroup) | Phylogroup == "",
      Phylogroup_meta,
      Phylogroup
    ),
    ST = ifelse(
      is.na(ST) | ST == "",
      ST_meta,
      ST
    )
  )

# -----------------------------
# Curated marker panel
# -----------------------------

marker_map <- c(
  "papA_or_papC_present" = "papA/papC",
  "sfa_or_foc_present" = "sfa/foc",
  "afa_or_dra_present" = "afa/dra",
  "iutA_present" = "iutA",
  "kpsMII_present" = "kpsMII",
  "chuA_present" = "chuA",
  "fyuA_present" = "fyuA",
  "vat_present" = "vat",
  "yfcV_present" = "yfcV",
  "hlyF_present" = "hlyF",
  "iss_present" = "iss",
  "iroN_present" = "iroN",
  "ompT_present" = "ompT",
  "ibeA_present" = "ibeA",
  "kpsMII_K1_present" = "kpsMII_K1"
)

missing_cols <- setdiff(names(marker_map), colnames(dat))
if (length(missing_cols) > 0) {
  stop(
    "Missing expected marker columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

marker_order <- unname(marker_map)

long_markers <- dat %>%
  select(
    Experiment_Accession,
    Analysis_Group,
    Phylogroup,
    all_of(names(marker_map))
  ) %>%
  pivot_longer(
    cols = all_of(names(marker_map)),
    names_to = "marker_col",
    values_to = "present"
  ) %>%
  mutate(
    Marker = marker_map[marker_col],
    Marker = factor(Marker, levels = marker_order),
    present = as.integer(present)
  )

# -----------------------------
# Panel A: marker prevalence
# -----------------------------

prev <- long_markers %>%
  group_by(Analysis_Group, Marker) %>%
  summarise(
    n_positive = sum(present == 1, na.rm = TRUE),
    N = n(),
    prevalence = n_positive / N,
    .groups = "drop"
  )

write_tsv(prev, out_prev)

# Keep group order intuitive
group_levels <- c("Bloodstream", "Bloodstream/Invasive", "Invasive", "Carriage",
                  "Intestinal carriage", "Intestinal Carriage")
present_groups <- unique(dat$Analysis_Group)

if (all(c("Bloodstream/Invasive", "Intestinal carriage") %in% present_groups)) {
  group_levels <- c("Bloodstream/Invasive", "Intestinal carriage")
} else if (all(c("Bloodstream", "Carriage") %in% present_groups)) {
  group_levels <- c("Bloodstream", "Carriage")
} else {
  group_levels <- present_groups
}

prev <- prev %>%
  mutate(
    Analysis_Group = factor(Analysis_Group, levels = group_levels)
  )

pA <- ggplot(
  prev,
  aes(x = Marker, y = prevalence, fill = Analysis_Group)
) +
  geom_col(
    position = position_dodge(width = 0.78),
    width = 0.68
  ) +
  geom_text(
    aes(
      label = paste0(n_positive, "/", N),
      group = Analysis_Group
    ),
    position = position_dodge(width = 0.78),
    vjust = -0.30,
    size = 2.45
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1.08),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    x = NULL,
    y = "Prevalence",
    fill = "Collection"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "top",
    plot.margin = margin(6, 10, 4, 6)
  )

# -----------------------------
# Panel B: repertoire size
# -----------------------------

rep_summary <- dat %>%
  group_by(Analysis_Group) %>%
  summarise(
    N = n(),
    median = median(VirulenceFinder_distinct_gene_count, na.rm = TRUE),
    Q1 = quantile(
      VirulenceFinder_distinct_gene_count,
      0.25,
      na.rm = TRUE
    ),
    Q3 = quantile(
      VirulenceFinder_distinct_gene_count,
      0.75,
      na.rm = TRUE
    ),
    min = min(VirulenceFinder_distinct_gene_count, na.rm = TRUE),
    max = max(VirulenceFinder_distinct_gene_count, na.rm = TRUE),
    .groups = "drop"
  )

write_tsv(rep_summary, out_stats)

dat_plot <- dat %>%
  mutate(
    Analysis_Group = factor(Analysis_Group, levels = group_levels)
  )

pB <- ggplot(
  dat_plot,
  aes(
    x = Analysis_Group,
    y = VirulenceFinder_distinct_gene_count,
    fill = Analysis_Group
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.28,
    color = "grey35",
    linewidth = 0.35
  ) +
  geom_boxplot(
    width = 0.20,
    outlier.shape = NA,
    alpha = 0.75,
    linewidth = 0.35
  ) +
  geom_jitter(
    width = 0.09,
    height = 0,
    size = 0.9,
    alpha = 0.42
  ) +
  labs(
    x = NULL,
    y = "Distinct virulence genes per isolate"
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 18,
      hjust = 1
    ),
    plot.margin = margin(6, 6, 4, 10)
  )

# -----------------------------
# Panel C: curated heatmap
# Tree-tip order
# -----------------------------

tip_order <- tr$tip.label

# If tree labels are internal IDs rather than public accessions, stop clearly.
matched <- intersect(tip_order, dat$Experiment_Accession)

if (length(matched) < 180) {
  stop(
    "Tree tip labels do not sufficiently match Experiment_Accession. ",
    "Matched only ", length(matched), "/189."
  )
}

tip_order <- tip_order[tip_order %in% dat$Experiment_Accession]

heat <- long_markers %>%
  filter(Experiment_Accession %in% tip_order) %>%
  mutate(
    Experiment_Accession = factor(
      Experiment_Accession,
      levels = tip_order
    )
  )

# Reverse marker order so first conceptual block appears at top
heat <- heat %>%
  mutate(
    Marker = factor(
      as.character(Marker),
      levels = rev(marker_order)
    )
  )

pC <- ggplot(
  heat,
  aes(
    x = Experiment_Accession,
    y = Marker,
    fill = factor(present)
  )
) +
  geom_tile(
    linewidth = 0.05,
    color = "white"
  ) +
  scale_fill_manual(
    values = c("0" = "white", "1" = "black"),
    labels = c("Absent", "Present"),
    name = NULL
  ) +
  labs(
    x = "Isolates ordered by core-genome phylogeny",
    y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top",
    plot.margin = margin(3, 6, 4, 6)
  )

# -----------------------------
# Heatmap annotation strips
# -----------------------------

ann <- dat %>%
  filter(Experiment_Accession %in% tip_order) %>%
  select(
    Experiment_Accession,
    Analysis_Group,
    Phylogroup
  ) %>%
  mutate(
    Experiment_Accession = factor(
      Experiment_Accession,
      levels = tip_order
    )
  )

phylo_palette <- c(
  "A" = "#E76F51",
  "B1" = "#F4A261",
  "B2" = "#9CA83A",
  "C" = "#52B788",
  "cladeI" = "#2A9D8F",
  "D" = "#3A86C8",
  "E" = "#5778C8",
  "F" = "#9B6DCA",
  "G" = "#D05C9D"
)

pAnn1 <- ggplot(
  ann,
  aes(
    x = Experiment_Accession,
    y = 1,
    fill = Phylogroup
  )
) +
  geom_tile() +
  scale_fill_manual(
    values = phylo_palette,
    na.value = "grey85"
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Phylogroup"
  ) +
  theme_void(base_size = 8) +
  theme(
    legend.position = "right",
    plot.margin = margin(0, 6, 0, 6)
  )

pAnn2 <- ggplot(
  ann,
  aes(
    x = Experiment_Accession,
    y = 1,
    fill = Analysis_Group
  )
) +
  geom_tile() +
  labs(
    x = NULL,
    y = NULL,
    fill = "Collection"
  ) +
  theme_void(base_size = 8) +
  theme(
    legend.position = "right",
    plot.margin = margin(0, 6, 0, 6)
  )

heat_panel <- plot_grid(
  pAnn1,
  pAnn2,
  pC,
  ncol = 1,
  rel_heights = c(0.35, 0.35, 6),
  align = "v",
  axis = "lr"
)

top_panel <- plot_grid(
  pA,
  pB,
  nrow = 1,
  rel_widths = c(1.75, 0.85),
  labels = c("A", "B"),
  label_size = 13,
  label_fontface = "bold"
)

final_plot <- plot_grid(
  top_panel,
  heat_panel,
  ncol = 1,
  rel_heights = c(1.0, 1.28),
  labels = c("", "C"),
  label_size = 13,
  label_fontface = "bold"
)

ggsave(
  out_pdf,
  final_plot,
  width = 14,
  height = 10.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  out_png,
  final_plot,
  width = 14,
  height = 10.5,
  units = "in",
  dpi = 600
)

cat("\nDONE\n")
cat("PDF :", out_pdf, "\n")
cat("PNG :", out_png, "\n")
cat("TSV :", out_prev, "\n")
cat("TSV :", out_stats, "\n")
