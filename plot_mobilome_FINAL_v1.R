#!/usr/bin/env Rscript

# =============================================================================
# FINAL MOBILOME FIGURE v1
# 189 E. coli isolates
#
# Panel A: plasmid-associated ARG burden by collection
# Panel B: major ST plasmid-associated ARG burden
# Panel C: curated ARG localization (% plasmid vs chromosome)
# Panel D: curated ARG–replicon same-contig co-localization heatmap
#
# Notes:
# - Descriptive only; no inferential p-values.
# - "Plasmid-associated" is predicted from MOB-recon short-read contig
#   classification and should not be interpreted as definitive plasmid location.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(scales)
  library(cowplot)
  library(grid)
})

# -------------------------------------------------------------------------
# Paths
# -------------------------------------------------------------------------

ROOT <- path.expand("~/THESIS_WGS")

INDIR <- file.path(
  ROOT,
  "24_mobilome_189",
  "final_mobilome_analysis_v1"
)

EXPLORATORY <- file.path(
  ROOT,
  "24_mobilome_189",
  "amr_mob_exploratory_v2"
)

OUTDIR <- file.path(
  ROOT,
  "24_mobilome_189",
  "figures"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

ISO_FILE <- file.path(
  EXPLORATORY,
  "isolate_plasmid_ARG_burden.tsv"
)

PANEL_B_FILE <- file.path(
  INDIR,
  "panelB_major_ST_burden.tsv"
)

PANEL_C_FILE <- file.path(
  INDIR,
  "panelC_curated_ARG_localization.tsv"
)

PANEL_D_FILE <- file.path(
  INDIR,
  "panelD_ARG_replicon_matrix.tsv"
)

OUT_PNG <- file.path(
  OUTDIR,
  "Figure_mobilome_FINAL_v1.png"
)

OUT_PDF <- file.path(
  OUTDIR,
  "Figure_mobilome_FINAL_v1.pdf"
)

# -------------------------------------------------------------------------
# Read data
# -------------------------------------------------------------------------

iso <- read_tsv(
  ISO_FILE,
  show_col_types = FALSE
)

panel_b <- read_tsv(
  PANEL_B_FILE,
  show_col_types = FALSE
)

panel_c <- read_tsv(
  PANEL_C_FILE,
  show_col_types = FALSE
)

panel_d <- read_tsv(
  PANEL_D_FILE,
  show_col_types = FALSE
)

# -------------------------------------------------------------------------
# Palettes
# -------------------------------------------------------------------------

collection_palette <- c(
  "Bloodstream/invasive" = "#C95A5A",
  "Intestinal carriage" = "#2A9D8F"
)

arg_group_palette <- c(
  "β-lactam" = "#D55E00",
  "Quinolone" = "#0072B2",
  "Aminoglycoside" = "#CC79A7",
  "Folate pathway" = "#009E73",
  "Tetracycline" = "#E69F00",
  "Macrolide/Lincosamide" = "#56B4E9",
  "Other" = "#666666"
)

# -------------------------------------------------------------------------
# Panel A
# -------------------------------------------------------------------------

iso <- iso %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = c(
        "Bloodstream/invasive",
        "Intestinal carriage"
      )
    )
  )

stats_a <- iso %>%
  group_by(Analysis_Group) %>%
  summarise(
    n = n(),
    median = median(n_distinct_plasmid_ARGs, na.rm = TRUE),
    q1 = quantile(n_distinct_plasmid_ARGs, 0.25, na.rm = TRUE),
    q3 = quantile(n_distinct_plasmid_ARGs, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

pA <- ggplot(
  iso,
  aes(
    x = Analysis_Group,
    y = n_distinct_plasmid_ARGs,
    fill = Analysis_Group
  )
) +
  geom_violin(
    width = 0.80,
    alpha = 0.28,
    color = NA,
    trim = TRUE
  ) +
  geom_boxplot(
    width = 0.24,
    outlier.shape = NA,
    alpha = 0.90,
    linewidth = 0.42
  ) +
  geom_jitter(
    width = 0.11,
    size = 0.78,
    alpha = 0.38,
    color = "grey20"
  ) +
  geom_text(
    data = stats_a,
    aes(
      x = Analysis_Group,
      y = q3 + 3.2,
      label = paste0(
        "Median ",
        median,
        "\nIQR ",
        q1,
        "–",
        q3
      )
    ),
    inherit.aes = FALSE,
    size = 2.30,
    lineheight = 0.88,
    vjust = 0
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.03, 0.18))
  ) +
  labs(
    x = NULL,
    y = "Distinct predicted plasmid-associated ARGs"
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      size = 8.3,
      margin = margin(t = 4)
    ),
    axis.text.y = element_text(size = 8.0),
    axis.title.y = element_text(
      size = 8.8,
      margin = margin(r = 7)
    ),
    plot.margin = margin(8, 8, 8, 8)
  )

# -------------------------------------------------------------------------
# Panel B
# Major ST burden
# -------------------------------------------------------------------------

panel_b <- panel_b %>%
  filter(
    ST != "-",
    !is.na(ST)
  ) %>%
  mutate(
    ST_label = paste0("ST", ST)
  ) %>%
  arrange(
    median_plasmid_ARGs,
    n_isolates
  ) %>%
  mutate(
    ST_label = factor(
      ST_label,
      levels = ST_label
    )
  )

pB <- ggplot(
  panel_b,
  aes(
    y = ST_label,
    x = median_plasmid_ARGs
  )
) +
  geom_segment(
    aes(
      x = Q1_plasmid_ARGs,
      xend = Q3_plasmid_ARGs,
      yend = ST_label
    ),
    linewidth = 1.3,
    lineend = "round",
    color = "grey70"
  ) +
  geom_point(
    aes(
      size = n_isolates,
      fill = median_plasmid_ARGs
    ),
    shape = 21,
    stroke = 0.35,
    color = "grey20"
  ) +
  geom_text(
    aes(
      x = Q3_plasmid_ARGs + 0.55,
      label = paste0(
        "n=", n_isolates,
        " | ", round(pct_with_any_plasmid_ARG, 0), "%"
      )
    ),
    hjust = 0,
    size = 2.15,
    color = "grey30"
  ) +
  scale_size_continuous(
    range = c(2.6, 5.6),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "grey25",
    guide = "none"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.03, 0.23))
  ) +
  labs(
    x = "Median predicted plasmid-associated ARG burden",
    y = NULL
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    axis.text.y = element_text(
      size = 8.0,
      face = "bold"
    ),
    axis.text.x = element_text(size = 8.0),
    axis.title.x = element_text(
      size = 8.5,
      margin = margin(t = 6)
    ),
    plot.margin = margin(8, 8, 8, 8)
  )

# -------------------------------------------------------------------------
# Panel C
# ARG localization
# -------------------------------------------------------------------------

panel_c <- panel_c %>%
  mutate(
    plasmid_fraction = pct_hits_plasmid_associated / 100,
    chromosome_fraction = 1 - plasmid_fraction
  ) %>%
  arrange(
    ARG_group,
    plasmid_fraction
  ) %>%
  mutate(
    AMR_gene = factor(
      AMR_gene,
      levels = unique(AMR_gene)
    )
  )

panel_c_long <- bind_rows(
  panel_c %>%
    transmute(
      ARG_group,
      AMR_gene,
      Location = "Predicted plasmid-associated",
      Fraction = plasmid_fraction,
      n_isolates_plasmid_associated
    ),
  panel_c %>%
    transmute(
      ARG_group,
      AMR_gene,
      Location = "Predicted chromosome-associated",
      Fraction = chromosome_fraction,
      n_isolates_plasmid_associated
    )
)

location_palette <- c(
  "Predicted plasmid-associated" = "#B55252",
  "Predicted chromosome-associated" = "#D9D9D9"
)

pC <- ggplot(
  panel_c_long,
  aes(
    x = Fraction,
    y = AMR_gene,
    fill = Location
  )
) +
  geom_col(
    width = 0.72
  ) +
  geom_point(
    data = panel_c,
    aes(
      x = plasmid_fraction,
      y = AMR_gene,
      color = ARG_group
    ),
    inherit.aes = FALSE,
    size = 1.8
  ) +
  scale_fill_manual(
    values = location_palette,
    name = NULL
  ) +
  scale_color_manual(
    values = arg_group_palette,
    name = "ARG group"
  ) +
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  labs(
    x = "Fraction of AMR hits",
    y = NULL
  ) +
  theme_classic(base_size = 9.2) +
  theme(
    axis.text.y = element_text(
      size = 7.0,
      face = "italic"
    ),
    axis.text.x = element_text(size = 7.8),
    axis.title.x = element_text(
      size = 8.4,
      margin = margin(t = 5)
    ),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7.2),
    legend.title = element_text(size = 7.4),
    legend.key.height = unit(0.32, "cm"),
    legend.key.width = unit(0.48, "cm"),
    plot.margin = margin(8, 8, 4, 8)
  ) +
  guides(
    fill = guide_legend(
      order = 1,
      nrow = 1,
      byrow = TRUE
    ),
    color = guide_legend(
      order = 2,
      nrow = 1,
      byrow = TRUE
    )
  )

# -------------------------------------------------------------------------
# Panel D
# ARG–replicon same-contig heatmap
# -------------------------------------------------------------------------

rep_cols <- setdiff(
  names(panel_d),
  c("ARG_group", "AMR_gene")
)

panel_d_long <- panel_d %>%
  tidyr::pivot_longer(
    cols = all_of(rep_cols),
    names_to = "replicon_type",
    values_to = "n_associations"
  ) %>%
  filter(
    n_associations > 0
  )

# Order genes and replicons by total association count
gene_order <- panel_d_long %>%
  group_by(AMR_gene) %>%
  summarise(total = sum(n_associations), .groups = "drop") %>%
  arrange(total) %>%
  pull(AMR_gene)

rep_order <- panel_d_long %>%
  group_by(replicon_type) %>%
  summarise(total = sum(n_associations), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(replicon_type)

panel_d_long <- panel_d_long %>%
  mutate(
    AMR_gene = factor(
      AMR_gene,
      levels = gene_order
    ),
    replicon_type = factor(
      replicon_type,
      levels = rep_order
    )
  )

pD <- ggplot(
  panel_d_long,
  aes(
    x = replicon_type,
    y = AMR_gene
  )
) +
  geom_tile(
    aes(fill = n_associations),
    color = "white",
    linewidth = 0.25
  ) +
  geom_text(
    aes(label = n_associations),
    size = 2.35,
    color = "grey15"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "grey30",
    name = "Same-contig\nassociations"
  ) +
  labs(
    x = "MOB-recon replicon type",
    y = NULL
  ) +
  theme_classic(base_size = 9.2) +
  theme(
    axis.text.x = element_text(
      angle = 55,
      hjust = 1,
      vjust = 1,
      size = 7.0
    ),
    axis.text.y = element_text(
      size = 7.4,
      face = "italic"
    ),
    axis.title.x = element_text(
      size = 8.4,
      margin = margin(t = 6)
    ),
    legend.position = "right",
    legend.title = element_text(size = 7.6),
    legend.text = element_text(size = 7.2),
    plot.margin = margin(8, 8, 8, 8)
  )

# -------------------------------------------------------------------------
# Assemble
# -------------------------------------------------------------------------

top_row <- plot_grid(
  pA,
  pB,
  labels = c("A", "B"),
  label_size = 13,
  label_fontface = "bold",
  label_x = c(-0.012, -0.012),
  label_y = c(1.015, 1.015),
  rel_widths = c(0.82, 1.18),
  align = "hv"
)

bottom_row <- plot_grid(
  pC,
  pD,
  labels = c("C", "D"),
  label_size = 13,
  label_fontface = "bold",
  label_x = c(-0.012, -0.012),
  label_y = c(1.015, 1.015),
  rel_widths = c(0.95, 1.05),
  align = "hv"
)

final_plot <- plot_grid(
  top_row,
  bottom_row,
  ncol = 1,
  rel_heights = c(0.90, 1.25)
)

# -------------------------------------------------------------------------
# Save
# -------------------------------------------------------------------------

ggsave(
  OUT_PNG,
  final_plot,
  width = 15.8,
  height = 11.7,
  dpi = 600,
  bg = "white"
)

ggsave(
  OUT_PDF,
  final_plot,
  width = 15.8,
  height = 11.7,
  device = cairo_pdf,
  bg = "white"
)

cat("DONE\n")
cat("PNG:", OUT_PNG, "\n")
cat("PDF:", OUT_PDF, "\n")
