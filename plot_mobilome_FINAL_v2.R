#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(scales)
  library(cowplot)
  library(grid)
  library(tidyr)
})

ROOT <- path.expand("~/THESIS_WGS")
INDIR <- file.path(ROOT, "24_mobilome_189", "final_mobilome_analysis_v1")
EXPLORATORY <- file.path(ROOT, "24_mobilome_189", "amr_mob_exploratory_v2")
OUTDIR <- file.path(ROOT, "24_mobilome_189", "figures")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

ISO_FILE <- file.path(EXPLORATORY, "isolate_plasmid_ARG_burden.tsv")
PANEL_B_FILE <- file.path(INDIR, "panelB_major_ST_burden.tsv")
PANEL_C_FILE <- file.path(INDIR, "panelC_curated_ARG_localization.tsv")
PANEL_D_FILE <- file.path(INDIR, "panelD_ARG_replicon_matrix.tsv")

OUT_PNG <- file.path(OUTDIR, "Figure_mobilome_FINAL_v2.png")
OUT_PDF <- file.path(OUTDIR, "Figure_mobilome_FINAL_v2.pdf")

iso <- read_tsv(ISO_FILE, show_col_types = FALSE)
panel_b <- read_tsv(PANEL_B_FILE, show_col_types = FALSE)
panel_c <- read_tsv(PANEL_C_FILE, show_col_types = FALSE)
panel_d <- read_tsv(PANEL_D_FILE, show_col_types = FALSE)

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

# ---------------- Panel A ----------------
iso <- iso %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = c("Bloodstream/invasive", "Intestinal carriage")
    )
  )

stats_a <- iso %>%
  group_by(Analysis_Group) %>%
  summarise(
    median = median(n_distinct_plasmid_ARGs, na.rm = TRUE),
    q1 = quantile(n_distinct_plasmid_ARGs, 0.25, na.rm = TRUE),
    q3 = quantile(n_distinct_plasmid_ARGs, 0.75, na.rm = TRUE),
    ymax = max(n_distinct_plasmid_ARGs, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label_y = ymax + 1.25)

pA <- ggplot(iso, aes(Analysis_Group, n_distinct_plasmid_ARGs, fill = Analysis_Group)) +
  geom_violin(width = 0.72, alpha = 0.28, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.90, linewidth = 0.45) +
  geom_jitter(width = 0.095, size = 0.76, alpha = 0.35, color = "grey25") +
  geom_text(
    data = stats_a,
    aes(
      x = Analysis_Group, y = label_y,
      label = paste0("Median ", median, "\nIQR ", q1, "–", q3)
    ),
    inherit.aes = FALSE,
    size = 2.45,
    lineheight = 0.92,
    vjust = 0
  ) +
  scale_fill_manual(values = collection_palette, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.16))) +
  labs(x = NULL, y = "Distinct predicted plasmid-associated ARGs") +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 8.5, margin = margin(t = 4)),
    axis.text.y = element_text(size = 8.2),
    axis.title.y = element_text(size = 9.0, margin = margin(r = 7)),
    plot.margin = margin(8, 10, 8, 8)
  )

# ---------------- Panel B ----------------
panel_b <- panel_b %>%
  filter(ST != "-", !is.na(ST)) %>%
  mutate(ST_label = paste0("ST", ST)) %>%
  arrange(median_plasmid_ARGs, n_isolates) %>%
  mutate(ST_label = factor(ST_label, levels = ST_label))

right_x <- max(panel_b$Q3_plasmid_ARGs, na.rm = TRUE) + 1.0

pB <- ggplot(panel_b, aes(y = ST_label, x = median_plasmid_ARGs)) +
  geom_segment(
    aes(x = Q1_plasmid_ARGs, xend = Q3_plasmid_ARGs, yend = ST_label),
    linewidth = 1.25, lineend = "round", color = "grey72"
  ) +
  geom_point(
    aes(size = n_isolates, fill = median_plasmid_ARGs),
    shape = 21, stroke = 0.4, color = "grey25"
  ) +
  geom_text(
    aes(
      x = right_x,
      label = paste0("n=", n_isolates, " | ", round(pct_with_any_plasmid_ARG), "%")
    ),
    hjust = 0, size = 2.2, color = "grey35"
  ) +
  scale_size_continuous(range = c(2.6, 5.6), guide = "none") +
  scale_fill_gradient(low = "white", high = "grey25", guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.19))) +
  coord_cartesian(clip = "off") +
  labs(x = "Median predicted plasmid-associated ARG burden", y = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 8.2, face = "bold"),
    axis.text.x = element_text(size = 8.1),
    axis.title.x = element_text(size = 8.7, margin = margin(t = 6)),
    plot.margin = margin(8, 25, 8, 8)
  )

# ---------------- Panel C ----------------
group_order <- c(
  "β-lactam", "Quinolone", "Aminoglycoside",
  "Folate pathway", "Tetracycline",
  "Macrolide/Lincosamide", "Other"
)

panel_c <- panel_c %>%
  mutate(
    ARG_group = factor(ARG_group, levels = group_order),
    plasmid_fraction = pct_hits_plasmid_associated / 100,
    chromosome_fraction = 1 - plasmid_fraction
  ) %>%
  arrange(ARG_group, plasmid_fraction) %>%
  mutate(AMR_gene = factor(AMR_gene, levels = unique(AMR_gene)))

panel_c_long <- bind_rows(
  panel_c %>% transmute(
    ARG_group, AMR_gene,
    Location = "Predicted plasmid-associated",
    Fraction = plasmid_fraction
  ),
  panel_c %>% transmute(
    ARG_group, AMR_gene,
    Location = "Predicted chromosome-associated",
    Fraction = chromosome_fraction
  )
)

location_palette <- c(
  "Predicted plasmid-associated" = "#B55252",
  "Predicted chromosome-associated" = "#D9D9D9"
)

pC <- ggplot(panel_c_long, aes(Fraction, AMR_gene, fill = Location)) +
  geom_col(width = 0.70) +
  geom_point(
    data = panel_c,
    aes(x = plasmid_fraction, y = AMR_gene, color = ARG_group),
    inherit.aes = FALSE,
    size = 1.65
  ) +
  scale_fill_manual(values = location_palette, name = NULL) +
  scale_color_manual(values = arg_group_palette, name = "ARG group", drop = FALSE) +
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    breaks = c(0, .25, .5, .75, 1),
    expand = c(0, 0)
  ) +
  labs(x = "Fraction of AMR hits", y = NULL) +
  theme_classic(base_size = 9.6) +
  theme(
    axis.text.y = element_text(size = 7.2, face = "italic"),
    axis.text.x = element_text(size = 7.9),
    axis.title.x = element_text(size = 8.6, margin = margin(t = 5)),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7.1),
    legend.title = element_text(size = 7.3),
    legend.key.height = unit(0.28, "cm"),
    legend.key.width = unit(0.44, "cm"),
    plot.margin = margin(8, 10, 3, 8)
  ) +
  guides(
    fill = guide_legend(order = 1, nrow = 1, byrow = TRUE),
    color = guide_legend(order = 2, nrow = 1, byrow = TRUE)
  )

# ---------------- Panel D ----------------
rep_cols <- setdiff(names(panel_d), c("ARG_group", "AMR_gene"))

panel_d_long <- panel_d %>%
  pivot_longer(
    cols = all_of(rep_cols),
    names_to = "replicon_type",
    values_to = "n_associations"
  )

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
    AMR_gene = factor(AMR_gene, levels = gene_order),
    replicon_type = factor(replicon_type, levels = rep_order)
  )

pD <- ggplot(panel_d_long, aes(replicon_type, AMR_gene)) +
  geom_tile(
    aes(fill = n_associations),
    color = "white",
    linewidth = 0.35
  ) +
  geom_text(
    data = panel_d_long %>% filter(n_associations > 0),
    aes(label = n_associations),
    size = 2.45,
    color = "grey15"
  ) +
  scale_fill_gradient(
    low = "#F7F7F7",
    high = "#5C5C5C",
    name = "Same-contig\nassociations"
  ) +
  labs(x = "MOB-recon replicon type", y = NULL) +
  theme_classic(base_size = 9.6) +
  theme(
    axis.text.x = element_text(angle = 48, hjust = 1, vjust = 1, size = 7.3),
    axis.text.y = element_text(size = 7.6, face = "italic"),
    axis.title.x = element_text(size = 8.6, margin = margin(t = 6)),
    legend.position = "right",
    legend.title = element_text(size = 7.6),
    legend.text = element_text(size = 7.2),
    plot.margin = margin(8, 8, 8, 10)
  )

# ---------------- Assemble ----------------
top_row <- plot_grid(
  pA, pB,
  labels = c("A", "B"),
  label_size = 13.5,
  label_fontface = "bold",
  label_x = c(-0.01, -0.01),
  label_y = c(1.015, 1.015),
  rel_widths = c(0.80, 1.20),
  align = "hv"
)

bottom_row <- plot_grid(
  pC, pD,
  labels = c("C", "D"),
  label_size = 13.5,
  label_fontface = "bold",
  label_x = c(-0.01, -0.01),
  label_y = c(1.015, 1.015),
  rel_widths = c(1.00, 1.00),
  align = "hv"
)

final_plot <- plot_grid(
  top_row, bottom_row,
  ncol = 1,
  rel_heights = c(0.92, 1.18)
)

ggsave(
  OUT_PNG, final_plot,
  width = 15.8, height = 11.2, dpi = 600, bg = "white"
)

ggsave(
  OUT_PDF, final_plot,
  width = 15.8, height = 11.2,
  device = cairo_pdf, bg = "white"
)

cat("DONE\n")
cat("PNG:", OUT_PNG, "\n")
cat("PDF:", OUT_PDF, "\n")
