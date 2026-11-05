library(ape)
library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(dplyr)
library(readr)

root <- path.expand("~/THESIS_WGS")

tree_file <- file.path(
  root,
  "19_pangenome_189/bactopia-runs/pangenome-20261007-212807/core-genome.treefile"
)

meta_file <- file.path(
  root,
  "00_metadata/tree_annotation_189.tsv"
)

out_png <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v4.png"
)

out_pdf <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v4.pdf"
)

# ============================================================
# DATA
# ============================================================

tree <- read.tree(tree_file)

meta <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  mutate(
    ST = as.character(ST),
    label = Experiment_Accession
  )

stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$label))

# ============================================================
# REDUCE ST COMPLEXITY
# ============================================================

major_st <- c(
  "131",
  "216",
  "405",
  "48",
  "38"
)

meta <- meta %>%
  mutate(
    ST_group = case_when(
      ST == "-" ~ "Unassigned",
      ST %in% major_st ~ paste0("ST", ST),
      TRUE ~ "Other ST"
    )
  )

# ============================================================
# SELECTED LABELS
# ============================================================

selected <- meta %>%
  filter(
    Master_ID %in% c(
      "ECI_005",
      "ECI_068",
      "ECI_099",
      "ECI_154"
    )
  ) %>%
  transmute(
    label,
    display_label = paste0(
      Master_ID,
      " | ",
      ifelse(ST == "-", "ST?", paste0("ST", ST))
    )
  )

# ============================================================
# DATA PER TRACK
# ============================================================

clinical <- meta %>%
  transmute(
    label,
    value = Analysis_Group,
    x = 1
  )

phylo <- meta %>%
  transmute(
    label,
    value = Phylogroup,
    x = 1
  )

st <- meta %>%
  transmute(
    label,
    value = ST_group,
    x = 1
  )

# ============================================================
# BASE FAN TREE
# ============================================================

p <- ggtree(
  tree,
  layout = "fan",
  open.angle = 12,
  linewidth = 0.28
)

# ============================================================
# TRACK 1 — CLINICAL GROUP
# ============================================================

p <- p +
  geom_fruit(
    data = clinical,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = x,
      fill = value
    ),
    offset = 0.02,
    pwidth = 0.035,
    width = 0.85,
    color = NA
  ) +
  scale_fill_manual(
    name = "Clinical group",
    values = c(
      "Bloodstream/invasive" = "#D55E00",
      "Intestinal carriage" = "#0072B2"
    )
  )

# ============================================================
# TRACK 2 — PHYLOGROUP
# ============================================================

p <- p +
  new_scale_fill() +
  geom_fruit(
    data = phylo,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = x,
      fill = value
    ),
    offset = 0.006,
    pwidth = 0.035,
    width = 0.85,
    color = NA
  ) +
  scale_fill_brewer(
    name = "Phylogroup",
    palette = "Set1"
  )

# ============================================================
# TRACK 3 — MAJOR ST
# ============================================================

p <- p +
  new_scale_fill() +
  geom_fruit(
    data = st,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = x,
      fill = value
    ),
    offset = 0.006,
    pwidth = 0.035,
    width = 0.85,
    color = NA
  ) +
  scale_fill_brewer(
    name = "Major ST",
    palette = "Set2"
  )

# ============================================================
# SELECTED ISOLATES
# ============================================================

p <- p %<+% selected +
  geom_tiplab(
    aes(label = display_label),
    size = 2.2,
    offset = 0.004,
    na.rm = TRUE,
    linesize = 0.3
  )

# ============================================================
# FORMATTING
# ============================================================

p <- p +
  labs(
    title = expression(
      "Core-genome phylogeny of 189 " *
      italic("Escherichia coli") *
      " isolates"
    ),
    subtitle =
      "Panaroo core-genome alignment; IQ-TREE maximum-likelihood phylogeny",
    caption =
      "Tracks from inner to outer: clinical group, phylogroup, and major sequence type."
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(
      face = "bold",
      size = 9
    ),
    legend.text = element_text(
      size = 8
    ),
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    plot.subtitle = element_text(
      size = 10
    ),
    plot.caption = element_text(
      size = 8,
      hjust = 0
    ),
    plot.margin = margin(
      12, 12, 12, 12
    )
  )

# ============================================================
# EXPORT
# ============================================================

ggsave(
  out_png,
  p,
  width = 14,
  height = 12,
  dpi = 350,
  limitsize = FALSE
)

ggsave(
  out_pdf,
  p,
  width = 14,
  height = 12,
  limitsize = FALSE
)

cat("\nSaved:\n")
cat(out_png, "\n")
cat(out_pdf, "\n")
