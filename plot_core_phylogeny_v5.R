library(ape)
library(ggplot2)
library(ggtree)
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
  "00_metadata/core_genome_phylogeny_v5.png"
)

out_pdf <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v5.pdf"
)

# ============================================================
# READ DATA
# ============================================================

tree <- read.tree(tree_file)

meta <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  mutate(
    ST = as.character(ST)
  )

stopifnot(
  length(tree$tip.label) == nrow(meta),
  setequal(tree$tip.label, meta$Experiment_Accession)
)

# ============================================================
# DEFINE MAJOR STs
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
# PREPARE ONE-COLUMN DATA FOR EACH TRACK
# ============================================================

clinical_df <- data.frame(
  Clinical_group = meta$Analysis_Group,
  row.names = meta$Experiment_Accession
)

phylogroup_df <- data.frame(
  Phylogroup = meta$Phylogroup,
  row.names = meta$Experiment_Accession
)

st_df <- data.frame(
  Major_ST = meta$ST_group,
  row.names = meta$Experiment_Accession
)

# ============================================================
# BASE TREE
# ============================================================

p <- ggtree(
  tree,
  layout = "circular",
  linewidth = 0.28
)

# ============================================================
# TRACK 1 — CLINICAL GROUP
# ============================================================

p <- gheatmap(
  p,
  clinical_df,
  offset = 0.015,
  width = 0.035,
  colnames = FALSE,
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

p <- p + ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  phylogroup_df,
  offset = 0.004,
  width = 0.035,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Phylogroup",
    values = c(
      "A"      = "#E69F00",
      "B1"     = "#56B4E9",
      "B2"     = "#009E73",
      "C"      = "#F0E442",
      "D"      = "#0072B2",
      "E"      = "#D55E00",
      "F"      = "#CC79A7",
      "G"      = "#999999",
      "cladeI" = "#000000"
    )
  )

# ============================================================
# TRACK 3 — MAJOR ST
# ============================================================

p <- p + ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  st_df,
  offset = 0.004,
  width = 0.035,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major sequence type",
    values = c(
      "ST131"      = "#332288",
      "ST216"      = "#88CCEE",
      "ST405"      = "#44AA99",
      "ST48"       = "#DDCC77",
      "ST38"       = "#CC6677",
      "Other ST"   = "#DDDDDD",
      "Unassigned" = "#777777"
    )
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
      "Annotation tracks, inner to outer: clinical group, phylogroup, and major sequence type."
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
      15, 20, 15, 15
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
