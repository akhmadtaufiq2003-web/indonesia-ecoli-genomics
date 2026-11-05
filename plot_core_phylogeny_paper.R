#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggnewscale)
  library(dplyr)
  library(readr)
  library(scales)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

tree_file <- path.expand(get_arg(
  "--tree",
  "~/THESIS_WGS/19_pangenome_189/bactopia-runs/pangenome-20261007-212807/core-genome.treefile"
))

meta_file <- path.expand(get_arg(
  "--meta",
  "~/THESIS_WGS/00_metadata/tree_annotation_189.tsv"
))

out_prefix <- path.expand(get_arg(
  "--out_prefix",
  "~/THESIS_WGS/00_metadata/core_genome_phylogeny_paper"
))

labels_file <- get_arg("--labels", NA)

if (!is.na(labels_file)) {
  labels_file <- path.expand(labels_file)
}

top_n_st <- as.integer(get_arg("--top_n_st", 8))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", 6))
open_angle <- as.numeric(get_arg("--open_angle", 22))

out_png <- paste0(out_prefix, ".png")
out_pdf <- paste0(out_prefix, ".pdf")

tree <- read.tree(tree_file)
tree <- ladderize(tree)

meta <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  mutate(
    Experiment_Accession = as.character(Experiment_Accession),
    Master_ID = as.character(Master_ID),
    Analysis_Group = as.character(Analysis_Group),
    Phylogroup = as.character(Phylogroup),
    ST = as.character(ST),
    Serotype = as.character(Serotype)
  )

required <- c(
  "Experiment_Accession",
  "Master_ID",
  "Analysis_Group",
  "Phylogroup",
  "ST",
  "Serotype"
)

missing_cols <- setdiff(required, names(meta))

if (length(missing_cols) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

stopifnot(
  length(tree$tip.label) == nrow(meta),
  setequal(tree$tip.label, meta$Experiment_Accession)
)

meta <- meta %>%
  mutate(label = Experiment_Accession) %>%
  slice(match(tree$tip.label, label))

top_st <- meta %>%
  filter(
    !is.na(ST),
    ST != "",
    ST != "-"
  ) %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

meta <- meta %>%
  mutate(
    Major_ST = case_when(
      ST %in% top_st ~ paste0("ST", ST),
      ST == "-" | ST == "" | is.na(ST) ~ "Unassigned",
      TRUE ~ "Other ST"
    )
  )

top_serotype <- meta %>%
  filter(
    !is.na(Serotype),
    Serotype != "",
    Serotype != "-"
  ) %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

meta <- meta %>%
  mutate(
    Major_Serotype = case_when(
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    )
  )

selected_ids <- character()

if (!is.na(labels_file) && file.exists(labels_file)) {
  selected_ids <- scan(
    labels_file,
    what = character(),
    quiet = TRUE
  )
}

meta <- meta %>%
  mutate(
    Display_Label = if_else(
      label %in% selected_ids,
      paste0(
        Master_ID,
        " | ",
        ifelse(ST == "-", "ST?", paste0("ST", ST)),
        " | ",
        Serotype
      ),
      NA_character_
    )
  )

phylo_cols <- c(
  "A"      = "#EF6A67",
  "B1"     = "#E59B25",
  "B2"     = "#8FA63A",
  "C"      = "#32B96D",
  "D"      = "#26A6C4",
  "E"      = "#5589D8",
  "F"      = "#A86AD1",
  "G"      = "#E6509A",
  "cladeI" = "#777777"
)

unknown_phy <- setdiff(
  unique(meta$Phylogroup),
  names(phylo_cols)
)

if (length(unknown_phy) > 0) {
  extra <- hue_pal()(length(unknown_phy))
  names(extra) <- unknown_phy
  phylo_cols <- c(phylo_cols, extra)
}

clinical_shapes <- c(
  "Bloodstream/invasive" = 21,
  "Intestinal carriage" = 24
)

major_st_levels <- unique(meta$Major_ST)

major_st_main <- setdiff(
  major_st_levels,
  c("Other ST", "Unassigned")
)

st_cols <- hue_pal(
  h = c(210, 30),
  c = 80,
  l = 60
)(max(1, length(major_st_main)))

names(st_cols) <- major_st_main

st_cols <- c(
  st_cols,
  "Other ST" = "#E0E0E0",
  "Unassigned" = "#969696"
)

sero_main <- setdiff(
  unique(meta$Major_Serotype),
  "Other / untyped"
)

sero_cols <- hue_pal(
  h = c(280, 40),
  c = 55,
  l = 75
)(max(1, length(sero_main)))

names(sero_cols) <- sero_main

sero_cols <- c(
  sero_cols,
  "Other / untyped" = "#EEEEEE"
)

find_monophyletic_node <- function(tree, tips) {

  if (length(tips) < 2) return(NA_integer_)

  node <- getMRCA(tree, tips)

  if (is.null(node) || is.na(node)) {
    return(NA_integer_)
  }

  clade_tips <- extract.clade(
    tree,
    node
  )$tip.label

  if (setequal(
    sort(clade_tips),
    sort(tips)
  )) {
    return(node)
  }

  NA_integer_
}

phy_nodes <- list()

for (pg in unique(meta$Phylogroup)) {

  tips <- meta$label[
    meta$Phylogroup == pg
  ]

  node <- find_monophyletic_node(
    tree,
    tips
  )

  if (!is.na(node)) {
    phy_nodes[[pg]] <- node
  }
}

p <- ggtree(
  tree,
  layout = "fan",
  open.angle = open_angle,
  linewidth = 0.35,
  color = "#303030"
)

for (pg in names(phy_nodes)) {

  node <- phy_nodes[[pg]]

  p <- p +
    geom_hilight(
      node = node,
      fill = phylo_cols[[pg]],
      alpha = 0.12,
      extend = 0.025
    )

  p <- p +
    geom_cladelab(
      node = node,
      label = pg,
      color = phylo_cols[[pg]],
      fontsize = 4.2,
      fontface = "bold",
      offset = 0.018,
      offset.text = 0.008,
      barsize = 0.45,
      align = TRUE
    )
}

meta_attach <- meta %>%
  select(
    label,
    Master_ID,
    Analysis_Group,
    Phylogroup,
    ST,
    Serotype,
    Major_ST,
    Major_Serotype,
    Display_Label
  )

p <- p %<+% meta_attach

p <- p +
  geom_tippoint(
    aes(
      shape = Analysis_Group,
      fill = Phylogroup
    ),
    size = 2.2,
    stroke = 0.35,
    color = "#222222"
  ) +
  scale_shape_manual(
    name = "Clinical group",
    values = clinical_shapes
  ) +
  scale_fill_manual(
    name = "Phylogroup",
    values = phylo_cols
  )

if (length(selected_ids) > 0) {

  p <- p +
    geom_tiplab(
      aes(label = Display_Label),
      size = 2.5,
      offset = 0.006,
      linesize = 0.25,
      linetype = "dashed",
      na.rm = TRUE
    )
}

st_track <- data.frame(
  Major_ST = meta$Major_ST,
  row.names = meta$label
)

sero_track <- data.frame(
  Serotype = meta$Major_Serotype,
  row.names = meta$label
)

p <- p + ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  st_track,
  offset = 0.02,
  width = 0.045,
  colnames = FALSE,
  color = "white",
  font.size = 2
) +
  scale_fill_manual(
    name = "Major sequence type",
    values = st_cols
  )

p <- p + ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  sero_track,
  offset = 0.006,
  width = 0.040,
  colnames = FALSE,
  color = "white",
  font.size = 2
) +
  scale_fill_manual(
    name = "Major serotype",
    values = sero_cols
  )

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
      "Colored sectors indicate strictly monophyletic Clermont phylogroups. Outer tracks show major sequence type and serotype."
  ) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(
      face = "bold",
      size = 10
    ),
    legend.text = element_text(
      size = 8
    ),
    legend.key.size = unit(
      0.45,
      "cm"
    ),
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0
    ),
    plot.subtitle = element_text(
      size = 10.5,
      color = "#333333"
    ),
    plot.caption = element_text(
      size = 8.5,
      color = "#555555",
      hjust = 0
    ),
    plot.margin = margin(
      20,
      30,
      20,
      20
    )
  )

ggsave(
  out_png,
  p,
  width = 16,
  height = 13,
  dpi = 400,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  out_pdf,
  p,
  width = 16,
  height = 13,
  bg = "white",
  limitsize = FALSE
)

cat("\nPNG:\n", out_png, "\n")
cat("\nPDF:\n", out_pdf, "\n")
