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

# ============================================================
# ARGUMENT PARSER
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)

  if (is.na(i) || i == length(args)) {
    return(default)
  }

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

labels_file <- get_arg(
  "--labels",
  "~/THESIS_WGS/00_metadata/tree_selected_labels.txt"
)

out_prefix <- path.expand(get_arg(
  "--out_prefix",
  "~/THESIS_WGS/00_metadata/core_genome_phylogeny_paper_final_v2"
))

top_n_st <- as.integer(
  get_arg("--top_n_st", 8)
)

top_n_serotype <- as.integer(
  get_arg("--top_n_serotype", 6)
)

open_angle <- as.numeric(
  get_arg("--open_angle", 28)
)

tip_label_size <- as.numeric(
  get_arg("--tip_label_size", 1.55)
)

plot_width <- as.numeric(
  get_arg("--width", 20)
)

plot_height <- as.numeric(
  get_arg("--height", 20)
)

dpi <- as.numeric(
  get_arg("--dpi", 450)
)

# ============================================================
# READ TREE
# ============================================================

tree <- read.tree(tree_file)
tree <- ladderize(tree)

# ============================================================
# READ METADATA
# ============================================================

meta_raw <- read_tsv(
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

missing_cols <- setdiff(
  required,
  names(meta_raw)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

if (
  length(tree$tip.label) != nrow(meta_raw) ||
  !setequal(tree$tip.label, meta_raw$Experiment_Accession)
) {
  stop(
    "Tree tips and metadata do not match."
  )
}

# ============================================================
# SELECTED ISOLATES
# ============================================================

selected_ids <- character(0)

if (
  !is.null(labels_file) &&
  file.exists(labels_file)
) {

  selected_ids <- readLines(
    labels_file,
    warn = FALSE
  )

  selected_ids <- trimws(selected_ids)

  selected_ids <- selected_ids[
    selected_ids != ""
  ]
}

# ============================================================
# TOP ST
# ============================================================

top_st <- meta_raw %>%
  filter(
    !is.na(ST),
    ST != "",
    ST != "-"
  ) %>%
  count(
    ST,
    sort = TRUE
  ) %>%
  slice_head(
    n = top_n_st
  ) %>%
  pull(ST)

# ============================================================
# TOP SEROTYPE
# ============================================================

top_serotype <- meta_raw %>%
  filter(
    !is.na(Serotype),
    Serotype != "",
    Serotype != "-"
  ) %>%
  count(
    Serotype,
    sort = TRUE
  ) %>%
  slice_head(
    n = top_n_serotype
  ) %>%
  pull(Serotype)

# ============================================================
# CLEAN METADATA
#
# IMPORTANT:
# "label" MUST be the first column for %<+%
# ============================================================

meta <- meta_raw %>%
  transmute(

    label = Experiment_Accession,

    Master_ID =
      ifelse(
        is.na(Master_ID) | Master_ID == "",
        Experiment_Accession,
        Master_ID
      ),

    Analysis_Group = Analysis_Group,

    Phylogroup = Phylogroup,

    ST =
      ifelse(
        is.na(ST) | ST == "",
        "-",
        ST
      ),

    Serotype =
      ifelse(
        is.na(Serotype) | Serotype == "",
        "-",
        Serotype
      ),

    Major_ST = case_when(
      ST %in% top_st ~ paste0("ST", ST),
      ST == "-" ~ "Unassigned",
      TRUE ~ "Other ST"
    ),

    Major_Serotype = case_when(
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    )
  ) %>%

  mutate(

    Selected =
      label %in% selected_ids,

    Selected_Label =
      ifelse(
        Selected,
        paste0(
          Master_ID,
          " | ",
          ifelse(
            ST == "-",
            "ST?",
            paste0("ST", ST)
          ),
          " | ",
          Serotype
        ),
        NA_character_
      )
  )

# ============================================================
# PALETTES
# ============================================================

phylo_cols <- c(

  "A"      = "#D95F59",

  "B1"     = "#D89A2B",

  "B2"     = "#9A9D2A",

  "C"      = "#55A868",

  "D"      = "#4C9BC3",

  "E"      = "#5F7FCB",

  "F"      = "#9B6FC9",

  "G"      = "#C65D9B",

  "cladeI" = "#777777"
)

unknown_phy <- setdiff(
  unique(meta$Phylogroup),
  names(phylo_cols)
)

if (length(unknown_phy) > 0) {

  extra <- hue_pal()(
    length(unknown_phy)
  )

  names(extra) <- unknown_phy

  phylo_cols <- c(
    phylo_cols,
    extra
  )
}

clinical_shapes <- c(

  "Bloodstream/invasive" = 21,

  "Intestinal carriage" = 24
)

# ============================================================
# ST COLORS
# ============================================================

st_main <- paste0(
  "ST",
  top_st
)

st_cols_main <- hue_pal(
  h = c(20, 300),
  c = 70,
  l = 58
)(
  length(st_main)
)

names(st_cols_main) <- st_main

st_cols <- c(

  st_cols_main,

  "Other ST" =
    "#E6E6E6",

  "Unassigned" =
    "#999999"
)

# ============================================================
# SEROTYPE COLORS
# ============================================================

sero_cols_main <- hue_pal(
  h = c(165, 20),
  c = 50,
  l = 72
)(
  length(top_serotype)
)

names(sero_cols_main) <-
  top_serotype

sero_cols <- c(

  sero_cols_main,

  "Other / untyped" =
    "#EEEEEE"
)

# ============================================================
# PRETTY PHYLOGROUP LABELS
# ============================================================

pretty_pg <- c(

  "A" = "A",

  "B1" = "B1",

  "B2" = "B2",

  "C" = "C",

  "D" = "D",

  "E" = "E",

  "F" = "F",

  "G" = "G",

  "cladeI" = "Clade I"
)

# ============================================================
# DESCENDANT TIPS
# ============================================================

get_descendant_tips <- function(
  tree_obj,
  node_id
) {

  edge <- tree_obj$edge

  ntip <- length(
    tree_obj$tip.label
  )

  children <- split(
    edge[,2],
    edge[,1]
  )

  walk <- function(n) {

    if (n <= ntip) {
      return(n)
    }

    ch <- children[[as.character(n)]]

    if (is.null(ch)) {

      return(
        integer(0)
      )
    }

    unlist(
      lapply(
        ch,
        walk
      ),
      use.names = FALSE
    )
  }

  sort(
    unique(
      walk(node_id)
    )
  )
}

# ============================================================
# STRICT MONOPHYLY
# ============================================================

find_monophyletic_node <- function(
  tree_obj,
  tips
) {

  if (length(tips) < 2) {

    return(
      NA_integer_
    )
  }

  node <- getMRCA(
    tree_obj,
    tips
  )

  if (
    is.null(node) ||
    is.na(node)
  ) {

    return(
      NA_integer_
    )
  }

  descendants <-
    get_descendant_tips(
      tree_obj,
      node
    )

  expected <- sort(
    match(
      tips,
      tree_obj$tip.label
    )
  )

  if (
    identical(
      descendants,
      expected
    )
  ) {

    return(node)
  }

  NA_integer_
}

phy_nodes <- list()

for (
  pg in unique(
    meta$Phylogroup
  )
) {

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

cat(
  "\nStrictly monophyletic phylogroups:\n"
)

print(
  names(
    phy_nodes
  )
)

# ============================================================
# BASE TREE
# ============================================================

p <- ggtree(

  tree,

  layout = "fan",

  open.angle =
    open_angle,

  linewidth =
    0.32,

  color =
    "#333333"
)

# ============================================================
# SUBTLE CLADE HIGHLIGHT
# ============================================================

for (
  pg in names(
    phy_nodes
  )
) {

  p <- p +
    geom_hilight(

      node =
        phy_nodes[[pg]],

      fill =
        phylo_cols[[pg]],

      alpha =
        0.055,

      extend =
        0.005
    )
}

# ============================================================
# ATTACH METADATA
# ============================================================

p <- p %<+% meta

# ============================================================
# TIP POINTS
# ============================================================

p <- p +

  geom_tippoint(

    aes(
      shape =
        Analysis_Group,

      fill =
        Phylogroup
    ),

    size =
      1.35,

    stroke =
      0.20,

    color =
      "#222222"
  ) +

  scale_shape_manual(

    name =
      "Clinical group",

    values =
      clinical_shapes
  ) +

  scale_fill_manual(

    name =
      "Phylogroup",

    values =
      phylo_cols
  )

# ============================================================
# ALL SAMPLE LABELS
#
# Offset small enough to keep labels near tips.
# Increasing fan opening helps relieve crowding.
# ============================================================

p <- p +

  geom_tiplab(

    aes(
      label =
        Master_ID
    ),

    size =
      tip_label_size,

    offset =
      0.0045,

    linesize =
      0.15,

    align =
      FALSE,

    color =
      "#151515"
  )

# ============================================================
# SELECTED ISOLATES
# ============================================================

p <- p +

  geom_tiplab(

    aes(
      label =
        Selected_Label
    ),

    size =
      1.95,

    offset =
      0.012,

    linesize =
      0,

    fontface =
      "bold",

    color =
      "#111111",

    na.rm =
      TRUE
  )

# ============================================================
# ST RING
# ============================================================

st_track <- data.frame(

  Major_ST =
    meta$Major_ST,

  row.names =
    meta$label
)

p <- p +
  ggnewscale::new_scale_fill()

p <- gheatmap(

  p,

  st_track,

  offset =
    0.014,

  width =
    0.020,

  colnames =
    FALSE,

  color =
    NA
) +

  scale_fill_manual(

    name =
      "Major sequence type",

    values =
      st_cols,

    na.value =
      "#F2F2F2"
  )

# ============================================================
# SEROTYPE RING
# ============================================================

sero_track <- data.frame(

  Major_Serotype =
    meta$Major_Serotype,

  row.names =
    meta$label
)

p <- p +
  ggnewscale::new_scale_fill()

p <- gheatmap(

  p,

  sero_track,

  offset =
    0.003,

  width =
    0.017,

  colnames =
    FALSE,

  color =
    NA
) +

  scale_fill_manual(

    name =
      "Major serotype",

    values =
      sero_cols,

    na.value =
      "#F2F2F2"
  )

# ============================================================
# PHYLOGROUP LABELS
# ============================================================

for (
  pg in names(
    phy_nodes
  )
) {

  pg_label <- if (
    pg %in% names(
      pretty_pg
    )
  ) {

    pretty_pg[[pg]]

  } else {

    pg
  }

  p <- p +

    geom_cladelab(

      node =
        phy_nodes[[pg]],

      label =
        pg_label,

      color =
        "#222222",

      fontsize =
        3.1,

      fontface =
        "bold",

      offset =
        0.006,

      offset.text =
        0.0025,

      barsize =
        0.22,

      align =
        TRUE
    )
}

# ============================================================
# TITLE / THEME
# ============================================================

p <- p +

  labs(

    title = expression(
      "Core-genome phylogeny of 189 " *
      italic(
        "Escherichia coli"
      ) *
      " isolates"
    ),

    subtitle =
      "Panaroo core-genome alignment | IQ-TREE maximum-likelihood phylogeny",

    caption =
      "Tip labels indicate isolate IDs. Colored sectors indicate strictly monophyletic Clermont phylogroups; outer tracks show major sequence type and serotype."
  ) +

  theme(

    legend.position =
      "right",

    legend.box =
      "vertical",

    legend.title =
      element_text(
        face =
          "bold",
        size =
          10.5
      ),

    legend.text =
      element_text(
        size =
          8.3
      ),

    legend.key.size =
      unit(
        0.34,
        "cm"
      ),

    legend.spacing.y =
      unit(
        0.04,
        "cm"
      ),

    plot.title =
      element_text(
        size =
          18,
        face =
          "bold",
        hjust =
          0
      ),

    plot.subtitle =
      element_text(
        size =
          9.5,
        color =
          "#444444"
      ),

    plot.caption =
      element_text(
        size =
          8.2,
        color =
          "#555555",
        hjust =
          0
      ),

    plot.margin =
      margin(
        8,
        8,
        8,
        8
      )
  )

# ============================================================
# EXPORT
# ============================================================

png_file <-
  paste0(
    out_prefix,
    ".png"
  )

pdf_file <-
  paste0(
    out_prefix,
    ".pdf"
  )

ggsave(

  png_file,

  p,

  width =
    plot_width,

  height =
    plot_height,

  dpi =
    dpi,

  bg =
    "white",

  limitsize =
    FALSE
)

ggsave(

  pdf_file,

  p,

  width =
    plot_width,

  height =
    plot_height,

  bg =
    "white",

  limitsize =
    FALSE
)

cat(
  "\n=========================================\n"
)

cat(
  "FINAL PHYLOGENY V2 COMPLETE\n"
)

cat(
  "=========================================\n"
)

cat(
  "\nPNG:\n",
  png_file,
  "\n"
)

cat(
  "\nPDF:\n",
  pdf_file,
  "\n"
)

