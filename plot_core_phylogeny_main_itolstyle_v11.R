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
  library(cowplot)
})

# ============================================================
# ARGUMENTS
# ============================================================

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

genome_size_table <- path.expand(get_arg(
  "--genome_size_table",
  "~/THESIS_WGS/00_metadata/genome_size_189.tsv"
))

out_prefix <- path.expand(get_arg(
  "--out_prefix",
  "~/THESIS_WGS/00_metadata/core_genome_phylogeny_main_itolstyle_v11"
))

top_n_st <- as.integer(get_arg("--top_n_st", 8))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", 6))
open_angle <- as.numeric(get_arg("--open_angle", 32))
tip_label_size <- as.numeric(get_arg("--tip_label_size", 1.65))
outlier_quantile <- as.numeric(get_arg("--outlier_quantile", 0.95))
plot_width <- as.numeric(get_arg("--width", 18))
plot_height <- as.numeric(get_arg("--height", 18))
dpi <- as.numeric(get_arg("--dpi", 450))
show_scale <- toupper(get_arg("--show_scale", "FALSE")) == "TRUE"

# ============================================================
# READ TREE + METADATA
# ============================================================

tree <- read.tree(tree_file)
tree <- ladderize(tree)

meta_raw <- read_tsv(meta_file, show_col_types = FALSE) %>%
  mutate(
    Experiment_Accession = as.character(Experiment_Accession),
    Master_ID = as.character(Master_ID),
    Analysis_Group = as.character(Analysis_Group),
    Phylogroup = as.character(Phylogroup),
    ST = as.character(ST),
    Serotype = as.character(Serotype)
  )

required_cols <- c(
  "Experiment_Accession",
  "Master_ID",
  "Analysis_Group",
  "Phylogroup",
  "ST",
  "Serotype"
)

missing_cols <- setdiff(required_cols, names(meta_raw))

if (length(missing_cols) > 0) {
  stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
}

if (
  length(tree$tip.label) != nrow(meta_raw) ||
  !setequal(tree$tip.label, meta_raw$Experiment_Accession)
) {
  stop("Tree tips and metadata do not match.")
}

# ============================================================
# GENOME SIZE
#
# Accepted sources:
# 1) a genome-size column already inside tree_annotation_189.tsv
# 2) optional TSV passed with --genome_size_table
#
# Supported names include:
# Genome_Size_Mb, Genome_Size, Assembly_Size_Mb,
# Assembly_Size, Total_Length, Size_bp, GenomeLength
# ============================================================

find_first_column <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) return(NULL)
  hit[[1]]
}

genome_candidates <- c(
  "Genome_Size_Mb",
  "Genome_Size",
  "Assembly_Size_Mb",
  "Assembly_Size",
  "Total_Length",
  "Size_bp",
  "GenomeLength",
  "Genome_length",
  "Assembly_length"
)

genome_col <- find_first_column(meta_raw, genome_candidates)

if (!is.null(genome_col)) {

  raw_size <- suppressWarnings(as.numeric(meta_raw[[genome_col]]))

  meta_raw$Genome_Size_Mb <- ifelse(
    raw_size > 100000,
    raw_size / 1e6,
    raw_size
  )

} else if (file.exists(genome_size_table)) {

  gs <- read_tsv(genome_size_table, show_col_types = FALSE)

  id_col <- find_first_column(
    gs,
    c(
      "Experiment_Accession",
      "Accession",
      "Sample",
      "sample",
      "label"
    )
  )

  size_col <- find_first_column(
    gs,
    genome_candidates
  )

  if (!is.null(id_col) && !is.null(size_col)) {

    gs2 <- gs %>%
      transmute(
        Experiment_Accession = as.character(.data[[id_col]]),
        raw_size = suppressWarnings(as.numeric(.data[[size_col]]))
      ) %>%
      mutate(
        Genome_Size_Mb = ifelse(
          raw_size > 100000,
          raw_size / 1e6,
          raw_size
        )
      ) %>%
      select(
        Experiment_Accession,
        Genome_Size_Mb
      )

    meta_raw <- meta_raw %>%
      left_join(
        gs2,
        by = "Experiment_Accession"
      )

  } else {

    warning(
      "Genome-size table exists, but accession/size columns were not recognized. ",
      "Genome-size ring will be skipped."
    )

    meta_raw$Genome_Size_Mb <- NA_real_
  }

} else {

  message(
    "Genome-size data not detected. ",
    "The figure will be generated without the genome-size ring."
  )

  meta_raw$Genome_Size_Mb <- NA_real_
}

# ============================================================
# MAJOR ST + SEROTYPE
# ============================================================

top_st <- meta_raw %>%
  filter(
    !is.na(ST),
    ST != "",
    ST != "-"
  ) %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

top_serotype <- meta_raw %>%
  filter(
    !is.na(Serotype),
    Serotype != "",
    Serotype != "-"
  ) %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

meta <- meta_raw %>%
  transmute(
    label = Experiment_Accession,

    Master_ID = ifelse(
      is.na(Master_ID) | Master_ID == "",
      Experiment_Accession,
      Master_ID
    ),

    Analysis_Group = Analysis_Group,
    Phylogroup = Phylogroup,

    ST = ifelse(
      is.na(ST) | ST == "",
      "-",
      ST
    ),

    Serotype = ifelse(
      is.na(Serotype) | Serotype == "",
      "-",
      Serotype
    ),

    Genome_Size_Mb = Genome_Size_Mb,

    Major_ST = case_when(
      ST %in% top_st ~ paste0("ST", ST),
      ST == "-" ~ "Unassigned",
      TRUE ~ "Other ST"
    ),

    Major_Serotype = case_when(
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    ),

    Main_Label = label
  )

# ============================================================
# PALETTES
# ============================================================

phylo_order <- c(
  "A", "B1", "B2", "C",
  "cladeI", "D", "E", "F", "G"
)

phylo_cols <- c(
  "A"      = "#E76F51",
  "B1"     = "#F4A261",
  "B2"     = "#9CA83A",
  "C"      = "#52B788",
  "cladeI" = "#2A9D8F",
  "D"      = "#3A86C8",
  "E"      = "#5778C8",
  "F"      = "#9B6DCA",
  "G"      = "#D05C9D"
)

unexpected_phy <- setdiff(
  unique(meta$Phylogroup),
  names(phylo_cols)
)

if (length(unexpected_phy) > 0) {
  extra <- hue_pal()(length(unexpected_phy))
  names(extra) <- unexpected_phy
  phylo_cols <- c(phylo_cols, extra)
}

clinical_shapes <- c(
  "Bloodstream/invasive" = 21,
  "Intestinal carriage" = 24
)

# OUTER ST ring: warm / saturated.
st_seed <- c(
  "#7F0000",
  "#B30000",
  "#D94801",
  "#F16913",
  "#D95F0E",
  "#A63603",
  "#E6550D",
  "#FD8D3C"
)

if (length(top_st) <= length(st_seed)) {
  st_main_cols <- st_seed[seq_along(top_st)]
} else {
  st_main_cols <- hue_pal(
    h = c(350, 25),
    c = 90,
    l = 55
  )(length(top_st))
}

names(st_main_cols) <- paste0("ST", top_st)

st_cols <- c(
  st_main_cols,
  "Other ST" = "#D9D9D9",
  "Unassigned" = "#747474"
)

# INNER serotype ring: cool colors.
sero_seed <- c(
  "#08306B",
  "#2171B5",
  "#41B6C4",
  "#1B9E77",
  "#5E3C99",
  "#807DBA"
)

if (length(top_serotype) <= length(sero_seed)) {
  sero_main_cols <- sero_seed[seq_along(top_serotype)]
} else {
  sero_main_cols <- hue_pal(
    h = c(175, 275),
    c = 72,
    l = 58
  )(length(top_serotype))
}

names(sero_main_cols) <- top_serotype

sero_cols <- c(
  sero_main_cols,
  "Other / untyped" = "#ECECEC"
)

# ============================================================
# TREE HELPERS
# ============================================================

get_descendant_tips <- function(tree_obj, node_id) {

  edge <- tree_obj$edge
  ntip <- length(tree_obj$tip.label)

  children <- split(
    edge[, 2],
    edge[, 1]
  )

  walk <- function(n) {

    if (n <= ntip) {
      return(n)
    }

    ch <- children[[as.character(n)]]

    if (is.null(ch)) {
      return(integer(0))
    }

    unlist(
      lapply(ch, walk),
      use.names = FALSE
    )
  }

  sort(unique(walk(node_id)))
}

node_phylogroup <- function(
  tree_obj,
  node_id,
  meta_obj
) {

  idx <- get_descendant_tips(
    tree_obj,
    node_id
  )

  labs <- tree_obj$tip.label[idx]

  groups <- unique(
    meta_obj$Phylogroup[
      match(labs, meta_obj$label)
    ]
  )

  groups <- groups[
    !is.na(groups)
  ]

  if (length(groups) == 1) {
    return(groups[[1]])
  }

  NA_character_
}

find_maximal_pure_clades <- function(
  tree_obj,
  meta_obj
) {

  ntip <- length(
    tree_obj$tip.label
  )

  internal_nodes <- seq.int(
    ntip + 1,
    ntip + tree_obj$Nnode
  )

  parent_lookup <- setNames(
    tree_obj$edge[, 1],
    tree_obj$edge[, 2]
  )

  rows <- list()

  for (node in internal_nodes) {

    pg <- node_phylogroup(
      tree_obj,
      node,
      meta_obj
    )

    if (is.na(pg)) {
      next
    }

    parent <- parent_lookup[[as.character(node)]]

    parent_pg <- NA_character_

    if (
      !is.null(parent) &&
      !is.na(parent) &&
      parent > ntip
    ) {
      parent_pg <- node_phylogroup(
        tree_obj,
        parent,
        meta_obj
      )
    }

    if (
      is.na(parent_pg) ||
      parent_pg != pg
    ) {

      n_desc <- length(
        get_descendant_tips(
          tree_obj,
          node
        )
      )

      if (n_desc >= 2) {

        rows[[length(rows) + 1]] <- data.frame(
          node = node,
          Phylogroup = pg,
          n = n_desc,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0) {

    return(
      data.frame(
        node = integer(),
        Phylogroup = character(),
        n = integer()
      )
    )
  }

  bind_rows(rows)
}

pure_clades <- find_maximal_pure_clades(
  tree,
  meta
)

# Largest block of each phylogroup gets the text label.
label_clades <- pure_clades %>%
  group_by(Phylogroup) %>%
  slice_max(
    order_by = n,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

# ============================================================
# TERMINAL BRANCH LENGTHS / OUTLIER LABELS
# ============================================================

ntip <- length(tree$tip.label)

terminal_edges <- tree$edge[, 2] <= ntip

terminal_df <- data.frame(
  tip_index = tree$edge[terminal_edges, 2],
  terminal_length = tree$edge.length[terminal_edges],
  stringsAsFactors = FALSE
) %>%
  mutate(
    label = tree$tip.label[tip_index]
  )

outlier_cut <- quantile(
  terminal_df$terminal_length,
  probs = outlier_quantile,
  na.rm = TRUE
)

outlier_labels <- terminal_df %>%
  filter(
    terminal_length >= outlier_cut
  ) %>%
  pull(label)

message(
  "Special label handling for ",
  length(outlier_labels),
  " terminal-branch outliers."
)

# ============================================================
# BASE TREE
# ============================================================

p <- ggtree(
  tree,
  layout = "fan",
  open.angle = open_angle,
  linewidth = 0.34,
  color = "#333333"
)

# ============================================================
# PHYLOGROUP COLORED RANGES (iTOL-inspired)
#
# Instead of geom_hilight(), draw annular sector-like rectangles
# with a COMMON outer radius. In fan coordinates these become
# colored ranges with a uniform outer edge, similar to iTOL.
# The outer edge is intentionally aligned with the start of the
# inner serotype band, so there is no white gap between them.
# ============================================================

base_tree_data <- p$data
base_tree_xmax <- max(
  base_tree_data$x[base_tree_data$isTip],
  na.rm = TRUE
)

# Outer radius of all phylogroup blocks.
# 1.30 gives enough room for tip labels while preserving a compact tree.
phylo_outer_x <- base_tree_xmax * 1.30

if (nrow(pure_clades) > 0) {

  range_rows <- lapply(
    seq_len(nrow(pure_clades)),
    function(i) {

      node_i <- pure_clades$node[i]
      pg_i <- pure_clades$Phylogroup[i]

      idx <- get_descendant_tips(tree, node_i)
      labs <- tree$tip.label[idx]

      td <- base_tree_data %>%
        filter(isTip, label %in% labs)

      node_x <- base_tree_data$x[
        match(node_i, base_tree_data$node)
      ]

      data.frame(
        Phylogroup = pg_i,
        xmin = node_x,
        xmax = phylo_outer_x,
        ymin = min(td$y, na.rm = TRUE) - 0.50,
        ymax = max(td$y, na.rm = TRUE) + 0.50,
        stringsAsFactors = FALSE
      )
    }
  ) %>%
    bind_rows()

  p <- p +
    geom_rect(
      data = range_rows,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        fill = Phylogroup
      ),
      inherit.aes = FALSE,
      alpha = 0.11,
      color = NA
    ) +
    scale_fill_manual(
      values = phylo_cols,
      guide = "none"
    )
}

p <- p %<+% meta

# ============================================================
# TIP SYMBOLS
# ============================================================

# Start a fresh fill scale for phylogroup-colored tip symbols.
p <- p + ggnewscale::new_scale_fill()

p <- p +
  geom_tippoint(
    aes(
      fill = Phylogroup,
      shape = Analysis_Group
    ),
    size = 1.85,
    stroke = 0.25,
    color = "#202020"
  ) +
  scale_fill_manual(
    name = "Phylogroup",
    values = phylo_cols,
    guide = "none"
  ) +
  scale_shape_manual(
    name = "Clinical group",
    values = clinical_shapes,
    guide = guide_legend(
      order = 1,
      title.position = "top"
    )
  )

# ============================================================
# TIP LABELS
#
# Regular labels = tangential.
# Long terminal-branch outliers = staggered and rotated into
# horizontal / vertical / oblique orientations depending on
# their location around the fan.
# ============================================================

tip_df <- p$data %>%
  filter(isTip) %>%
  arrange(y)

# The problematic D labels are actually the D tips nearest the tree centre,
# not necessarily the terminal-branch outliers detected by the 0.95 threshold.
# Therefore, identify the innermost D tips directly from radial x position.
d_inner_cut <- quantile(
  tip_df$x[tip_df$Phylogroup == "D"],
  probs = 0.40,
  na.rm = TRUE
)

tip_df <- tip_df %>%
  mutate(
    Is_Outlier = label %in% outlier_labels,

    # Hide accession text for the innermost/crowded D tips.
    # Branches and tip symbols remain visible.
    Hide_D_Inner = Phylogroup == "D" & x <= d_inner_cut,

    Plot_Label = ifelse(
      Hide_D_Inner,
      "",
      Main_Label
    )
  )

message(
  "Hidden crowded inner-D labels: ",
  sum(tip_df$Hide_D_Inner, na.rm = TRUE)
)

if (any(tip_df$Hide_D_Inner, na.rm = TRUE)) {
  message(
    "Hidden D accessions: ",
    paste(
      tip_df$Main_Label[tip_df$Hide_D_Inner],
      collapse = ", "
    )
  )
}

tree_xmax <- max(
  tip_df$x,
  na.rm = TRUE
)

regular_df <- tip_df %>%
  filter(!Is_Outlier, Plot_Label != "") %>%
  mutate(
    Label_Order = row_number(),

    label_x = x + ifelse(
      Label_Order %% 2 == 0,
      tree_xmax * 0.0030,
      tree_xmax * 0.0060
    ),

    label_angle = ifelse(
      angle > 90 & angle < 270,
      angle + 180,
      angle
    ),

    label_hjust = ifelse(
      angle > 90 & angle < 270,
      1,
      0
    )
  )

outlier_df <- tip_df %>%
  filter(Is_Outlier, Plot_Label != "") %>%
  arrange(angle) %>%
  mutate(
    Outlier_Order = row_number(),

    label_x = x +
      tree_xmax *
      (
        0.008 +
        0.003 * ((Outlier_Order - 1) %% 2)
      ),

    label_angle = ifelse(
      angle > 90 & angle < 270,
      angle + 180,
      angle
    ),

    label_hjust = ifelse(
      angle > 90 & angle < 270,
      1,
      0
    )
  )

# After suppressing D outlier labels above, the remaining outlier labels
# can be plotted normally.
outlier_label_df <- outlier_df

p <- p +
  geom_text(
    data = regular_df,
    aes(
      x = label_x,
      y = y,
      label = Plot_Label,
      angle = label_angle,
      hjust = label_hjust
    ),
    inherit.aes = FALSE,
    size = tip_label_size,
    color = "#171717",
    check_overlap = FALSE
  )

if (nrow(outlier_label_df) > 0) {

  visible_outlier_df <- outlier_label_df %>%
    filter(Plot_Label != "")

  p <- p +
    geom_segment(
      data = visible_outlier_df,
      aes(
        x = x + tree_xmax * 0.003,
        xend = label_x - tree_xmax * 0.003,
        y = y,
        yend = y
      ),
      inherit.aes = FALSE,
      linewidth = 0.18,
      color = "#A0A0A0"
    ) +
    geom_text(
      data = visible_outlier_df,
      aes(
        x = label_x,
        y = y,
        label = Plot_Label,
        angle = label_angle,
        hjust = label_hjust
      ),
      inherit.aes = FALSE,
      size = tip_label_size + 0.02,
      color = "#111111",
      check_overlap = FALSE
    )
}

# ============================================================
# PHYLOGROUP TEXT LABELS
#
# No phylogroup legend.
# Each phylogroup is named directly near its largest colored block.
# ============================================================

if (nrow(label_clades) > 0) {

  tree_data <- p$data

  label_positions <- lapply(
    seq_len(nrow(label_clades)),
    function(i) {

      node <- label_clades$node[i]
      pg <- label_clades$Phylogroup[i]

      idx <- get_descendant_tips(
        tree,
        node
      )

      labs <- tree$tip.label[idx]

      td <- tree_data %>%
        filter(
          isTip,
          label %in% labs
        )

      data.frame(
        Phylogroup = pg,

        # Fixed radial position in the outer colored range.
        # This keeps A/B1/B2/C/Clade I/D/E/F/G labels away from
        # isolate accession labels and gives them a consistent radius.
        x = base_tree_xmax * 1.22,

        y = median(
          td$y,
          na.rm = TRUE
        ),
        angle = median(
          td$angle,
          na.rm = TRUE
        ),
        stringsAsFactors = FALSE
      )
    }
  ) %>%
    bind_rows() %>%
    mutate(
      Display = ifelse(
        Phylogroup == "cladeI",
        "Clade I",
        Phylogroup
      ),

      text_angle = ifelse(
        angle > 90 & angle < 270,
        angle + 180,
        angle
      )
    )

  p <- p +
    geom_label(
      data = label_positions,
      aes(
        x = x,
        y = y,
        label = Display,
        angle = text_angle
      ),
      inherit.aes = FALSE,
      size = 3.55,
      fontface = "bold",
      linewidth = 0.10,
      fill = alpha("white", 0.88),
      color = "#202020",
      label.padding = unit(
        0.08,
        "lines"
      ),
      label.r = unit(
        0.08,
        "lines"
      )
    )
}

# ============================================================
# INNER BAND = MAJOR SEROTYPE
# ============================================================
# The serotype band begins exactly at the common outer radius of
# the phylogroup colored ranges. This removes the previous white
# gap between phylogroup blocking and the inner annotation band.

sero_track <- data.frame(
  Major_Serotype = meta$Major_Serotype,
  row.names = meta$label
)

p <- p +
  ggnewscale::new_scale_fill()

sero_offset <- max(0, phylo_outer_x - tree_xmax)

p <- gheatmap(
  p,
  sero_track,
  offset = sero_offset,
  width = 0.075,
  colnames = FALSE,
  color = "white"
) +
  scale_fill_manual(
    name = "Major serotype",
    values = sero_cols,
    na.value = "#ECECEC",
    guide = guide_legend(
      order = 2,
      ncol = 2,
      byrow = TRUE,
      title.position = "top"
    )
  )

# ============================================================
# OUTER SYMBOL RING = MAJOR SEQUENCE TYPE
# ============================================================
# Deliberately different from the inner rectangular band:
# ST is encoded as filled circles at a common radius.
# A visible radial gap separates the two annotation layers.

st_points <- tip_df %>%
  select(label, y, Major_ST)

# Approximate a 5–10 mm visual gap on the 18-inch export.
# Because tree branch lengths are data-scaled, use a fraction of
# tree radius rather than a fixed physical unit.
st_symbol_x <- phylo_outer_x + tree_xmax * 0.19

st_points$x_symbol <- st_symbol_x

p <- p + ggnewscale::new_scale_fill()

p <- p +
  geom_point(
    data = st_points,
    aes(
      x = x_symbol,
      y = y,
      fill = Major_ST
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 2.20,
    stroke = 0.25,
    color = "white"
  ) +
  scale_fill_manual(
    name = "Major sequence type",
    values = st_cols,
    na.value = "#D9D9D9",
    guide = guide_legend(
      order = 3,
      ncol = 2,
      byrow = TRUE,
      title.position = "top",
      override.aes = list(
        shape = 21,
        size = 3.0,
        color = "#777777"
      )
    )
  )

# OUTERMOST RING = GENOME SIZE
# ============================================================

has_genome_size <- any(
  is.finite(meta$Genome_Size_Mb)
)

if (has_genome_size) {

  genome_track <- data.frame(
    Genome_Size_Mb = meta$Genome_Size_Mb,
    row.names = meta$label
  )

  p <- p +
    ggnewscale::new_scale_fill()

  p <- gheatmap(
    p,
    genome_track,
    offset = tree_xmax * 0.42,
    width = 0.040,
    colnames = FALSE,
    color = NA
  ) +
    scale_fill_gradientn(
      name = "Genome size (Mb)",
      colours = c(
        "#F7FBFF",
        "#C6DBEF",
        "#6BAED6",
        "#2171B5",
        "#08306B"
      ),
      na.value = "#F1F1F1",
      guide = guide_colorbar(
        order = 4,
        title.position = "top",
        title.hjust = 0,
        barwidth = unit(3.0, "cm"),
        barheight = unit(0.28, "cm")
      )
    )
}

# ============================================================
# OPTIONAL TREE SCALE
# ============================================================

if (show_scale) {

  scale_width <- max(
    tree$edge.length,
    na.rm = TRUE
  )

  # Short, unobtrusive scale.
  scale_width <- signif(
    scale_width * 0.40,
    1
  )

  p <- p +
    geom_treescale(
      x = 0,
      y = 1.3,
      width = scale_width,
      fontsize = 2.3,
      linesize = 0.40,
      offset = 0.15
    )
}

# ============================================================
# THEME / COMPACT LEGEND
#
# The normal legend is extracted and inset into the open wedge,
# similar to compact phylogeny figures used in papers.
# No title, subtitle, caption, or phylogroup legend.
# ============================================================

p_with_legend <- p +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.justification = "left",
    legend.title = element_text(
      face = "bold",
      size = 10.5
    ),
    legend.text = element_text(
      size = 8.8
    ),
    legend.key.size = unit(
      0.36,
      "cm"
    ),
    legend.spacing.y = unit(
      0.025,
      "cm"
    ),
    legend.box.spacing = unit(
      0.01,
      "cm"
    ),
    plot.margin = margin(
      3,
      3,
      3,
      3
    )
  )

legend_grob <- cowplot::get_legend(
  p_with_legend
)

p_clean <- p +
  theme(
    legend.position = "none",
    plot.margin = margin(
      3,
      3,
      3,
      3
    )
  )

# Compact inset legend. It sits close to the tree rather than
# occupying a distant right-hand column.
final_plot <- cowplot::ggdraw() +
  cowplot::draw_plot(
    p_clean,
    x = 0,
    y = 0,
    width = 1,
    height = 1
  ) +
  cowplot::draw_grob(
    legend_grob,
    x = 0.035,
    y = 0.060,
    width = 0.27,
    height = ifelse(
      has_genome_size,
      0.29,
      0.25
    )
  )

# ============================================================
# EXPORT
# ============================================================

png_file <- paste0(
  out_prefix,
  ".png"
)

pdf_file <- paste0(
  out_prefix,
  ".pdf"
)

ggsave(
  png_file,
  final_plot,
  width = plot_width,
  height = plot_height,
  dpi = dpi,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  pdf_file,
  final_plot,
  width = plot_width,
  height = plot_height,
  bg = "white",
  limitsize = FALSE
)

cat("\n============================================\n")
cat("MAIN PHYLOGENY iTOL-STYLE V11 COMPLETE\n")
cat("============================================\n")
cat("Colored ranges : Phylogroup (uniform outer radius; direct labels)\n")
cat("Inner band     : Major serotype (touching phylogroup range)\n")
cat("Outer symbols  : Major sequence type (filled circles; separated by gap)\n")
cat("Tip labels     : Experiment accession (e.g. DRX/SRX accession)\n")
cat("Crowded D labels: innermost 40% of D tips hidden by radial position\n")
cat("Phylogroup labels: shifted outward for cleaner spacing\n")

if (has_genome_size) {
  cat("Outermost ring : Genome size (Mb)\n")
} else {
  cat("Outermost ring : Genome size NOT plotted (data unavailable)\n")
}

cat("Special outlier labels:", length(outlier_labels), "\n")
cat("\nPNG:\n", png_file, "\n")
cat("\nPDF:\n", pdf_file, "\n")
