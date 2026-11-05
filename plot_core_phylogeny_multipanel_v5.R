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

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

tree_file <- path.expand(get_arg("--tree", "~/THESIS_WGS/19_pangenome_189/bactopia-runs/pangenome-20261007-212807/core-genome.treefile"))
meta_file <- path.expand(get_arg("--meta", "~/THESIS_WGS/00_metadata/tree_annotation_189.tsv"))
labels_file <- path.expand(get_arg("--labels", "~/THESIS_WGS/00_metadata/tree_selected_labels.txt"))
out_prefix <- path.expand(get_arg("--out_prefix", "~/THESIS_WGS/00_metadata/core_genome_phylogeny_multipanel_v5"))
top_n_st <- as.integer(get_arg("--top_n_st", 8))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", 6))
open_angle <- as.numeric(get_arg("--open_angle", 30))
main_label_size <- as.numeric(get_arg("--main_label_size", 0.95))
plot_width <- as.numeric(get_arg("--width", 20))
plot_height <- as.numeric(get_arg("--height", 14))
dpi <- as.numeric(get_arg("--dpi", 450))
zoom_bootstrap_min <- as.numeric(get_arg("--zoom_bootstrap_min", 70))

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

required <- c("Experiment_Accession","Master_ID","Analysis_Group","Phylogroup","ST","Serotype")
missing_cols <- setdiff(required, names(meta_raw))
if (length(missing_cols) > 0) stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))

if (length(tree$tip.label) != nrow(meta_raw) ||
    !setequal(tree$tip.label, meta_raw$Experiment_Accession)) {
  stop("Tree tips and metadata do not match.")
}

selected_ids <- character(0)
if (file.exists(labels_file)) {
  selected_ids <- readLines(labels_file, warn = FALSE)
  selected_ids <- trimws(selected_ids)
  selected_ids <- unique(selected_ids[selected_ids != ""])
  selected_ids <- selected_ids[selected_ids %in% meta_raw$Experiment_Accession]
}

top_st <- meta_raw %>%
  filter(!is.na(ST), ST != "", ST != "-") %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

top_serotype <- meta_raw %>%
  filter(!is.na(Serotype), Serotype != "", Serotype != "-") %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

meta <- meta_raw %>%
  transmute(
    label = Experiment_Accession,
    Master_ID = ifelse(is.na(Master_ID) | Master_ID == "", Experiment_Accession, Master_ID),
    Analysis_Group = Analysis_Group,
    Phylogroup = Phylogroup,
    ST = ifelse(is.na(ST) | ST == "", "-", ST),
    Serotype = ifelse(is.na(Serotype) | Serotype == "", "-", Serotype),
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
    Main_Label = Master_ID,
    Zoom_Label = paste0(
      Master_ID, " | ",
      ifelse(ST == "-", "ST?", paste0("ST", ST)),
      " | ",
      ifelse(Serotype == "-", "untyped", Serotype)
    ),
    Is_Selected = label %in% selected_ids
  )

phylo_levels <- c("A","B1","B2","C","cladeI","D","E","F","G")
phylo_cols <- c(
  "A"="#D95F59","B1"="#E39A26","B2"="#9BA32B","C"="#4EAD73",
  "cladeI"="#26A69A","D"="#32A5C6","E"="#527FD0","F"="#9166C7","G"="#C35A9B"
)

unknown_phy <- setdiff(unique(meta$Phylogroup), names(phylo_cols))
if (length(unknown_phy) > 0) {
  extra <- hue_pal()(length(unknown_phy))
  names(extra) <- unknown_phy
  phylo_cols <- c(phylo_cols, extra)
}

clinical_shapes <- c("Bloodstream/invasive"=21, "Intestinal carriage"=24)

st_main <- paste0("ST", top_st)
st_cols_main <- hue_pal(h=c(20,300), c=70, l=58)(length(st_main))
names(st_cols_main) <- st_main
st_cols <- c(st_cols_main, "Other ST"="#E3E3E3", "Unassigned"="#8F8F8F")
st_levels <- c(st_main, "Other ST", "Unassigned")

sero_cols_main <- hue_pal(h=c(165,20), c=52, l=71)(length(top_serotype))
names(sero_cols_main) <- top_serotype
sero_cols <- c(sero_cols_main, "Other / untyped"="#E6E6E6")
sero_levels <- c(top_serotype, "Other / untyped")

pretty_pg <- c("A"="A","B1"="B1","B2"="B2","C"="C","D"="D","E"="E","F"="F","G"="G","cladeI"="Clade I")

get_descendant_tips <- function(tree_obj, node_id) {
  edge <- tree_obj$edge
  ntip <- length(tree_obj$tip.label)
  children <- split(edge[,2], edge[,1])

  walk <- function(n) {
    if (n <= ntip) return(n)
    ch <- children[[as.character(n)]]
    if (is.null(ch)) return(integer(0))
    unlist(lapply(ch, walk), use.names = FALSE)
  }

  sort(unique(walk(node_id)))
}

find_monophyletic_node <- function(tree_obj, tips) {
  if (length(tips) < 2) return(NA_integer_)
  node <- getMRCA(tree_obj, tips)
  if (is.null(node) || is.na(node)) return(NA_integer_)
  descendants <- get_descendant_tips(tree_obj, node)
  expected <- sort(match(tips, tree_obj$tip.label))
  if (identical(descendants, expected)) return(node)
  NA_integer_
}

phy_nodes <- list()
for (pg in unique(meta$Phylogroup)) {
  pg_tips <- meta$label[meta$Phylogroup == pg]
  node <- find_monophyletic_node(tree, pg_tips)
  if (!is.na(node)) phy_nodes[[pg]] <- node
}

cat("\nStrictly monophyletic phylogroups:\n")
print(names(phy_nodes))

p_main <- ggtree(
  tree,
  layout = "fan",
  open.angle = open_angle,
  linewidth = 0.29,
  color = "#333333"
)

for (pg in names(phy_nodes)) {
  p_main <- p_main + geom_hilight(
    node = phy_nodes[[pg]],
    fill = phylo_cols[[pg]],
    alpha = 0.10,
    extend = 0.010
  )
}

p_main <- p_main %<+% meta

p_main <- p_main +
  geom_tippoint(
    aes(fill = Phylogroup, shape = Analysis_Group),
    size = 1.35,
    stroke = 0.20,
    color = "#202020"
  ) +
  scale_fill_manual(
    name = "Phylogroup",
    values = phylo_cols,
    breaks = intersect(phylo_levels, unique(meta$Phylogroup)),
    drop = FALSE
  ) +
  scale_shape_manual(
    name = "Clinical group",
    values = clinical_shapes,
    drop = FALSE
  )

# Custom main-tree labels.
# Focal/selected isolates are intentionally unlabeled here and shown only in zoom D.
# p_main$data already contains metadata after %<+%, so DO NOT join metadata again.
tip_df <- p_main$data %>%
  filter(isTip) %>%
  mutate(
    Main_Label_Show = ifelse(Is_Selected, "", Main_Label),
    label_angle = ifelse(angle > 90 & angle < 270, angle + 180, angle),
    label_hjust = ifelse(angle > 90 & angle < 270, 1, 0),
    # Keep labels close to tips and inside the annotation rings.
    label_x = x + 0.0012
  )

p_main <- p_main +
  geom_text(
    data = tip_df %>% filter(Main_Label_Show != ""),
    aes(
      x = label_x,
      y = y,
      label = Main_Label_Show,
      angle = label_angle,
      hjust = label_hjust
    ),
    inherit.aes = FALSE,
    size = main_label_size,
    color = "#1A1A1A",
    check_overlap = TRUE
  )

st_track <- data.frame(Major_ST = meta$Major_ST, row.names = meta$label)
p_main <- p_main + ggnewscale::new_scale_fill()
p_main <- gheatmap(
  p_main,
  st_track,
  offset = 0.020,
  width = 0.032,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major sequence type",
    values = st_cols,
    breaks = st_levels,
    drop = FALSE,
    na.value = "#F2F2F2"
  )

sero_track <- data.frame(Major_Serotype = meta$Major_Serotype, row.names = meta$label)
p_main <- p_main + ggnewscale::new_scale_fill()
p_main <- gheatmap(
  p_main,
  sero_track,
  offset = 0.006,
  width = 0.026,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major serotype",
    values = sero_cols,
    breaks = sero_levels,
    drop = FALSE,
    na.value = "#F2F2F2"
  )

for (pg in names(phy_nodes)) {
  pg_label <- if (pg %in% names(pretty_pg)) pretty_pg[[pg]] else pg
  p_main <- p_main + geom_cladelab(
    node = phy_nodes[[pg]],
    label = pg_label,
    color = "#222222",
    fontsize = 3.0,
    fontface = "bold",
    offset = 0.005,
    offset.text = 0.002,
    barsize = 0.20,
    align = TRUE
  )
}

top_value_text <- function(x, prefix = "", empty = "NA") {
  x <- x[!is.na(x) & x != "" & x != "-"]
  if (length(x) == 0) return(empty)
  tab <- sort(table(x), decreasing = TRUE)
  v <- names(tab)[1]
  n <- as.integer(tab[1])
  paste0(prefix, v, " (n=", n, ")")
}

p_main <- p_main +
  labs(
    title = expression("A. Core-genome phylogeny of 189 " * italic("Escherichia coli") * " isolates"),
    subtitle = "Panaroo core-genome alignment | IQ-TREE maximum-likelihood phylogeny",
    caption = "Main-tree labels indicate Master_ID; focal selected isolates are labelled only in panel D. Colored sectors denote strictly monophyletic Clermont phylogroups; outer rings show major sequence type and serotype."
  ) +
  theme(
    plot.title = element_text(face="bold", size=16),
    plot.subtitle = element_text(size=9.5, color="#444444"),
    plot.caption = element_text(size=7.5, color="#555555", hjust=0),
    legend.title = element_text(face="bold", size=9.5),
    legend.text = element_text(size=7.8),
    legend.key.size = unit(0.32, "cm"),
    legend.spacing.y = unit(0.04, "cm"),
    plot.margin = margin(5,5,5,5)
  )

make_zoom_panel <- function(
  tree_obj,
  meta_obj,
  ids,
  title_text,
  panel_letter,
  bootstrap_min = 70
) {
  ids <- unique(ids[ids %in% tree_obj$tip.label])

  if (length(ids) < 2) {
    return(
      ggplot() + theme_void() +
        labs(title = paste0(panel_letter, ". ", title_text))
    )
  }

  sub_tree <- keep.tip(tree_obj, ids)
  sub_tree <- ladderize(sub_tree)

  sub_meta <- meta_obj %>%
    filter(label %in% ids) %>%
    select(label, Master_ID, Analysis_Group, Phylogroup, ST, Serotype, Zoom_Label)

  n_tip <- length(sub_tree$tip.label)

  label_size <- if (n_tip >= 25) {
    1.70
  } else if (n_tip >= 15) {
    2.00
  } else if (n_tip >= 8) {
    2.30
  } else {
    2.60
  }

  point_size <- if (n_tip >= 20) 1.8 else 2.3

  # concise per-panel summary to make zooms denser and more informative
  clin_tab <- table(sub_meta$Analysis_Group)
  clin_txt <- paste(paste(names(clin_tab), as.integer(clin_tab), sep='='), collapse=' | ')
  st_txt <- top_value_text(sub_meta$ST, prefix = 'ST', empty = 'NA')
  sero_txt <- top_value_text(sub_meta$Serotype, prefix = '', empty = 'NA')
  subtitle_txt <- paste0('n=', n_tip, ' | dominant ST: ', st_txt,
                         ' | dominant serotype: ', sero_txt,
                         ' | groups: ', clin_txt)

  pz <- ggtree(
    sub_tree,
    layout = 'rectangular',
    linewidth = 0.42,
    color = '#333333'
  )

  # Robust bootstrap extraction from ape::phylo node.label
  boot_tbl <- data.frame(
    node = seq.int(n_tip + 1, n_tip + sub_tree$Nnode),
    raw_label = if (is.null(sub_tree$node.label)) rep(NA_character_, sub_tree$Nnode) else as.character(sub_tree$node.label),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      raw_label = ifelse(is.na(raw_label), '', raw_label),
      Bootstrap = suppressWarnings(as.numeric(sub('/.*$', '', raw_label)))
    ) %>%
    filter(!is.na(Bootstrap), Bootstrap >= bootstrap_min)

  coords_tbl <- pz$data %>%
    select(node, x, y, isTip)

  boot_df <- boot_tbl %>%
    inner_join(coords_tbl, by = 'node') %>%
    filter(!isTip)

  pz <- pz %<+% sub_meta

  pz <- pz +
    geom_tippoint(
      aes(fill = Phylogroup, shape = Analysis_Group),
      size = point_size,
      stroke = 0.30,
      color = '#202020'
    ) +
    scale_fill_manual(
      values = phylo_cols,
      breaks = intersect(phylo_levels, unique(sub_meta$Phylogroup)),
      drop = FALSE,
      guide = 'none'
    ) +
    scale_shape_manual(
      values = clinical_shapes,
      drop = FALSE,
      guide = 'none'
    ) +
    geom_tiplab(
      aes(label = Zoom_Label),
      size = label_size,
      align = TRUE,
      linetype = 'dotted',
      linesize = 0.18,
      offset = 0.010,
      color = '#161616'
    )

  if (nrow(boot_df) > 0) {
    pz <- pz +
      geom_text(
        data = boot_df,
        aes(x = x + 0.0035, y = y + 0.12, label = Bootstrap),
        inherit.aes = FALSE,
        size = 2.15,
        hjust = 0,
        vjust = 0,
        color = '#4F4F4F',
        fontface = 'bold'
      )
  }

  pz <- pz +
    labs(
      title = paste0(panel_letter, '. ', title_text),
      subtitle = subtitle_txt
    ) +
    theme_tree() +
    theme(
      plot.title = element_text(face = 'bold', size = 11, hjust = 0),
      plot.subtitle = element_text(size = 8.3, color = '#4C4C4C', hjust = 0),
      plot.background = element_rect(
        fill = 'white',
        color = '#D0D0D0',
        linewidth = 0.45
      ),
      panel.background = element_rect(fill = 'white', color = NA),
      plot.margin = margin(8, 18, 8, 8)
    )

  pz
}

ids_st131 <- meta %>%
  filter(Phylogroup == "B2", ST == "131") %>%
  pull(label)

zoom_b <- make_zoom_panel(
  tree, meta, ids_st131,
  "B2 / ST131 cluster",
  "B",
  bootstrap_min = zoom_bootstrap_min
)

ids_cladeI <- meta %>%
  filter(Phylogroup == "cladeI") %>%
  pull(label)

zoom_c <- make_zoom_panel(
  tree, meta, ids_cladeI,
  "Clade I",
  "C",
  bootstrap_min = zoom_bootstrap_min
)

zoom_d <- make_zoom_panel(
  tree, meta, selected_ids,
  "Focal isolates",
  "D",
  bootstrap_min = zoom_bootstrap_min
)

legend <- cowplot::get_legend(
  p_main + theme(legend.position="right", legend.box="vertical")
)

p_main_clean <- p_main + theme(legend.position="none")

right_zoom <- cowplot::plot_grid(
  zoom_b, zoom_c, zoom_d,
  ncol = 1,
  rel_heights = c(1.35, 0.85, 0.85),
  align = "v"
)

right_complete <- cowplot::plot_grid(
  right_zoom,
  legend,
  nrow = 1,
  rel_widths = c(1.0, 0.40)
)

final_plot <- cowplot::plot_grid(
  p_main_clean,
  right_complete,
  nrow = 1,
  rel_widths = c(1.45, 1.0),
  align = "h"
)

png_file <- paste0(out_prefix, ".png")
pdf_file <- paste0(out_prefix, ".pdf")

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

cat("\n==============================================\n")
cat("MULTIPANEL PHYLOGENY V5 COMPLETE\n")
cat("==============================================\n")
cat("\nPNG:\n", png_file, "\n")
cat("\nPDF:\n", pdf_file, "\n")
