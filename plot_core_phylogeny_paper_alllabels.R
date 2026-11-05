suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
  library(ggnewscale)
  library(dplyr)
  library(readr)
  library(optparse)
  library(tibble)
})

# ============================================================
# ARGUMENTS
# ============================================================
option_list <- list(
  make_option("--tree", type = "character"),
  make_option("--meta", type = "character"),
  make_option("--labels", type = "character", default = NULL),
  make_option("--out_prefix", type = "character"),
  make_option("--top_n_st", type = "integer", default = 8),
  make_option("--top_n_serotype", type = "integer", default = 6),
  make_option("--open_angle", type = "double", default = 22)
)

opt <- parse_args(OptionParser(option_list = option_list))

# ============================================================
# INPUT
# ============================================================
tree <- read.tree(opt$tree)

meta <- read_tsv(opt$meta, show_col_types = FALSE) %>%
  mutate(
    ST = as.character(ST),
    Serotype = as.character(Serotype),
    Experiment_Accession = as.character(Experiment_Accession),
    Master_ID = as.character(Master_ID),
    Analysis_Group = as.character(Analysis_Group),
    Phylogroup = as.character(Phylogroup)
  )

stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$Experiment_Accession))

# label external isolates of interest
selected_ids <- character(0)
if (!is.null(opt$labels) && file.exists(opt$labels)) {
  selected_ids <- readLines(opt$labels, warn = FALSE) |> trimws()
  selected_ids <- selected_ids[selected_ids != ""]
}

# ============================================================
# MAJOR CATEGORIES
# ============================================================
top_st <- meta %>%
  filter(ST != "-", !is.na(ST), ST != "") %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = opt$top_n_st) %>%
  pull(ST)

top_sero <- meta %>%
  filter(Serotype != "-", !is.na(Serotype), Serotype != "") %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = opt$top_n_serotype) %>%
  pull(Serotype)

meta2 <- meta %>%
  mutate(
    label = Experiment_Accession,
    Major_ST = case_when(
      ST %in% top_st ~ paste0("ST", ST),
      ST == "-" | is.na(ST) | ST == "" ~ "Unassigned",
      TRUE ~ "Other ST"
    ),
    Major_Serotype = case_when(
      Serotype %in% top_sero ~ Serotype,
      TRUE ~ "Other / untyped"
    ),
    Clinical_group = Analysis_Group,
    Selected = ifelse(Experiment_Accession %in% selected_ids, "Selected", "Other"),
    TipLabel = Master_ID,
    Selected_Label = ifelse(
      Experiment_Accession %in% selected_ids,
      paste0(Master_ID, " | ST", ST, " | ", Serotype),
      NA_character_
    )
  )

# ============================================================
# FACTOR ORDER
# ============================================================
phy_levels <- c("A","B1","B2","C","cladeI","D","E","F","G")
meta2$Phylogroup <- factor(meta2$Phylogroup, levels = phy_levels)

st_levels <- c("Other ST", paste0("ST", top_st), "Unassigned")
st_levels <- unique(st_levels)
meta2$Major_ST <- factor(meta2$Major_ST, levels = st_levels)

sero_levels <- c(top_sero, "Other / untyped")
sero_levels <- unique(sero_levels)
meta2$Major_Serotype <- factor(meta2$Major_Serotype, levels = sero_levels)

meta2$Clinical_group <- factor(
  meta2$Clinical_group,
  levels = c("Bloodstream/invasive", "Intestinal carriage")
)

# ============================================================
# COLORS
# ============================================================
phy_cols <- c(
  "A" = "#F8766D",
  "B1" = "#D89000",
  "B2" = "#A3A500",
  "C" = "#39B600",
  "cladeI" = "#00BF7D",
  "D" = "#00B0F6",
  "E" = "#619CFF",
  "F" = "#C77CFF",
  "G" = "#F564E3"
)

clin_cols <- c(
  "Bloodstream/invasive" = "#333333",
  "Intestinal carriage" = "#999999"
)

st_palette <- c(
  "Other ST" = "#E5E5E5",
  "Unassigned" = "#8C8C8C",
  "ST127" = "#C49A00",
  "ST131" = "#B8860B",
  "ST155" = "#1B9E77",
  "ST216" = "#00A65A",
  "ST2690" = "#00BFC4",
  "ST38" = "#3C8DCC",
  "ST405" = "#D67E46",
  "ST48" = "#00A087"
)

# if top ST changes, auto-fill missing levels with hue palette
missing_st <- setdiff(levels(meta2$Major_ST), names(st_palette))
if (length(missing_st) > 0) {
  extra <- scales::hue_pal()(length(missing_st))
  names(extra) <- missing_st
  st_palette <- c(st_palette, extra)
}
st_palette <- st_palette[levels(meta2$Major_ST)]

sero_palette <- c(
  "O102:H6" = "#E1A67A",
  "O154:H4" = "#3EC1C9",
  "O25:H4" = "#7FB069",
  "O6:H31" = "#B2A14A",
  "O88:H16" = "#B39DDB",
  "O9:H11" = "#6BAED6",
  "Other / untyped" = "#E5E5E5"
)

missing_sero <- setdiff(levels(meta2$Major_Serotype), names(sero_palette))
if (length(missing_sero) > 0) {
  extra <- scales::hue_pal()(length(missing_sero))
  names(extra) <- missing_sero
  sero_palette <- c(sero_palette, extra)
}
sero_palette <- sero_palette[levels(meta2$Major_Serotype)]

# ============================================================
# TREE + JOIN DATA
# ============================================================
tree_plot <- ggtree(
  tree,
  layout = "fan",
  open.angle = opt$open_angle,
  size = 0.30
)

tree_data <- tree_plot$data

tip_df <- tree_data %>%
  filter(isTip) %>%
  select(label, node, x, y, angle, isTip)

meta_plot <- meta2 %>%
  select(
    label, Master_ID, Clinical_group, Phylogroup,
    Major_ST, Major_Serotype, TipLabel, Selected_Label
  ) %>%
  left_join(tip_df, by = "label")

# for background phylogroup sectors if monophyletic
get_mrca_safe <- function(tree_obj, tips) {
  if (length(tips) < 2) return(NA_integer_)
  ape::getMRCA(tree_obj, tips)
}

phy_sector <- lapply(levels(droplevels(meta2$Phylogroup)), function(pg) {
  tips <- meta2 %>% filter(Phylogroup == pg) %>% pull(label)
  if (length(tips) < 2) return(NULL)

  node <- get_mrca_safe(tree, tips)
  if (is.na(node)) return(NULL)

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

  desc <- get_descendant_tips(tree, node)
  tip_ids <- sort(match(tips, tree$tip.label))

  if (!identical(desc, tip_ids)) return(NULL)

  ys <- tip_df %>% filter(label %in% tips) %>% pull(y)
  data.frame(
    Phylogroup = pg,
    ymin = min(ys) - 0.5,
    ymax = max(ys) + 0.5
  )
}) %>% bind_rows()

xmax_tree <- max(tree_data$x, na.rm = TRUE)

# ============================================================
# CLEAN DATA FOR OUTER RINGS
# Do not carry x/y/angle into geom_fruit()
# ============================================================

ring_st <- meta2 %>%
  select(label, Major_ST)

ring_serotype <- meta2 %>%
  select(label, Major_Serotype)

# ============================================================
# BUILD PLOT
# ============================================================
p <- tree_plot

# monophyletic sector shading
if (nrow(phy_sector) > 0) {
  p <- p +
    geom_rect(
      data = phy_sector,
      inherit.aes = FALSE,
      aes(
        xmin = xmax_tree + 0.08,
        xmax = xmax_tree + 0.60,
        ymin = ymin,
        ymax = ymax,
        fill = Phylogroup
      ),
      alpha = 0.10,
      color = NA
    ) +
    scale_fill_manual(values = phy_cols, guide = "none")
}

# inner points: phylogroup
p <- p +
  new_scale_fill() +
  geom_tippoint(
    data = meta_plot,
    aes(fill = Phylogroup, shape = Clinical_group),
    size = 2.6,
    stroke = 0.25,
    color = "black"
  ) +
  scale_fill_manual(values = phy_cols, name = "Phylogroup") +
  scale_shape_manual(
    values = c("Bloodstream/invasive" = 21, "Intestinal carriage" = 24),
    name = "Clinical group"
  )

# ALL SAMPLE LABELS
p <- p +
  geom_tiplab(
    data = meta_plot,
    aes(label = TipLabel),
    size = 1.55,
    align = TRUE,
    linesize = 0.20,
    linetype = 1,
    offset = 0.55,
    color = "black"
  )

# selected informative labels
selected_plot <- meta_plot %>% filter(!is.na(Selected_Label))
if (nrow(selected_plot) > 0) {
  p <- p +
    geom_tiplab(
      data = selected_plot,
      aes(label = Selected_Label),
      size = 1.9,
      fontface = "bold",
      offset = 1.15,
      color = "black"
    )
}

# track 1: major ST
p <- p +
  new_scale_fill() +
  geom_fruit(
    data = ring_st,
    geom = geom_tile,
    mapping = aes(y = label, x = 1, fill = Major_ST),
    offset = 1.95,
    width = 0.22
  ) +
  scale_fill_manual(values = st_palette, name = "Major sequence type")

# track 2: major serotype
p <- p +
  new_scale_fill() +
  geom_fruit(
    data = ring_serotype,
    geom = geom_tile,
    mapping = aes(y = label, x = 1, fill = Major_Serotype),
    offset = 2.20,
    width = 0.22
  ) +
  scale_fill_manual(values = sero_palette, name = "Major serotype")

# phylogroup text on top of sectors
if (nrow(phy_sector) > 0) {
  sector_labs <- phy_sector %>%
    mutate(y = (ymin + ymax) / 2, x = xmax_tree + 0.66)

  p <- p +
    geom_text(
      data = sector_labs,
      inherit.aes = FALSE,
      aes(x = x, y = y, label = Phylogroup),
      size = 4.2,
      fontface = "bold"
    )
}

# theme
p <- p +
  xlim(0, xmax_tree + 3.8) +
  ggtitle("Core-genome phylogeny of 189 Escherichia coli isolates") +
  labs(
    subtitle = "Panaroo core-genome alignment; IQ-TREE maximum-likelihood phylogeny",
    caption = "Colored sectors indicate strictly monophyletic Clermont phylogroups. Outer tracks show major sequence type and serotype."
  ) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 13),
    plot.caption = element_text(size = 10, color = "grey35"),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.50, "cm"),
    plot.margin = margin(20, 25, 20, 25)
  )

# ============================================================
# SAVE
# ============================================================
pdf_file <- paste0(opt$out_prefix, ".pdf")
png_file <- paste0(opt$out_prefix, ".png")

ggsave(pdf_file, p, width = 18, height = 18, limitsize = FALSE, device = cairo_pdf)
ggsave(png_file, p, width = 18, height = 18, dpi = 400, limitsize = FALSE)

cat("PNG:\n", png_file, "\n\n", sep = "")
cat("PDF:\n", pdf_file, "\n", sep = "")
