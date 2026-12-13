# Circular phylogeny of the ASVs in the 10K table. The largest clades made up
# almost entirely of one lineage are labeled, and three rings show the share of
# each clade's ASVs detected in soil, porewater, and sediment. A descriptive
# overview of the diversity sampled; no tests.

library(here)
library(ape)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggtree)

source(here("analysis", "figure_style.R"))

# 1. Settings ---------------------------------------------------------------------
data_dir <- here("data", "derived", "microbial_diversity_2016")
tree_file <- here("results", "phylogeny_2016", "asv_tree_screened_fasttree.nwk")
table_path <- here("results", "diversity_2016", "tables", "asv_tree_clades.csv")
figure_dir <- here("figures", "supplement", "asv_tree")
habitats <- c(soil = "Soil", hyporheic = "Porewater", sediment = "Sediment")

# A labeled clade has at least this many ASVs, and at least this share of them
# belong to one lineage. A clade from a lineage that forms several clades is
# named for its class when one class makes up most of it.
min_clade_asvs <- 200
min_lineage_share <- 0.95
min_class_share <- 0.90

# Ring width and spacing are fractions of the longest root-to-tip distance.
ring_width <- 0.08
ring_gap <- 0.008
open_angle <- 22
tree_panel_size <- 6
branch_width <- 0.08

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read the 10K table, sample habitats, and taxonomy ------------------------------
counts_table <- read.csv(file.path(data_dir, "asv_counts_10k.csv"), check.names = FALSE)
metadata <- read.csv(file.path(data_dir, "sample_metadata.csv"), stringsAsFactors = FALSE)
catalog <- read.csv(file.path(data_dir, "asv_metadata_screened.csv"),
  stringsAsFactors = FALSE, na.strings = c("", "NA"))

counts <- as.matrix(counts_table[, -1])
rownames(counts) <- counts_table$asv_id
sample_habitat <- metadata$habitat[match(colnames(counts), metadata$sample_id)]

# 3. Prune the master tree and root it on the Archaea --------------------------------
# This root is for display; UniFrac and iCAMP use a midpoint root.
tree <- read.tree(tree_file)
tree <- keep.tip(tree, rownames(counts))
archaea <- intersect(catalog$asv_id[catalog$Kingdom == "Archaea"], tree$tip.label)
tree <- root(tree, outgroup = archaea, resolve.root = TRUE)

# Put taxonomy and detections in the order of the tree tips.
taxonomy <- catalog[match(tree$tip.label, catalog$asv_id), ]
detected <- matrix(FALSE, Ntip(tree), length(habitats),
  dimnames = list(tree$tip.label, names(habitats)))
for (habitat in names(habitats)) {
  habitat_counts <- counts[tree$tip.label, sample_habitat == habitat]
  detected[, habitat] <- rowSums(habitat_counts) > 0
}

# Lineages are phyla, with Pseudomonadota split into its classes and the
# Archaea kept together.
taxonomy$lineage <- taxonomy$Phylum
pseudomonadota <- which(taxonomy$Phylum == "Pseudomonadota")
taxonomy$lineage[pseudomonadota] <- taxonomy$Class[pseudomonadota]
taxonomy$lineage[taxonomy$Kingdom == "Archaea"] <- "Archaea"

# 4. Find the largest clades dominated by one lineage --------------------------------
# Count the tips below every node, in total and by lineage, by passing counts
# from the tips toward the root.
lineage_sizes <- table(taxonomy$lineage)
lineages <- names(lineage_sizes)[lineage_sizes >= min_clade_asvs]
n_tips <- Ntip(tree)
n_nodes <- n_tips + Nnode(tree)
node_tips <- c(rep(1, n_tips), rep(0, Nnode(tree)))
node_lineage_tips <- matrix(0, n_nodes, length(lineages), dimnames = list(NULL, lineages))
for (lineage in lineages) {
  node_lineage_tips[which(taxonomy$lineage == lineage), lineage] <- 1
}
edges <- reorder(tree, "postorder")$edge
for (i in seq_len(nrow(edges))) {
  parent <- edges[i, 1]
  child <- edges[i, 2]
  node_tips[parent] <- node_tips[parent] + node_tips[child]
  node_lineage_tips[parent, ] <- node_lineage_tips[parent, ] + node_lineage_tips[child, ]
}

# Keep a qualifying node only if no node above it also qualifies, so clades are
# the largest possible and never overlap. Reversed edges run root to tip.
lineage_share <- node_lineage_tips / node_tips
qualifies <- node_tips >= min_clade_asvs &
  apply(lineage_share, 1, max) >= min_lineage_share
inside_clade <- rep(FALSE, n_nodes)
for (i in rev(seq_len(nrow(edges)))) {
  inside_clade[edges[i, 2]] <- inside_clade[edges[i, 1]] | qualifies[edges[i, 1]]
}
clade_nodes <- which(qualifies & !inside_clade)
clades <- data.frame(
  node = clade_nodes,
  lineage = lineages[max.col(lineage_share[clade_nodes, ])],
  asvs = node_tips[clade_nodes]
)

# 5. Place, name, and summarize each clade ------------------------------------------
tree_plot <- ggtree(tree, layout = "fan", open.angle = open_angle,
  linewidth = branch_width, color = "gray35")
positions <- tree_plot$data
tips <- positions[match(tree$tip.label, positions$label), ]

clades$label <- clades$lineage
for (i in seq_len(nrow(clades))) {
  members <- match(extract.clade(tree, clades$node[i])$tip.label, tree$tip.label)
  clades$start[i] <- min(tips$y[members]) - 0.5
  clades$end[i] <- max(tips$y[members]) + 0.5
  clades$angle[i] <- mean(range(tips$angle[members]))
  for (habitat in names(habitats)) {
    clades[i, habitat] <- mean(detected[members, habitat])
  }
  class_share <- sort(table(taxonomy$Class[members]), decreasing = TRUE) / length(members)
  several_clades <- sum(clades$lineage == clades$lineage[i]) > 1
  if (several_clades && class_share[1] >= min_class_share) {
    clades$label[i] <- names(class_share)[1]
  }
}
clades$node_depth <- positions$x[match(clades$node, positions$node)]
clades <- arrange(clades, start)

write.csv(
  clades |>
    select(label, lineage, asvs, soil, porewater = hyporheic, sediment) |>
    mutate(across(c(soil, porewater, sediment), \(share) round(share, 3))),
  table_path,
  row.names = FALSE
)

# 6. Draw the tree, clade wedges, rings, and labels ----------------------------------
tree_depth <- max(tips$x)
ring_start <- tree_depth * (1.02 + (ring_width + ring_gap) * (seq_along(habitats) - 1))
names(ring_start) <- names(habitats)
label_start <- max(ring_start) + tree_depth * (ring_width + 0.03)

rings <- clades |>
  select(start, end, all_of(names(habitats))) |>
  pivot_longer(all_of(names(habitats)), names_to = "habitat", values_to = "share") |>
  mutate(inner = ring_start[habitat], outer = inner + tree_depth * ring_width)

# Alternating gray wedges connect each clade to its ring segments. Labels on
# the left half are turned so that they read outward from the circle.
clades$wedge_color <- rep(c("gray95", "gray88"), length.out = nrow(clades))
clades$left_side <- clades$angle > 90 & clades$angle < 270
wedges <- geom_rect(data = clades, inherit.aes = FALSE, fill = clades$wedge_color,
  aes(xmin = node_depth, xmax = ring_start[1], ymin = start, ymax = end))
tree_plot$layers <- c(wedges, tree_plot$layers)

tree_plot <- tree_plot +
  geom_rect(data = rings, inherit.aes = FALSE, color = "white", linewidth = 0.25,
    aes(xmin = inner, xmax = outer, ymin = start, ymax = end, fill = share)) +
  geom_text(data = clades, inherit.aes = FALSE, size = figure_label_size,
    aes(x = label_start, y = (start + end) / 2, label = label,
      angle = ifelse(left_side, angle + 180, angle),
      hjust = ifelse(left_side, 1, 0))) +
  annotate("text", x = ring_start + tree_depth * ring_width / 2, y = 0,
    label = paste0(habitats, " "), angle = 90, hjust = 1, size = figure_label_size) +
  scale_fill_viridis_c(name = "Share of clade's ASVs detected", limits = c(0, 1),
    labels = scales::label_percent(),
    guide = guide_colorbar(title.position = "top", barwidth = unit(2, "in"),
      barheight = unit(0.12, "in"))) +
  figure_theme +
  theme(
    panel.border = element_blank(),
    panel.background = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    # Room for the labels that extend past the panel toward the legend.
    legend.box.spacing = unit(0.3, "in"),
    plot.margin = margin(30, 36, 4, 36)
  ) +
  fixed_panels(tree_panel_size, tree_panel_size)

save_figure(tree_plot, file.path(figure_dir, "2016_asv_tree_circular.png"))

message("Labeled ", nrow(clades), " clades holding ", sum(clades$asvs), " of ",
  n_tips, " ASVs.")
