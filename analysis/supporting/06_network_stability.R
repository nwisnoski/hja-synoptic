# Extract exploratory stable-link groups from completed segment-removal refits.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(igraph)
library(ggplot2)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
test_run <- FALSE
minimum_support <- 0.8
minimum_nodes_per_type <- 3L
figures_dir <- here("figures", "supplement", "networks")
figure_prefix <- "2016_sediment_bipartite"
display_group_rank <- 1L
node_colors <- c(
  Acidobacteriota = "#009E73",
  Pseudomonadota = "#0072B2",
  Gemmatimonadota = "#E69F00",
  "Other phyla" = "#999999",
  "Molecular feature" = "#333333"
)
# The network drawing has no axes. Text sizes, the vertical spacing of nodes,
# and the exporter come from figure_style.R and the settings here.
plot_theme <- theme_void(base_size = figure_text_size) +
  theme(
    text = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = figure_small_text_size),
    plot.margin = margin(4, 6, 4, 4)
  )
network_width <- 4.5
node_spacing <- 0.13
results_dir <- here("results", "fticr_2016", "bipartite_networks")
if (test_run) {
  results_dir <- here("results", "fticr_2016", "bipartite_network_pilot")
  figure_prefix <- "pilot_2016_sediment_bipartite"
}

# 2. Retain stable positive links with the same direction after adjustment --------
# A stable link passes the threshold, and keeps its two ends in one module, in
# at least 80% of the segment-removal refits, and its partial phi is positive.
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
edges <- read_csv(file.path(results_dir, "candidate_edges.csv"),
  show_col_types = FALSE)
mapping <- read_csv(file.path(results_dir, "feature_pattern_map.csv"),
  show_col_types = FALSE)
asvs <- read_csv(file.path(results_dir, "asv_module_taxonomy.csv"),
  show_col_types = FALSE)
molecules <- read_csv(file.path(results_dir, "molecular_module_properties.csv"),
  show_col_types = FALSE)
refits <- read_csv(file.path(results_dir, "leave_segment_out_memberships.csv"),
  show_col_types = FALSE)

stable_edges <- edges %>%
  filter(
    sign == "Positive",
    segment_threshold_support >= minimum_support,
    segment_coassignment >= minimum_support,
    partial_phi > 0
  )
# With no stable links, every table below would be written empty.
stopifnot(nrow(stable_edges) > 0)

# Each connected component of the stable links is one group ("core").
graph <- graph_from_data_frame(
  select(stable_edges, asv_pattern, molecular_pattern), directed = FALSE)
membership <- components(graph)$membership
nodes <- tibble(pattern_id = names(membership), core = unname(membership)) %>%
  left_join(distinct(mapping, node_type, pattern_id), by = "pattern_id")
stable_edges <- stable_edges %>%
  left_join(select(nodes, asv_pattern = pattern_id, core), by = "asv_pattern")
write_csv(stable_edges, file.path(results_dir, "stable_core_edges.csv"))
write_csv(nodes, file.path(results_dir, "stable_core_patterns.csv"))
feature_membership <- mapping %>%
  left_join(select(nodes, pattern_id, core), by = "pattern_id")
write_csv(feature_membership,
  file.path(results_dir, "stable_core_feature_membership.csv"))

# Connected stable links can form a chain. Check all cross-type pairs in each
# resulting component, rather than assuming every pair has 80% co-membership.
segments <- sort(unique(refits$omitted_segment))
core_rows <- list()
for (core_id in sort(unique(nodes$core))) {
  in_core <- nodes$core == core_id
  core_asvs <- nodes$pattern_id[in_core & nodes$node_type == "ASV"]
  core_molecules <- nodes$pattern_id[in_core & nodes$node_type == "Molecular"]

  # Share of refits that put each ASV-molecule pair in the same module.
  pair_support <- matrix(0, length(core_asvs), length(core_molecules))
  for (segment in segments) {
    current <- filter(refits, omitted_segment == segment)
    row_labels <- current$module[match(core_asvs, current$pattern_id)]
    column_labels <- current$module[match(core_molecules, current$pattern_id)]
    same <- outer(row_labels, column_labels, "==")
    same[is.na(same)] <- FALSE
    pair_support <- pair_support + same / length(segments)
  }

  selected <- filter(stable_edges, core == core_id)
  original_asvs <- filter(asvs, pattern_id %in% core_asvs)
  original_molecules <- filter(molecules, pattern_id %in% core_molecules)
  phyla <- count(original_asvs, Phylum, sort = TRUE)
  core_rows[[length(core_rows) + 1L]] <- tibble(
    core = core_id,
    asv_patterns = length(core_asvs),
    molecular_patterns = length(core_molecules),
    original_asvs = nrow(original_asvs),
    original_molecular_features = nrow(original_molecules),
    stable_edges = nrow(selected),
    median_phi = median(selected$phi),
    mean_partial_phi = mean(selected$partial_phi),
    mean_edge_threshold_support = mean(selected$segment_threshold_support),
    mean_all_cross_pair_coassignment = mean(pair_support),
    minimum_cross_pair_coassignment = min(pair_support),
    fraction_cross_pairs_support_80 =
      mean(pair_support >= minimum_support - 1e-10),
    dominant_phylum = phyla$Phylum[1],
    dominant_phylum_asvs = phyla$n[1],
    mean_h_c = mean(original_molecules$hydrogen_carbon_ratio),
    mean_o_c = mean(original_molecules$oxygen_carbon_ratio),
    fraction_n = mean(original_molecules$nitrogen_count > 0),
    fraction_s = mean(original_molecules$sulfur_count > 0),
    fraction_p = mean(original_molecules$phosphorus_count > 0),
    substantive_group = length(core_asvs) >= minimum_nodes_per_type &
      length(core_molecules) >= minimum_nodes_per_type
  )
}
summary <- bind_rows(core_rows) %>%
  arrange(desc(stable_edges))
write_csv(summary, file.path(results_dir, "stable_core_summary.csv"))

core_of_pattern <- select(nodes, pattern_id, core)
core_asv_taxonomy <- asvs %>%
  left_join(core_of_pattern, by = "pattern_id") %>%
  filter(!is.na(core))
write_csv(core_asv_taxonomy,
  file.path(results_dir, "stable_core_asv_taxonomy.csv"))
core_molecular_properties <- molecules %>%
  left_join(core_of_pattern, by = "pattern_id") %>%
  filter(!is.na(core))
write_csv(core_molecular_properties,
  file.path(results_dir, "stable_core_molecular_properties.csv"))

# 3. Record the exploratory rule ------------------------------------------------
core_settings <- tibble(
  minimum_support,
  minimum_nodes_per_type,
  positive_partial_direction_required = TRUE,
  stable_links = nrow(stable_edges),
  connected_groups = nrow(summary),
  substantive_groups = sum(summary$substantive_group)
)
write_csv(core_settings, file.path(results_dir, "stable_core_settings.csv"))
print(filter(summary, substantive_group), width = Inf)

# 4. Draw the largest substantive stable-link group with traceable node labels ---
# ASVs sit in a column on the left, grouped by phylum; molecules sit on the
# right, placed near the average height of the ASVs they link to.
display_groups <- filter(summary, substantive_group)
if (nrow(display_groups) >= display_group_rank) {
  display_core <- display_groups$core[display_group_rank]
  pattern_labels <- mapping %>%
    group_by(pattern_id) %>%
    summarize(
      representative_id = first(representative_id),
      original_features = n(),
      .groups = "drop"
    )
  asv_phyla <- select(asvs, feature_id, Phylum)

  asv_nodes <- nodes %>%
    filter(core == display_core, node_type == "ASV") %>%
    left_join(pattern_labels, by = "pattern_id") %>%
    left_join(asv_phyla, by = c("representative_id" = "feature_id")) %>%
    mutate(color_group = if_else(Phylum %in% names(node_colors), Phylum,
      "Other phyla")) %>%
    arrange(color_group, representative_id) %>%
    mutate(
      x = 0,
      y = row_number(),
      label = if_else(original_features > 1,
        paste0(representative_id, " (+", original_features - 1L, ")"),
        representative_id)
    )

  selected_edges <- stable_edges %>%
    filter(core == display_core) %>%
    left_join(select(asv_nodes, asv_pattern = pattern_id, y),
      by = "asv_pattern")
  mean_asv_positions <- selected_edges %>%
    group_by(pattern_id = molecular_pattern) %>%
    summarize(mean_asv_position = mean(y), .groups = "drop")
  molecular_nodes <- nodes %>%
    filter(core == display_core, node_type == "Molecular") %>%
    left_join(pattern_labels, by = "pattern_id") %>%
    left_join(mean_asv_positions, by = "pattern_id") %>%
    arrange(mean_asv_position, representative_id) %>%
    mutate(
      x = 1,
      y = seq(1, nrow(asv_nodes), length.out = n()),
      color_group = "Molecular feature",
      label = representative_id
    )

  displayed_nodes <- bind_rows(asv_nodes, molecular_nodes)
  displayed_edges <- selected_edges %>%
    rename(y_start = y) %>%
    left_join(select(molecular_nodes, molecular_pattern = pattern_id, y_end = y),
      by = "molecular_pattern")
  core_plot <- ggplot() +
    geom_segment(data = displayed_edges,
      aes(x = 0, xend = 1, y = y_start, yend = y_end),
      color = "#0072B2", alpha = 0.25, linewidth = 0.35) +
    geom_point(data = displayed_nodes,
      aes(x, y, color = color_group, shape = node_type),
      size = figure_point_size) +
    geom_text(data = asv_nodes, aes(x = -0.025, y, label = label), hjust = 1,
      size = figure_label_size) +
    geom_text(data = molecular_nodes, aes(x = 1.025, y, label = label),
      hjust = 0, size = figure_label_size) +
    scale_color_manual(values = node_colors, name = NULL) +
    scale_shape_manual(values = c(ASV = 16, Molecular = 15), guide = "none") +
    coord_cartesian(xlim = c(-0.55, 1.5), ylim = c(0, nrow(asv_nodes) + 1)) +
    plot_theme +
    fixed_panels(network_width, node_spacing * (nrow(asv_nodes) + 1))
  save_figure(core_plot,
    file.path(figures_dir, paste0(figure_prefix, "_stable_group.pdf")))
  write_csv(displayed_nodes,
    file.path(results_dir, "stable_group_figure_nodes.csv"))
}
