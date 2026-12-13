# Figures 4 and 5: the taxa that stream sediment shares with soil. Figure 4 asks
# where the soil-core share of sediment reads is high and whether porewater
# carries the same share; Figure 5 asks which taxa the soil-core ASVs are.
# Soil-core ASVs occur in at least five of the 15 soils and are defined from the
# soil samples alone in 04_microbial_tables.R.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(igraph)
library(spdep)
library(ggplot2)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
data_dir <- here("data", "derived", "soil_porewater_sediment_2016")
soil_core_results_dir <- here("results", "diversity_2016", "soil_affinity")
soil_core_figures_dir <- here("figures", "supplement", "soil_affinity")
manuscript_dir <- here("figures", "manuscript")

target_depth <- 10000L
n_permutations <- 9999L
soil_core_seed <- 20261116L
significance_threshold <- 0.05
# The major fork of the network: segment 134 drains the north branch and
# segment 39 the upper Lookout branch; they meet 7.7 km from the outlet.
north_segment <- 134
lookout_segment <- 39
distance_tolerance_m <- 1
# Number of soil-core lineages shown in Figure 5: the most abundant in
# soil, so the figure shows the lineages that dominate soils rather than taxa
# that are rare in soil and common elsewhere.
n_ranked_lineages <- 25L

# Plot details. Habitat colors and shapes match Figure 1. Text sizes, panel
# sizes, and the exporter come from figure_style.R. The theme is also set as
# the default, which patchwork uses for the outer margin of Figure 4.
habitat_labels <- c(soil = "Soil", sediment = "Sediment", hyporheic = "Porewater")
habitat_colors <- c(soil = "#D55E00", sediment = "#009E73", hyporheic = "#0072B2")
habitat_shapes <- c(soil = 17, sediment = 16, hyporheic = 15)
map_point_size <- 1.5 * figure_point_size
# Height of one lineage row in Figure 5, in inches.
lineage_row_height <- 0.16
plot_theme <- figure_theme
theme_set(plot_theme)

# 2. Read the cohort ------------------------------------------------------------
for (directory in c(manuscript_dir, soil_core_figures_dir, soil_core_results_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
counts_path <- here("data", "derived", "microbial_diversity_2016", "asv_counts_10k.csv")
metadata_path <- file.path(data_dir, "sample_metadata.csv")
pair_audit_path <- file.path(data_dir, "sediment_porewater_pair_audit.csv")
soil_asvs_path <- file.path(data_dir, "soil_asvs.csv")
taxonomy_path <- here("data", "derived", "microbial_diversity_2016",
  "asv_metadata_screened.csv")
centerline_path <- here("data", "StreamCenterline.csv")

# ASVs are rows and samples are columns.
count_table <- read_csv(counts_path, show_col_types = FALSE)
counts <- as.matrix(count_table[, -1])
rownames(counts) <- count_table$asv_id
metadata <- read_csv(metadata_path, col_types = cols(site_code = col_character()),
  show_col_types = FALSE)
# Put the metadata rows in the order of the count columns.
metadata <- metadata[match(colnames(counts), metadata$sample_id), ]
stopifnot(identical(metadata$sample_id, colnames(counts)))

# Soil-core ASVs occur in at least five of the 15 soils (04_microbial_tables.R).
soil_asvs <- read_csv(soil_asvs_path, show_col_types = FALSE)
in_core <- rownames(counts) %in% soil_asvs$asv_id[soil_asvs$soil_core]

# The 18 paired sites. Their order sets the sign-flip draws of the paired test.
pairs <- read_csv(pair_audit_path, col_types = cols(site_code = col_character()),
  show_col_types = FALSE) %>%
  filter(paired_manuscript)

# 3. Soil-core ASVs in soil and in sediment --------------------------------------
soil_ids <- metadata$sample_id[metadata$habitat == "soil"]
sediment <- filter(metadata, habitat == "sediment")
sediment_counts <- counts[, sediment$sample_id]
sediment_prevalence <- rowSums(sediment_counts > 0)
# Mean abundance of each soil-core ASV in soil and in sediment separates ASVs
# that are more abundant in soil from those more abundant in sediment. Every
# soil-core ASV counts toward the shares, including the few never detected in
# sediment, so the habitats are compared on the same set.
core_soil_mean <- rowMeans(counts[in_core, soil_ids])
core_sediment_mean <- rowMeans(sediment_counts[in_core, ])
more_in_sediment <- core_sediment_mean > core_soil_mean
class_summary <- tibble(
  soil_core_asvs = sum(in_core),
  soil_core_asvs_more_abundant_in_soil = sum(!more_in_sediment),
  soil_core_asvs_more_abundant_in_sediment = sum(more_in_sediment),
  soil_core_sediment_reads_from_sediment_favoring =
    sum(core_sediment_mean[more_in_sediment]) / sum(core_sediment_mean),
  soil_core_asvs_in_sediment = sum(in_core & sediment_prevalence > 0),
  sediment_asvs = sum(sediment_prevalence > 0),
  soil_core_sediment_read_share = sum(sediment_counts[in_core, ]) / sum(sediment_counts),
  median_sediment_prevalence = median(sediment_prevalence[in_core & sediment_prevalence > 0])
)
write_csv(class_summary, file.path(soil_core_results_dir, "class_summary.csv"))

# 4. Place every stream sample on the network and assign its branch ------------
# The stream graph is built as in 09_fig2_molecular_gradients.R: consecutive
# centerline points within a segment are joined by their change in outlet
# distance, and segments join at shared confluence points.
geometry <- read_csv(centerline_path, skip = 1,
  col_names = c("x", "y", "elevation", "outlet_distance", "upstream_area", "order", "segment"),
  col_types = cols(.default = col_double()))
geometry$node <- seq_len(nrow(geometry))
n_points <- nrow(geometry)
same_segment <- geometry$segment[-1] == geometry$segment[-n_points]
channel_edges <- tibble(
  from = geometry$node[-n_points][same_segment],
  to = geometry$node[-1][same_segment]
)
channel_edges$weight <- abs(geometry$outlet_distance[channel_edges$from] -
  geometry$outlet_distance[channel_edges$to])
shared_points <- split(geometry$node, paste(geometry$x, geometry$y))
shared_points <- shared_points[lengths(shared_points) > 1]
confluence_rows <- list()
for (i in seq_along(shared_points)) {
  nodes <- shared_points[[i]]
  confluence_rows[[i]] <- tibble(from = nodes[1], to = nodes[-1], weight = 0)
}
stream_graph <- graph_from_data_frame(bind_rows(channel_edges, bind_rows(confluence_rows)),
  directed = FALSE, vertices = tibble(name = geometry$node))
edge_lengths <- E(stream_graph)$weight

# Each sample is placed at the nearest centerline point of its own segment.
receiving <- filter(metadata, habitat != "soil")
receiving$centerline_node <- NA_integer_
receiving$centerline_match_error_m <- NA_real_
for (i in seq_len(nrow(receiving))) {
  candidates <- which(geometry$segment == receiving$site_segment_number[i])
  offset <- sqrt((geometry$x[candidates] - receiving$site_utm_x_m[i])^2 +
    (geometry$y[candidates] - receiving$site_utm_y_m[i])^2)
  receiving$centerline_node[i] <- candidates[which.min(offset)]
  receiving$centerline_match_error_m[i] <- min(offset)
}
stopifnot(all(receiving$centerline_match_error_m < 1))
receiving$outlet_distance_m <- geometry$outlet_distance[receiving$centerline_node]

# A sample lies on a branch when water from it passes a point just above the
# fork on that branch: its channel distance to that point equals the
# difference of their outlet distances. The anchor point is the third-lowest
# point of the branch's lowest segment, so it lies above the confluence.
upstream_of <- function(segment_number) {
  points <- which(geometry$segment == segment_number)
  anchor <- points[order(geometry$outlet_distance[points])[3]]
  channel <- as.numeric(distances(stream_graph, v = receiving$centerline_node, to = anchor,
    weights = edge_lengths))
  difference <- receiving$outlet_distance_m - geometry$outlet_distance[anchor]
  difference >= 0 & abs(channel - difference) < distance_tolerance_m
}
on_north <- upstream_of(north_segment)
on_lookout <- upstream_of(lookout_segment)
receiving$branch <- case_when(
  on_north ~ "North branch",
  on_lookout ~ "Lookout branch",
  TRUE ~ "Below the fork"
)

# 5. Soil-core share of each stream sample's reads -----------------------------
receiving$soil_core_share <- colSums(counts[in_core, receiving$sample_id]) / target_depth
sample_shares <- receiving %>%
  select(sample_id, site_code, habitat, branch, site_stream_order, site_drainage_area_ha,
    site_utm_x_m, site_utm_y_m, outlet_distance_m, soil_core_share)
write_csv(sample_shares, file.path(soil_core_results_dir, "sample_shares.csv"))

# 6. Where is the soil-core share high? ----------------------------------------
sediment_sites <- filter(sample_shares, habitat == "sediment")
porewater_sites <- filter(sample_shares, habitat == "hyporheic")
paired <- pairs %>%
  transmute(
    site_code,
    sediment = sample_shares$soil_core_share[match(sediment_id, sample_shares$sample_id)],
    porewater = sample_shares$soil_core_share[match(porewater_id, sample_shares$sample_id)]
  )

# Paired difference: sediment minus porewater at the same site, tested by
# exchanging the two habitats within sites (random sign flips).
paired_difference <- paired$sediment - paired$porewater
observed_difference <- mean(paired_difference)
set.seed(soil_core_seed + 1L)
sign_null <- numeric(n_permutations)
for (i in seq_len(n_permutations)) {
  signs <- sample(c(-1, 1), nrow(paired), replace = TRUE)
  sign_null[i] <- mean(paired_difference * signs)
}
sign_p <- (1 + sum(abs(sign_null) >= abs(observed_difference))) / (n_permutations + 1)

# Spatial autocorrelation along the network: Moran's I with inverse
# watercourse distance weights among the 34 sediment sites. Distances below
# 50 m are set to 50 m.
sediment_nodes <- receiving$centerline_node[match(sediment_sites$sample_id, receiving$sample_id)]
watercourse_m <- distances(stream_graph, v = sediment_nodes, to = sediment_nodes,
  weights = edge_lengths)
inverse_distance <- 1 / pmax(watercourse_m / 1000, 0.05)
diag(inverse_distance) <- 0
set.seed(soil_core_seed + 2L)
moran <- moran.mc(sediment_sites$soil_core_share, mat2listw(inverse_distance, style = "W"),
  nsim = n_permutations)

spearman_row <- function(test, x, y) {
  fit <- cor.test(x, y, method = "spearman", exact = FALSE)
  tibble(test = test, n = length(x), estimate = unname(fit$estimate), p_value = fit$p.value)
}
branch_fit <- kruskal.test(soil_core_share ~ branch, data = sediment_sites)
site_tests <- bind_rows(
  tibble(test = "Soil-core share in sediment minus porewater at paired sites",
    n = nrow(paired), estimate = observed_difference, p_value = sign_p),
  spearman_row("Soil-core share in sediment vs porewater at paired sites",
    paired$sediment, paired$porewater),
  tibble(test = "Moran's I of sediment soil-core share (inverse watercourse distance)",
    n = nrow(sediment_sites), estimate = unname(moran$statistic), p_value = moran$p.value),
  spearman_row("Sediment soil-core share vs drainage area",
    sediment_sites$soil_core_share, sediment_sites$site_drainage_area_ha),
  spearman_row("Porewater soil-core share vs drainage area",
    porewater_sites$soil_core_share, porewater_sites$site_drainage_area_ha),
  tibble(test = "Sediment soil-core share among branches (Kruskal-Wallis chi-squared)",
    n = nrow(sediment_sites), estimate = unname(branch_fit$statistic),
    p_value = branch_fit$p.value)
)
site_tests$p_bh <- p.adjust(site_tests$p_value, method = "BH")
write_csv(site_tests, file.path(soil_core_results_dir, "site_tests.csv"))

# 7. Rank the soil-core lineages by their abundance in soil -------------------
# ASVs are grouped by family; an ASV without a family is grouped under its
# lowest assigned rank as "Unclassified <rank>". SILVA's placeholder families
# are named by their order. Abundances are mean percentages of each habitat's
# reads, summed over the lineage's soil-core ASVs.
placeholder_families <- c("Unknown Family", "Incertae Sedis")
screened_taxonomy <- read_csv(taxonomy_path, show_col_types = FALSE) %>%
  select(-sequence)
# Every soil-core ASV needs a taxonomy row, or it would become "Unclassified NA".
stopifnot(all(rownames(counts)[in_core] %in% screened_taxonomy$asv_id))
core_rows <- match(rownames(counts)[in_core], screened_taxonomy$asv_id)
core_taxonomy <- screened_taxonomy[core_rows, ] %>%
  mutate(lineage = case_when(
    Family %in% placeholder_families ~ Order,
    !is.na(Family) ~ Family,
    !is.na(Order) ~ paste("Unclassified", Order),
    !is.na(Class) ~ paste("Unclassified", Class),
    TRUE ~ paste("Unclassified", Phylum)
  ))
core_counts <- counts[core_taxonomy$asv_id, ]
core_taxonomy$soil_percent <- 100 * rowMeans(core_counts[, metadata$habitat == "soil"]) /
  target_depth
core_taxonomy$sediment_percent <- 100 * rowMeans(core_counts[, metadata$habitat == "sediment"]) /
  target_depth
core_taxonomy$hyporheic_percent <- 100 * rowMeans(core_counts[, metadata$habitat == "hyporheic"]) /
  target_depth
core_lineages <- core_taxonomy %>%
  group_by(lineage, Phylum) %>%
  summarize(
    soil_core_asvs = n(),
    soil_percent = sum(soil_percent),
    sediment_percent = sum(sediment_percent),
    porewater_percent = sum(hyporheic_percent),
    .groups = "drop"
  ) %>%
  arrange(desc(soil_percent)) %>%
  mutate(
    soil_rank = row_number(),
    shown = soil_rank <= n_ranked_lineages,
    soil_to_sediment = soil_percent / sediment_percent,
    share_of_soil_core_soil_reads = soil_percent / sum(soil_percent)
  )
write_csv(core_lineages, file.path(soil_core_results_dir, "soil_core_lineages.csv"))

# 8. Figure 4 ------------------------------------------------------------------
# A: map of the soil-core share of sediment reads, labeled in the empty top-left
# corner, with the color bar to the right. The color scale runs to 50%, above
# every observed value.
map_lines <- geometry %>%
  group_by(segment) %>%
  filter(row_number() %% 10 == 1 | row_number() == n()) %>%
  ungroup()
map_extent_x <- c(map_lines$x, sediment_sites$site_utm_x_m)
map_extent_y <- c(map_lines$y, sediment_sites$site_utm_y_m)
map_panel_height <- figure_map_width * diff(range(map_extent_y)) / diff(range(map_extent_x))
# A share above the color limit would be drawn gray, without a warning.
share_limits <- c(0, 50)
stopifnot(100 * max(sample_shares$soil_core_share) <= share_limits[2])
panels <- list()
panels$map <- ggplot(map_lines, aes(x, y, group = segment)) +
  geom_path(color = "#C0C0C0", linewidth = 0.35) +
  geom_point(data = arrange(sediment_sites, soil_core_share),
    aes(site_utm_x_m, site_utm_y_m, fill = 100 * soil_core_share),
    inherit.aes = FALSE, shape = 21, size = map_point_size, color = "black", stroke = 0.4) +
  annotate("text", x = min(map_extent_x), y = max(map_extent_y),
    label = paste0("Soil-core ASVs (n = ", format(sum(in_core), big.mark = ","), ")\nin sediment"),
    hjust = 0, vjust = 1, size = figure_label_size) +
  scale_fill_viridis_c(option = "D", limits = share_limits, breaks = seq(0, 50, by = 10),
    name = "Reads (%)") +
  guides(fill = guide_colorbar(barwidth = grid::unit(0.25, "cm"),
    barheight = grid::unit(3, "cm"))) +
  coord_equal() +
  utm_km_scales +
  plot_theme +
  theme(legend.position = "right") +
  fixed_equal_panels(map_extent_x, map_extent_y)

# B: soil-core share against drainage area in both habitats, with paired
# sites joined. No line is drawn because neither drainage-area correlation
# passes the threshold; stop if that changes, so the panel can be revised.
# The habitats are labeled in their colors in the empty corners above and below
# the two point clouds, in place of a legend.
drainage_tests <- filter(site_tests, grepl("vs drainage area", test))
stopifnot(all(drainage_tests$p_bh > significance_threshold))
pair_segments <- pairs %>%
  transmute(
    site_drainage_area_ha =
      sample_shares$site_drainage_area_ha[match(sediment_id, sample_shares$sample_id)],
    sediment = 100 * paired$sediment,
    porewater = 100 * paired$porewater
  )
drainage_panel_height <- 2.0
drainage_labels <- tibble(
  habitat = factor(c("sediment", "hyporheic"), levels = names(habitat_labels)),
  x = 6,
  y = c(48, 2),
  label = habitat_labels[c("sediment", "hyporheic")]
)
drainage_data <- mutate(sample_shares, habitat = factor(habitat, levels = names(habitat_labels)))
panels$drainage <- ggplot(drainage_data,
    aes(site_drainage_area_ha, 100 * soil_core_share, color = habitat, shape = habitat)) +
  geom_segment(data = pair_segments,
    aes(x = site_drainage_area_ha, xend = site_drainage_area_ha, y = porewater, yend = sediment),
    inherit.aes = FALSE, color = "#BBBBBB", linewidth = 0.3) +
  geom_point(size = figure_point_size, alpha = 0.85) +
  geom_text(data = drainage_labels, aes(x, y, label = label, color = habitat),
    inherit.aes = FALSE, hjust = 0, size = figure_label_size) +
  scale_x_log10(limits = c(5, 10^4), breaks = 10^(1:4), labels = scales::label_log()) +
  scale_y_continuous(limits = share_limits) +
  scale_color_manual(values = habitat_colors, labels = habitat_labels, name = NULL) +
  scale_shape_manual(values = habitat_shapes, labels = habitat_labels, name = NULL) +
  labs(x = "Drainage area (ha)", y = "Soil-core reads (%)") +
  plot_theme +
  theme(legend.position = "none") +
  fixed_panels(figure_map_width, drainage_panel_height)

save_figure(panels$map, file.path(soil_core_figures_dir, "2016_sediment_soil_core_map.pdf"))
save_figure(panels$drainage,
  file.path(soil_core_figures_dir, "2016_sediment_soil_core_drainage.pdf"))
figure_4 <- wrap_plots(panels[c("map", "drainage")], design = "A\nB") +
  plot_annotation(tag_levels = "A")
save_figure(figure_4, file.path(manuscript_dir, "fig4_soil_affinity.pdf"))

# 9. Figure 5 ------------------------------------------------------------------
# The soil-core lineages most abundant in soil, with their abundance in
# sediment and porewater. Rows run from soil-dominant lineages at the top to
# lineages more abundant in sediment at the bottom, ordered by the ratio of
# soil to sediment abundance; the dashed line marks where the two are equal.
# The axis is logarithmic, so a lineage absent from a habitat is not drawn
# there. Every other row is shaded so each lineage can be followed
# across the panel (on the log axis, xmin = 0 maps to the left edge).
shown_lineages <- core_lineages %>%
  filter(shown) %>%
  arrange(soil_to_sediment)
ranked <- shown_lineages %>%
  mutate(lineage = factor(lineage, levels = lineage)) %>%
  pivot_longer(c(soil_percent, sediment_percent, porewater_percent),
    names_to = "habitat", values_to = "percent") %>%
  mutate(habitat = recode(habitat, soil_percent = "soil", sediment_percent = "sediment",
    porewater_percent = "hyporheic")) %>%
  mutate(habitat = factor(habitat, levels = names(habitat_labels))) %>%
  filter(percent > 0)
equal_abundance_row <- sum(shown_lineages$soil_to_sediment < 1) + 0.5
row_bands <- tibble(row = seq(1, n_ranked_lineages, by = 2))
figure_5 <- ggplot(ranked, aes(percent, lineage)) +
  geom_rect(data = row_bands, aes(xmin = 0, xmax = Inf, ymin = row - 0.5, ymax = row + 0.5),
    inherit.aes = FALSE, fill = "#EFEFEF") +
  geom_hline(yintercept = equal_abundance_row, linetype = "dashed", color = "#666666",
    linewidth = 0.3) +
  geom_line(aes(group = lineage), color = "#BBBBBB", linewidth = 0.3) +
  geom_point(aes(color = habitat, shape = habitat), size = figure_point_size) +
  scale_x_log10(labels = scales::label_log()) +
  scale_color_manual(values = habitat_colors, labels = habitat_labels, name = NULL) +
  scale_shape_manual(values = habitat_shapes, labels = habitat_labels, name = NULL) +
  labs(x = "Mean reads from soil-core ASVs (%)", y = NULL) +
  plot_theme +
  fixed_panels(figure_large_panel_width, lineage_row_height * n_ranked_lineages)
save_figure(figure_5, file.path(manuscript_dir, "fig5_soil_core_lineages.pdf"))

# 10. Record the session ---------------------------------------------------------
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(soil_core_results_dir, "session_info.txt"))
print(class_summary)
print(site_tests)
message("Figures 4 and 5 complete.")
