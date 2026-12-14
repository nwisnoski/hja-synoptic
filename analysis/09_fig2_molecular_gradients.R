# Figure 2: downstream decline of sediment molecular richness, and the share of
# molecular and microbial dissimilarity that comes from richness differences
# along flow paths, on the 33 sites with both profiles. The script also tests
# whether sites with similar microbes have similar molecules (table only).
# Molecular class panels are supplementary.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(permute)
library(vegan)
library(adespatial)
library(igraph)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
results_dir <- here("results", "fticr_2016", "matched_sediment_dispersion")
figures_dir <- here("figures", "supplement", "sediment_comparison")
manuscript_dir <- here("figures", "manuscript")

n_permutations <- 9999
permutation_seed <- 20261015
association_seed <- 20261016
significance_threshold <- 0.05

# Network groups, assigned to sites by 04_microbial_tables.R.
group_levels <- c("Headwater", "Downstream")

# Site-level models of the downstream decline. All variables are log10, so
# slopes are scaling exponents. The joint model asks whether drainage area
# explains feature richness beyond sediment organic content.
model_design <- tribble(
  ~model, ~role, ~response, ~predictors,
  "richness_drainage", "simple", "log10_features", "log10_drainage",
  "organic_drainage", "simple", "log10_organic", "log10_drainage",
  "richness_organic", "simple", "log10_features", "log10_organic",
  "richness_joint", "joint", "log10_features", "log10_organic + log10_drainage",
  "asv_richness_drainage", "microbial_contrast", "log10_asvs", "log10_drainage"
)

# Binary Jaccard dissimilarity between two sites is the sum of replacement and
# richness difference (Podani and Schmera 2011, Legendre 2014). The richness-
# difference share is richness difference divided by Jaccard dissimilarity.
pair_components <- c("replacement", "richness_difference", "richness_share")
# Two separations between sites: channel distance and the ratio of their
# drainage areas. Each is tested within flow-connected and unconnected pairs.
pair_separations <- c("watercourse_km", "log10_drainage_ratio")
# Tolerance for matching graph distances to the centerline's outlet distances.
distance_tolerance_m <- 0.01

# Plot details. Text sizes, panel sizes, and the exporter come from
# figure_style.R. Figure 2 uses large panels.
plot_theme <- figure_theme + theme(legend.position = "none")
site_point_size <- 1.6
pair_point_alpha <- 0.5
data_type_labels <- c(molecular = "FT-ICR features", microbial = "Microbial ASVs")
connection_levels <- c("Flow-connected", "Not flow-connected")
connection_colors <- c("Flow-connected" = "#000000", "Not flow-connected" = "#BBBBBB")
# Lines for unconnected pairs are darker gray than their points, so they stay
# visible.
connection_line_colors <- c("Flow-connected" = "#000000", "Not flow-connected" = "#707070")

# Molecular class panels (supplement).
class_order <- c("Lipid", "Protein", "AminoSugar", "Carb", "Lignin", "Tannin",
  "ConHC", "UnsatHC", "Other")
class_labels <- c("Lipid-like", "Protein-like", "Amino-sugar-like", "Carbohydrate-like",
  "Lignin-like", "Tannin-like", "Condensed-hydrocarbon-like",
  "Unsaturated-hydrocarbon-like", "Other")
class_colors <- c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
  "#CC6677", "#882255", "#AA4499")
names(class_colors) <- class_labels
class_theme <- figure_theme + theme(strip.placement = "outside")
# Width of one site's bar in the site-level class panels.
class_bar_width <- 0.12

# 2. Match sediment microbial and molecular sites ------------------------------
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

metadata_path <- here("data", "derived", "microbial_diversity_2016", "sample_metadata.csv")
counts_path <- here("data", "derived", "microbial_diversity_2016", "asv_counts_10k.csv")
groups_path <- here("data", "derived", "soil_porewater_sediment_2016", "stream_groups.csv")
molecular_path <- here("data", "derived", "fticr_2016", "sediment_44_presence_absence.csv")
environment_path <- here("data", "derived", "analysis_inputs", "environment",
  "sediment_44_environment.csv")
class_path <- here("data", "derived", "fticr_2016", "sediment_44_class_fractions.csv")
centerline_path <- here("data", "StreamCenterline.csv")

# Sediment samples retained at 10K reads.
metadata <- read_csv(metadata_path, col_types = cols(site_code = col_character())) %>%
  filter(included_10k, habitat == "sediment") %>%
  select(sample_id, site_code, site_stream_order, site_segment_number,
    site_utm_x_m, site_utm_y_m)
molecular <- read_csv(molecular_path, col_types = cols(site_code = col_character()))
stream_groups <- read_csv(groups_path, col_types = cols(site_code = col_character())) %>%
  transmute(site_code, network_group = factor(network_group, levels = group_levels))

# Record which sites have both profiles, and why the others are left out.
overlap <- full_join(
  transmute(metadata, site_code, sample_id, microbial_10k = TRUE),
  transmute(molecular, site_code, molecular_profile = TRUE),
  by = "site_code"
) %>%
  mutate(
    microbial_10k = replace_na(microbial_10k, FALSE),
    molecular_profile = replace_na(molecular_profile, FALSE),
    included = microbial_10k & molecular_profile,
    reason = case_when(
      included ~ "matched sediment microbial and molecular site",
      !molecular_profile ~ "no molecular profile",
      !microbial_10k ~ "no sediment sample retained at 10K"
    )
  )
write_csv(overlap, file.path(results_dir, "site_inclusion_audit.csv"))

# The 33 matched sites, sorted by site code, with their network group.
site <- metadata %>%
  filter(site_code %in% molecular$site_code) %>%
  arrange(site_code) %>%
  left_join(stream_groups, by = "site_code")
stopifnot(nrow(site) == 33)

# Drainage area and sediment organic content for all 44 molecular sites.
environment <- read_csv(environment_path, col_types = cols(site_code = col_character())) %>%
  select(site_code, site_drainage_area_ha, sediment_organic_content_percent)

# 3. Community tables on the matched sites --------------------------------------
# Microbial counts: sites as rows, ASVs present at these sites as columns.
count_table <- read_csv(counts_path, show_col_types = FALSE)
community <- t(as.matrix(count_table[, site$sample_id]))
colnames(community) <- count_table$asv_id
rownames(community) <- site$site_code
community <- community[, colSums(community) > 0, drop = FALSE]

# Molecular presence/absence: sites as rows, features present at these sites
# as columns.
pa <- as.matrix(molecular[match(site$site_code, molecular$site_code), -1])
rownames(pa) <- site$site_code
pa <- pa[, colSums(pa) > 0, drop = FALSE]

# Binary Jaccard dissimilarity divides into replacement, where each site holds
# features the other lacks, and richness difference, where one site holds more
# features than the other (Podani and Schmera 2011; Carvalho et al. 2012).
# Both data types use presence/absence on the complete data. (The abundance
# form would measure differences in total abundance, which are zero for
# samples rarefied to equal depth.)
community_pa <- (community > 0) * 1
site$detected_asvs <- as.integer(rowSums(community_pa))
site$detected_molecular_features <- as.integer(rowSums(pa))
write_csv(site, file.path(results_dir, "matched_site_manifest.csv"))
partitions <- list(
  molecular = beta.div.comp(pa, coef = "J", quant = FALSE),
  microbial = beta.div.comp(community_pa, coef = "J", quant = FALSE)
)

# 4. Model the downstream decline in molecular richness -------------------------
# Three simple regressions describe the chain from network position to sediment
# organic content to detected features. The joint model then asks whether
# drainage area still matters once organic content is known. Extracts used a
# fixed sediment mass, so detected features are counted per unit sediment.
# The matched 33 sites are the primary set; all 44 molecular sites are a check.
# ASV richness at equal sequencing depth is the microbial contrast (33 only).
site_sets <- list(
  matched_33 = select(site, site_code, detected_molecular_features, detected_asvs),
  molecular_44 = tibble(site_code = molecular$site_code,
    detected_molecular_features = rowSums(molecular[, -1]), detected_asvs = NA_integer_)
)
model_rows <- list()
model_data <- list()
for (site_set in names(site_sets)) {
  current <- site_sets[[site_set]] %>%
    left_join(environment, by = "site_code") %>%
    mutate(
      log10_features = log10(detected_molecular_features),
      log10_asvs = log10(detected_asvs),
      log10_drainage = log10(site_drainage_area_ha),
      log10_organic = log10(sediment_organic_content_percent)
    )
  # lm() would silently drop a site with a missing value.
  stopifnot(!anyNA(current$log10_features), !anyNA(current$log10_organic),
    !anyNA(current$log10_drainage))
  model_data[[site_set]] <- current

  for (i in seq_len(nrow(model_design))) {
    response <- model_design$response[i]
    if (response == "log10_asvs" && site_set != "matched_33") {
      next
    }
    model_formula <- as.formula(paste(response, "~", model_design$predictors[i]))
    fit_summary <- summary(lm(model_formula, data = current))
    coefficients <- fit_summary$coefficients
    model_rows[[length(model_rows) + 1]] <- tibble(
      site_set = site_set,
      model = model_design$model[i],
      role = model_design$role[i],
      response = response,
      term = rownames(coefficients),
      estimate = coefficients[, "Estimate"],
      std_error = coefficients[, "Std. Error"],
      statistic = coefficients[, "t value"],
      p_value = coefficients[, "Pr(>|t|)"],
      sites = nrow(current),
      r_squared = fit_summary$r.squared
    )
  }
}
# Intercepts are kept for drawing lines; only slopes enter the BH families
# (p.adjust skips the NA intercept rows).
richness_models <- bind_rows(model_rows) %>%
  group_by(site_set, role) %>%
  mutate(p_bh = p.adjust(if_else(term == "(Intercept)", NA_real_, p_value), method = "BH")) %>%
  ungroup()
write_csv(richness_models, file.path(results_dir, "molecular_richness_models.csv"))

# 5. Separation of every pair of sites along the stream network ----------------
# Each centerline row is one point; outlet_distance is its channel distance to
# the basin outlet. The raw header has a trailing comma but data rows have
# seven fields, so the header is skipped and the columns named here.
geometry <- read_csv(centerline_path, skip = 1,
  col_names = c("x", "y", "elevation", "outlet_distance", "upstream_area", "order", "segment"),
  col_types = cols(.default = col_double()))
geometry$node <- seq_len(nrow(geometry))

# Rows run down each segment, so consecutive rows of a segment are joined by
# the change in their outlet distance.
n_points <- nrow(geometry)
same_segment <- geometry$segment[-1] == geometry$segment[-n_points]
channel_edges <- tibble(
  from = geometry$node[-n_points][same_segment],
  to = geometry$node[-1][same_segment]
)
channel_edges$weight <- abs(geometry$outlet_distance[channel_edges$from] -
  geometry$outlet_distance[channel_edges$to])

# Segments meet at confluences, where their end points have identical
# coordinates. Points at the same location are joined with zero length.
shared_points <- split(geometry$node, paste(geometry$x, geometry$y))
shared_points <- shared_points[lengths(shared_points) > 1]
confluence_rows <- list()
for (i in seq_along(shared_points)) {
  nodes <- shared_points[[i]]
  confluence_rows[[i]] <- tibble(from = nodes[1], to = nodes[-1], weight = 0)
}
confluence_edges <- bind_rows(confluence_rows)
stream_graph <- graph_from_data_frame(bind_rows(channel_edges, confluence_edges),
  directed = FALSE, vertices = tibble(name = geometry$node))
edge_lengths <- E(stream_graph)$weight

# Check the graph against the source: along the connected network, the graph
# distance from every point to the outlet must equal the centerline's own
# outlet distance.
outlet_node <- which.min(geometry$outlet_distance)
graph_outlet_distance <- as.numeric(distances(stream_graph, v = outlet_node,
  weights = edge_lengths))
membership <- components(stream_graph)$membership
reaches_outlet <- membership == membership[outlet_node]
outlet_distance_error <- abs(graph_outlet_distance[reaches_outlet] -
  geometry$outlet_distance[reaches_outlet])
graph_checks <- tibble(
  centerline_points = n_points,
  segments = n_distinct(geometry$segment),
  confluences = length(shared_points),
  components = max(membership),
  segments_not_reaching_outlet = paste(sort(unique(geometry$segment[!reaches_outlet])),
    collapse = ";"),
  points_not_reaching_outlet = sum(!reaches_outlet),
  max_outlet_distance_error_m = max(outlet_distance_error)
)
# A wrong edge or a missed confluence would show up here.
stopifnot(graph_checks$max_outlet_distance_error_m < distance_tolerance_m)

# Each site is placed at the nearest centerline point of its own segment.
site$centerline_node <- NA_integer_
site$centerline_match_error_m <- NA_real_
for (i in seq_len(nrow(site))) {
  candidates <- which(geometry$segment == site$site_segment_number[i])
  offset <- sqrt((geometry$x[candidates] - site$site_utm_x_m[i])^2 +
    (geometry$y[candidates] - site$site_utm_y_m[i])^2)
  site$centerline_node[i] <- candidates[which.min(offset)]
  site$centerline_match_error_m[i] <- min(offset)
}
site_outlet_distance <- geometry$outlet_distance[site$centerline_node]
# A site placed on the wrong segment would lie far from the centerline.
stopifnot(all(site$centerline_match_error_m < 1))

# Channel distance between every pair of sites. Two sites are flow-connected
# when water passes from one to the other, so the channel distance between
# them equals the difference of their outlet distances.
watercourse_m <- distances(stream_graph, v = site$centerline_node,
  to = site$centerline_node, weights = edge_lengths)
outlet_difference_m <- abs(outer(site_outlet_distance, site_outlet_distance, "-"))
connected_matrix <- abs(watercourse_m - outlet_difference_m) < distance_tolerance_m
straight_line_m <- as.matrix(dist(cbind(site$site_utm_x_m, site$site_utm_y_m)))
# Drainage areas come from the model table, which must be in site order.
stopifnot(identical(model_data$matched_33$site_code, site$site_code))
log10_drainage <- log10(model_data$matched_33$site_drainage_area_ha)
drainage_ratio <- abs(outer(log10_drainage, log10_drainage, "-"))

# One row per unordered pair of sites (the lower triangle of each matrix).
# For flow-connected pairs, the downstream site is the one nearer the outlet.
lower <- which(lower.tri(watercourse_m), arr.ind = TRUE)
ia <- lower[, "col"]
ib <- lower[, "row"]
a_is_downstream <- site_outlet_distance[ia] < site_outlet_distance[ib]
pairs <- tibble(
  site_a = site$site_code[ia],
  site_b = site$site_code[ib],
  group_a = site$network_group[ia],
  group_b = site$network_group[ib],
  flow_connected = connected_matrix[lower],
  watercourse_km = watercourse_m[lower] / 1000,
  straight_line_km = straight_line_m[lower] / 1000,
  log10_drainage_ratio = drainage_ratio[lower],
  downstream_site = case_when(
    !flow_connected ~ NA_character_,
    a_is_downstream ~ site_a,
    TRUE ~ site_b
  )
)
graph_checks$flow_connected_pairs <- sum(pairs$flow_connected)
graph_checks$site_pairs <- nrow(pairs)
graph_checks$max_site_match_error_m <- max(site$centerline_match_error_m)
write_csv(graph_checks, file.path(results_dir, "stream_graph_checks.csv"))

# 6. Divide Jaccard dissimilarity into replacement and richness difference -----
# Total beta diversity and its two shares summarize each data type over all
# site pairs (Legendre 2014). For each pair, the richness-difference share says
# how much of the dissimilarity between the two sites comes from one holding
# more features or ASVs than the other.
share_rows <- list()
component_matrices <- list()
for (data_type in names(partitions)) {
  part <- partitions[[data_type]]$part
  share_rows[[data_type]] <- tibble(
    data_type = data_type,
    sites = nrow(site),
    site_pairs = nrow(pairs),
    total_beta_diversity = part[["BDtotal"]],
    replacement = part[["Repl"]],
    richness_difference = part[["RichDif"]],
    replacement_share = part[["Repl/BDtotal"]],
    richness_difference_share = part[["RichDif/BDtotal"]]
  )
  jaccard <- as.matrix(partitions[[data_type]]$D)
  richness_difference <- as.matrix(partitions[[data_type]]$rich)
  # Two identical sites would divide by zero.
  stopifnot(all(jaccard[lower] > 0))
  richness_share <- richness_difference / jaccard
  diag(richness_share) <- 0
  component_matrices[[data_type]] <- list(
    replacement = as.matrix(partitions[[data_type]]$repl),
    richness_difference = richness_difference,
    richness_share = richness_share
  )
  pairs[[paste0(data_type, "_jaccard")]] <- jaccard[lower]
  for (component in pair_components) {
    pairs[[paste(data_type, component, sep = "_")]] <-
      component_matrices[[data_type]][[component]][lower]
  }
}
partition_shares <- bind_rows(share_rows)
write_csv(partition_shares, file.path(results_dir, "jaccard_partition_shares.csv"))
write_csv(pairs, file.path(results_dir, "site_pair_components.csv"))

# 7. Test each component against separation, within each set of pairs -------
# Water carries material between flow-connected sites, so composition may
# change along a flow path and not between separate branches. The correlation
# with each separation is computed within flow-connected and within
# unconnected pairs, and the last test compares the two slopes. The null
# permutes whole sites in the component matrix, while separations and flow
# connections stay in place. All tests are two-sided.
set.seed(permutation_seed)
permutations <- shuffleSet(nrow(site), nset = n_permutations)
connected <- pairs$flow_connected
flow_rows <- list()
for (data_type in names(partitions)) {
  for (component in pair_components) {
    component_matrix <- component_matrices[[data_type]][[component]]
    y <- component_matrix[lower]
    for (separation in pair_separations) {
      x <- pairs[[separation]]
      connected_fit <- lm(y[connected] ~ x[connected])
      unconnected_fit <- lm(y[!connected] ~ x[!connected])
      r_connected <- cor(y[connected], x[connected])
      r_unconnected <- cor(y[!connected], x[!connected])
      slope_difference <- coef(connected_fit)[[2]] - coef(unconnected_fit)[[2]]

      null_r_connected <- numeric(n_permutations)
      null_r_unconnected <- numeric(n_permutations)
      null_slope_difference <- numeric(n_permutations)
      for (k in seq_len(n_permutations)) {
        order <- permutations[k, ]
        shuffled <- component_matrix[order, order][lower]
        null_r_connected[k] <- cor(shuffled[connected], x[connected])
        null_r_unconnected[k] <- cor(shuffled[!connected], x[!connected])
        # Least-squares slope = covariance / variance of x.
        null_slope_difference[k] <- cov(shuffled[connected], x[connected]) / var(x[connected]) -
          cov(shuffled[!connected], x[!connected]) / var(x[!connected])
      }
      p_connected <- (sum(abs(null_r_connected) >= abs(r_connected)) + 1) /
        (n_permutations + 1)
      p_unconnected <- (sum(abs(null_r_unconnected) >= abs(r_unconnected)) + 1) /
        (n_permutations + 1)
      p_difference <- (sum(abs(null_slope_difference) >= abs(slope_difference)) + 1) /
        (n_permutations + 1)

      # Three rows: flow-connected pairs, unconnected pairs, slope difference.
      flow_rows[[length(flow_rows) + 1]] <- tibble(
        data_type = data_type,
        component = component,
        separation = separation,
        pair_set = c(connection_levels, "Slope difference"),
        site_pairs = c(sum(connected), sum(!connected), length(connected)),
        mean_value = c(mean(y[connected]), mean(y[!connected]), NA_real_),
        pearson_r = c(r_connected, r_unconnected, NA_real_),
        intercept = c(coef(connected_fit)[[1]], coef(unconnected_fit)[[1]], NA_real_),
        slope = c(coef(connected_fit)[[2]], coef(unconnected_fit)[[2]], slope_difference),
        p_value = c(p_connected, p_unconnected, p_difference)
      )
    }
  }
}
# Each separation forms two BH families: slopes within pair sets, and slope
# differences.
flow_tests <- bind_rows(flow_rows) %>%
  mutate(family = if_else(pair_set == "Slope difference", "slope_difference",
    "within_pair_set")) %>%
  group_by(separation, family) %>%
  mutate(p_bh = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  select(-family)
write_csv(flow_tests, file.path(results_dir, "flow_path_component_tests.csv"))

# 8. Test the association between microbial and molecular composition ----------
# The Mantel test asks whether pairs of sites that differ more in their ASVs
# also differ more in their molecular features. It uses the binary Jaccard
# dissimilarity of each data type, Spearman correlation, and a one-sided test
# for a positive association.
microbial_jaccard <- partitions$microbial$D
molecular_jaccard <- partitions$molecular$D
# Mantel pairs the two matrices by position, so a different site order would
# give a wrong answer without an error.
stopifnot(identical(labels(microbial_jaccard), site$site_code),
  identical(labels(molecular_jaccard), site$site_code))

# Whole sites are permuted freely, and then only among sites of the same stream
# order, so that a shared change with stream order cannot produce the
# association by itself.
permutation_schemes <- list(
  "All sites" = how(nperm = n_permutations),
  "Within stream order" = how(nperm = n_permutations,
    blocks = factor(site$site_stream_order))
)
association_rows <- list()
for (restriction in names(permutation_schemes)) {
  set.seed(association_seed)
  fit <- mantel(molecular_jaccard, microbial_jaccard, method = "spearman",
    permutations = permutation_schemes[[restriction]])
  association_rows[[restriction]] <- tibble(
    restriction = restriction,
    sites = nrow(site),
    site_pairs = nrow(pairs),
    spearman_rho = unname(fit$statistic),
    p_value = fit$signif,
    permutations = fit$permutations
  )
}
association_tests <- bind_rows(association_rows)
write_csv(association_tests, file.path(results_dir, "microbe_molecule_mantel.csv"))

# 9. Figure 2: organic content, richness, and flow paths ----------------------
# Site panels: lines are drawn only for slopes whose adjusted test passes the
# threshold. Drainage area spans three orders of magnitude and is labeled in
# powers of ten; feature count and organic content span less than one, so
# their log axes carry plain numbers.
matched <- model_data$matched_33
simple_models <- filter(richness_models, site_set == "matched_33", role == "simple")
figure_panels <- list()
site_panel_design <- tribble(
  ~panel, ~x, ~y, ~x_label, ~y_label,
  "richness_drainage", "site_drainage_area_ha", "detected_molecular_features",
  "Drainage area (ha)", "Detected FT-ICR features",
  "organic_drainage", "site_drainage_area_ha", "sediment_organic_content_percent",
  "Drainage area (ha)", "Sediment organic content (%)",
  "richness_organic", "sediment_organic_content_percent", "detected_molecular_features",
  "Sediment organic content (%)", "Detected FT-ICR features"
)
for (i in seq_len(nrow(site_panel_design))) {
  panel <- site_panel_design$panel[i]
  x_variable <- site_panel_design$x[i]
  y_variable <- site_panel_design$y[i]
  fitted <- filter(simple_models, model == panel)
  intercept <- fitted$estimate[fitted$term == "(Intercept)"]
  slope <- fitted$estimate[fitted$term != "(Intercept)"]
  slope_p_bh <- fitted$p_bh[fitted$term != "(Intercept)"]

  p <- ggplot(matched, aes(.data[[x_variable]], .data[[y_variable]])) +
    geom_point(size = site_point_size, alpha = 0.7) +
    labs(x = site_panel_design$x_label[i], y = site_panel_design$y_label[i]) +
    plot_theme +
    fixed_panels(figure_large_panel_width, figure_large_panel_height)
  if (x_variable == "site_drainage_area_ha") {
    p <- p + scale_x_log10(limits = c(10, 10^4), breaks = 10^(1:4),
      labels = scales::label_log())
  } else {
    p <- p + scale_x_log10(breaks = c(3, 5, 10, 15))
  }
  if (y_variable == "detected_molecular_features") {
    p <- p + scale_y_log10(breaks = c(500, 1000, 2000))
  } else {
    p <- p + scale_y_log10(breaks = c(3, 5, 10, 15))
  }
  if (slope_p_bh <= significance_threshold) {
    p <- p + geom_abline(intercept = intercept, slope = slope, linewidth = 0.6)
  }
  figure_panels[[panel]] <- p
  save_figure(p, file.path(figures_dir, paste0("2016_sediment_molecular_", panel, ".pdf")))
}

# Flow-path panels: the richness-difference share of each pair against
# watercourse distance, on the same axes for both data types. Unconnected
# pairs are drawn first so the fewer flow-connected pairs stay visible.
# Every fitted line is drawn so the four can be compared: solid where the
# adjusted test passes the threshold, dashed where it does not. Each line
# spans only the distances of the pairs it was fitted to.
pairs$connection <- factor(if_else(pairs$flow_connected, "Flow-connected",
  "Not flow-connected"), levels = connection_levels)
for (data_type in names(partitions)) {
  panel <- pairs %>%
    arrange(desc(connection)) %>%
    transmute(
      watercourse_km,
      connection,
      share = .data[[paste0(data_type, "_richness_share")]],
      data_type = data_type_labels[[data_type]]
    )
  p <- ggplot(panel, aes(watercourse_km, share, color = connection)) +
    geom_point(size = figure_small_point_size, alpha = pair_point_alpha) +
    facet_wrap(~data_type) +
    scale_color_manual(values = connection_colors) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Watercourse distance (km)", y = "Richness-difference share of Jaccard",
      color = NULL) +
    guides(color = guide_legend(override.aes = list(size = figure_point_size, alpha = 1))) +
    plot_theme +
    theme(legend.position = "bottom") +
    fixed_panels(figure_large_panel_width, figure_large_panel_height)
  for (pair_set in rev(connection_levels)) {
    tested <- filter(flow_tests, .data$data_type == .env$data_type,
      component == "richness_share", separation == "watercourse_km",
      .data$pair_set == .env$pair_set)
    fitted_range <- range(panel$watercourse_km[panel$connection == pair_set])
    line <- tibble(
      watercourse_km = fitted_range,
      share = tested$intercept + tested$slope * fitted_range
    )
    if (tested$p_bh <= significance_threshold) {
      line_type <- "solid"
    } else {
      line_type <- "dashed"
    }
    p <- p + geom_line(data = line, aes(watercourse_km, share), inherit.aes = FALSE,
      color = connection_line_colors[[pair_set]], linetype = line_type, linewidth = 0.6)
  }
  figure_panels[[data_type]] <- p
  save_figure(p, file.path(figures_dir,
    paste0("2016_sediment_", data_type, "_richness_share_distance.pdf")))
}
figure_2 <- wrap_plots(
  figure_panels[c("organic_drainage", "richness_organic", "molecular", "microbial")],
  ncol = 2, guides = "collect"
) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
save_figure(figure_2, file.path(manuscript_dir, "fig2_molecular_richness_difference.pdf"))

# 10. Molecular class fractions on all 44 sites (supplement) --------------------
# Each site's fraction of detected features in each compound class. Sites are
# ordered by network group, then drainage area.
class_table <- read_csv(class_path, col_types = cols(site_code = col_character()))
class_site_order <- environment %>%
  left_join(stream_groups, by = "site_code") %>%
  arrange(network_group, site_drainage_area_ha, site_code)
class_table$network_group <-
  class_site_order$network_group[match(class_table$site_code, class_site_order$site_code)]
class_table$class_label <- factor(class_table$source_class, levels = class_order,
  labels = class_labels)
class_table$site_code <- factor(class_table$site_code, levels = class_site_order$site_code)

# Group means give every site equal weight. Pooling raw feature counts would
# give feature-rich sites greater weight.
class_group_summary <- class_table %>%
  group_by(network_group, source_class, class_label) %>%
  summarize(
    n_sites = n(),
    mean_fraction = mean(fraction_detected),
    sd_fraction = sd(fraction_detected),
    .groups = "drop"
  )
class_group_counts <- table(class_site_order$network_group)
class_group_labels <- paste0(group_levels, "\n(n = ", as.integer(class_group_counts), ")")
names(class_group_labels) <- group_levels

group_plot <- ggplot(class_group_summary,
    aes(network_group, mean_fraction, fill = class_label)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = class_colors, drop = FALSE) +
  scale_x_discrete(labels = class_group_labels) +
  scale_y_continuous(labels = scales::label_percent(), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "Mean fraction of detected features", fill = NULL) +
  class_theme +
  fixed_panels(figure_large_panel_width, figure_large_panel_height) +
  guides(fill = guide_legend(ncol = 2))
save_figure(group_plot, file.path(figures_dir, "2016_fticr_network_group_class_means.pdf"))

# One bar per site, for all 44 sites, the 33 matched sites, and each group.
# Bottom facet labels name the groups, and every site's bar has the same width.
site_class_views <- c(All = "by_network_group", Matched = "matched_sites",
  Headwater = "headwater", Downstream = "downstream")
for (view in names(site_class_views)) {
  if (view == "All") {
    current <- class_table
  } else if (view == "Matched") {
    current <- filter(class_table, as.character(site_code) %in% site$site_code)
  } else {
    current <- filter(class_table, network_group == view)
  }
  current_sizes <- current %>%
    distinct(site_code, network_group) %>%
    count(network_group)
  facet_labels <- setNames(paste0(current_sizes$network_group, "\n(n = ", current_sizes$n, ")"),
    as.character(current_sizes$network_group))
  # Facet widths follow site counts when several groups share the panel.
  if (view %in% c("All", "Matched")) {
    facet_space <- "free_x"
  } else {
    facet_space <- "fixed"
  }
  p <- ggplot(current, aes(site_code, fraction_detected, fill = class_label)) +
    geom_col(width = 0.95) +
    scale_fill_manual(values = class_colors, drop = FALSE) +
    scale_y_continuous(labels = scales::label_percent(), breaks = seq(0, 1, 0.25)) +
    facet_grid(. ~ network_group, scales = "free_x", space = facet_space, switch = "x",
      labeller = labeller(network_group = facet_labels)) +
    labs(x = NULL, y = "Fraction of detected features", fill = NULL) +
    class_theme +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
    fixed_panels(class_bar_width * current_sizes$n, figure_panel_height)
  save_figure(p, file.path(figures_dir,
    paste0("2016_fticr_site_class_composition_", site_class_views[[view]], ".pdf")))
}

# 11. Record the session ----------------------------------------------------------
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(results_dir, "session_info.txt"))
print(richness_models, n = Inf)
print(partition_shares)
print(flow_tests, n = Inf)
print(association_tests)
