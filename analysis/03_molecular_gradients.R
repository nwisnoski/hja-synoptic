# Figure 2: downstream decline of sediment molecular richness, and the share of
# molecular and microbial dissimilarity that comes from richness differences
# along flow paths, on the 33 sites with both profiles. Dispersion and
# molecular class panels of the same sites are supplementary.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)
library(permute)
library(adespatial)
library(igraph)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
results_dir <- here("results", "fticr_2016", "matched_sediment_dispersion")
class_results_dir <- here("results", "fticr_2016", "river_composition")
figures_dir <- here("figures", "supplement", "sediment_comparison")
manuscript_dir <- here("figures", "manuscript")

target_depth <- 10000
# The equal-feature thinning (supporting/02) used 1000 draws of 391 features,
# the fewest detected at any site.
target_features <- 391
n_feature_draws <- 1000
n_permutations <- 9999
n_balanced_draws <- 1000
permutation_seed <- 20261015
resampling_seed <- 20261016
plot_seed <- 20261017
significance_threshold <- 0.05

# Network groups by stream order.
group_levels <- c("Headwater", "Intermediate", "Mainstem")
headwater_orders <- c(1, 2)
intermediate_orders <- c(3, 4)
mainstem_order <- 5
contrast_names <- c("Headwater-Intermediate", "Headwater-Mainstem",
  "Intermediate-Mainstem")

# Dispersion views. The primary views are the standard dissimilarity for each
# data type on the complete data. Replacement removes the part of binary
# dissimilarity that comes from richness differences. The equal-feature view is
# kept only to show that thinning binary detections restates richness. Each
# role is its own BH family.
test_design <- tribble(
  ~metric, ~role, ~label,
  "molecular_equal_features", "thinning_diagnostic",
  "Molecular signatures\n(equal-feature Jaccard)",
  "microbial_hellinger", "primary", "Sediment microbes\n(Hellinger)",
  "molecular_jaccard", "primary", "Molecular signatures\n(complete Jaccard)",
  "microbial_jaccard", "sensitivity", "Sediment microbes\n(binary Jaccard)",
  "molecular_replacement", "replacement", "Molecular signatures\n(Jaccard replacement)",
  "microbial_replacement", "replacement", "Sediment microbes\n(Jaccard replacement)"
)
metric_labels <- as_labeller(setNames(test_design$label, test_design$metric))
# Molecular views are compared with molecular richness, microbial views with
# ASV richness.
molecular_metrics <- c("molecular_equal_features", "molecular_jaccard",
  "molecular_replacement")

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
# Jaccard dissimilarity itself is tested in supporting/10_distance_decay.R.
pair_components <- c("replacement", "richness_difference", "richness_share")
# Two separations between sites: channel distance and the ratio of their
# drainage areas. Each is tested within flow-connected and unconnected pairs.
pair_separations <- c("watercourse_km", "log10_drainage_ratio")
# Tolerance for matching graph distances to the centerline's outlet distances.
distance_tolerance_m <- 0.01

# Plot details. Text sizes, panel sizes, and the exporter come from
# figure_style.R. Figure 2 uses large panels; the supplementary dispersion and
# class panels use standard ones.
plot_theme <- figure_theme + theme(legend.position = "none")
point_alpha <- 0.5
site_point_size <- 1.6
pair_point_alpha <- 0.5
group_colors <- c(Headwater = "#009E73", Intermediate = "#E69F00", Mainstem = "#0072B2")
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
molecular_path <- here("data", "derived", "fticr_2016", "sediment_44_presence_absence.csv")
network_path <- here("results", "fticr_2016", "network_dispersion",
  "site_network_position_audit.csv")
thinned_path <- here("results", "fticr_2016", "river_composition",
  "mean_subsampled_jaccard.csv")
thinning_summary_path <- here("results", "fticr_2016", "river_composition",
  "subsampling_summary.csv")
environment_path <- here("data", "derived", "analysis_inputs", "environment",
  "sediment_44_environment.csv")
centerline_path <- here("data", "StreamCenterline.csv")

# Sediment samples retained at 10K reads (the microbial cohort here is the
# original fixed-10K table; no reviewed-cohort exclusion is a sediment sample).
metadata <- read_csv(metadata_path, col_types = cols(site_code = col_character())) %>%
  filter(included_10k, habitat == "sediment") %>%
  select(sample_id, site_code, site_stream_order, site_segment_number,
    site_utm_x_m, site_utm_y_m)
molecular <- read_csv(molecular_path, col_types = cols(site_code = col_character()))
network <- read_csv(network_path, col_types = cols(site_code = col_character()))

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
  mutate(network_group = case_when(
    site_stream_order %in% headwater_orders ~ "Headwater",
    site_stream_order %in% intermediate_orders ~ "Intermediate",
    site_stream_order == mainstem_order ~ "Mainstem"
  )) %>%
  mutate(network_group = factor(network_group, levels = group_levels))
stopifnot(nrow(site) == 33)

# Feature counts and outlet distances from the network-position audit.
reference <- network[match(site$site_code, network$site_code), ]
site$detected_molecular_features <- reference$detected_primary_features
site$basin_outlet_stream_distance_m <- reference$basin_outlet_stream_distance_m
write_csv(site, file.path(results_dir, "matched_site_manifest.csv"))

# Drainage area and sediment organic content for all 44 molecular sites.
environment <- read_csv(environment_path, col_types = cols(site_code = col_character())) %>%
  select(site_code, site_drainage_area_ha, sediment_organic_content_percent)

# 3. Community tables and distances on the matched sites -----------------------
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

# Equal-feature Jaccard: mean pairwise distances from the completed thinning.
# Each site was thinned on its own, so leaving out other sites changes nothing.
# The thinning is reused rather than rerun, so stop if it no longer matches:
# it must have thinned every site to the fewest features detected at any site.
thinning_summary <- read_csv(thinning_summary_path, show_col_types = FALSE)
stopifnot(thinning_summary$target_features == min(rowSums(pa)),
  thinning_summary$target_features == target_features)
thinned <- read_csv(thinned_path, col_types = cols(site_code = col_character()))
equal_features <- as.matrix(thinned[match(site$site_code, thinned$site_code), site$site_code])
rownames(equal_features) <- site$site_code

# Binary Jaccard dissimilarity divides into replacement, where each site holds
# features the other lacks, and richness difference, where one site holds more
# features than the other (Podani and Schmera 2011; Carvalho et al. 2012).
# Both data types use presence/absence on the complete data. (The abundance
# form would measure differences in total abundance, which are zero for
# samples rarefied to equal depth.)
community_pa <- (community > 0) * 1
site$detected_asvs <- as.integer(rowSums(community_pa))
partitions <- list(
  molecular = beta.div.comp(pa, coef = "J", quant = FALSE),
  microbial = beta.div.comp(community_pa, coef = "J", quant = FALSE)
)
molecular_replacement <- as.matrix(partitions$molecular$repl)
microbial_replacement <- as.matrix(partitions$microbial$repl)
dimnames(molecular_replacement) <- list(site$site_code, site$site_code)
dimnames(microbial_replacement) <- list(site$site_code, site$site_code)

# One distance matrix per dispersion view, in the order of test_design.
distances <- list(
  molecular_equal_features = equal_features,
  microbial_hellinger = as.matrix(dist(decostand(community, method = "hellinger"))),
  molecular_jaccard = as.matrix(vegdist(pa, method = "jaccard", binary = TRUE)),
  microbial_jaccard = as.matrix(vegdist(community, method = "jaccard", binary = TRUE)),
  molecular_replacement = molecular_replacement,
  microbial_replacement = microbial_replacement
)

# 4. Dispersion among network groups --------------------------------------------
# Distance of each site to its group's spatial median (PERMDISP). Non-Euclidean
# distances get a Lingoes correction first. Every view is tested with the same
# set of site permutations, which section 10 reuses.
set.seed(permutation_seed)
permutations <- shuffleSet(nrow(site), nset = n_permutations)
dispersion_rows <- list()
test_rows <- list()
contrast_rows <- list()
correction_rows <- list()
corrected_distances <- list()
for (i in seq_len(nrow(test_design))) {
  metric <- test_design$metric[i]
  role <- test_design$role[i]
  raw <- distances[[metric]]
  write_csv(tibble(site_code = site$site_code, as_tibble(raw, .name_repair = "minimal")),
    file.path(results_dir, paste0(metric, "_distance_matrix.csv")))

  # Lingoes correction: add a constant to every squared distance.
  ordination <- wcmdscale(as.dist(raw), eig = TRUE, add = "lingoes")
  correction <- ordination$ac
  if (is.null(correction)) {
    correction <- 0
  }
  corrected <- sqrt(raw^2 + 2 * correction)
  diag(corrected) <- 0
  corrected_distances[[metric]] <- corrected
  correction_rows[[i]] <- tibble(
    metric = metric,
    lingoes_constant = correction,
    max_distance_change = max(abs(corrected - raw))
  )

  fit <- betadisper(as.dist(corrected), site$network_group, type = "median",
    bias.adjust = TRUE)
  tested <- permutest(fit, permutations = permutations, pairwise = TRUE, parallel = 1)
  means <- tapply(fit$distances, site$network_group, mean)
  dispersion_rows[[i]] <- mutate(site, metric = metric, distance = fit$distances)
  test_rows[[i]] <- tibble(
    metric = metric,
    role = role,
    sites = nrow(site),
    headwater_mean = means["Headwater"],
    intermediate_mean = means["Intermediate"],
    mainstem_mean = means["Mainstem"],
    headwater_mainstem_ratio = means["Headwater"] / means["Mainstem"],
    statistic = tested$tab[1, "F"],
    p_value = tested$tab[1, "Pr(>F)"]
  )
  for (contrast in contrast_names) {
    groups <- strsplit(contrast, "-")[[1]]
    contrast_rows[[length(contrast_rows) + 1]] <- tibble(
      metric = metric,
      role = role,
      contrast = contrast,
      difference = means[groups[1]] - means[groups[2]],
      ratio = means[groups[1]] / means[groups[2]],
      p_value = tested$pairwise$permuted[contrast]
    )
  }
}
dispersion <- bind_rows(dispersion_rows)
tests <- bind_rows(test_rows) %>%
  group_by(role) %>%
  mutate(p_bh = p.adjust(p_value, method = "BH")) %>%
  ungroup()
contrasts <- bind_rows(contrast_rows) %>%
  group_by(role) %>%
  mutate(p_bh = p.adjust(p_value, method = "BH")) %>%
  ungroup()
write_csv(dispersion, file.path(results_dir, "site_dispersion.csv"))
write_csv(tests, file.path(results_dir, "three_group_tests.csv"))
write_csv(contrasts, file.path(results_dir, "pairwise_group_contrasts.csv"))
write_csv(bind_rows(correction_rows), file.path(results_dir, "distance_correction_audit.csv"))

# 5. Dispersion on segment-balanced site sets ----------------------------------
# Each draw takes every mainstem site (one per segment) and, from each of the
# other two groups, the same number of segments with one site per segment. The
# same sites are used for every view, molecular and microbial.
mainstem_rows <- which(site$network_group == "Mainstem")
balanced_n <- length(mainstem_rows)
# The design assumes each mainstem site lies on its own segment.
stopifnot(n_distinct(site$site_segment_number[mainstem_rows]) == balanced_n)
balanced_rows <- list()
selection_rows <- list()
start_time <- proc.time()[["elapsed"]]
for (run in seq_len(n_balanced_draws)) {
  seed <- resampling_seed + run
  set.seed(seed)
  selected <- integer(0)
  for (group in group_levels) {
    candidates <- which(site$network_group == group)
    segments <- unique(site$site_segment_number[candidates])
    if (group == "Mainstem") {
      selected <- c(selected, mainstem_rows)
    } else {
      chosen_segments <- segments[sample.int(length(segments), balanced_n)]
      for (segment in chosen_segments) {
        on_segment <- candidates[site$site_segment_number[candidates] == segment]
        selected <- c(selected, on_segment[sample.int(length(on_segment), 1)])
      }
    }
  }
  labels <- site$network_group[selected]
  selection_rows[[run]] <- site[selected, ] %>%
    transmute(run, seed, site_code, sample_id, network_group,
      segment = site_segment_number)

  # A draw that fails is recorded with succeeded = FALSE and its error message.
  for (metric in test_design$metric) {
    selected_distance <- as.dist(corrected_distances[[metric]][selected, selected])
    fit <- tryCatch(
      betadisper(selected_distance, labels, type = "median", bias.adjust = TRUE),
      error = function(e) e
    )
    means <- setNames(rep(NA_real_, length(group_levels)), group_levels)
    if (inherits(fit, "error")) {
      succeeded <- FALSE
      diagnostic <- conditionMessage(fit)
    } else {
      means <- tapply(fit$distances, labels, mean)
      succeeded <- all(is.finite(means)) && all(means > 0)
      diagnostic <- ""
    }
    balanced_rows[[length(balanced_rows) + 1]] <- tibble(
      run = run,
      seed = seed,
      metric = metric,
      samples_per_group = balanced_n,
      succeeded = succeeded,
      diagnostic = diagnostic,
      headwater_mean = means["Headwater"],
      intermediate_mean = means["Intermediate"],
      mainstem_mean = means["Mainstem"],
      headwater_mainstem_ratio = means["Headwater"] / means["Mainstem"],
      intermediate_mainstem_ratio = means["Intermediate"] / means["Mainstem"],
      headwater_intermediate_ratio = means["Headwater"] / means["Intermediate"]
    )
  }
}
balanced_runtime_seconds <- proc.time()[["elapsed"]] - start_time
balanced <- bind_rows(balanced_rows)
selections <- bind_rows(selection_rows)
write_csv(balanced, file.path(results_dir, "balanced_segment_draws.csv"))
write_csv(selections, file.path(results_dir, "balanced_site_selection.csv"))
balanced_summary <- balanced %>%
  group_by(metric) %>%
  summarize(
    draws = n(),
    successful_draws = sum(succeeded),
    failed_draws = sum(!succeeded),
    draws_with_diagnostics = sum(nchar(diagnostic) > 0),
    median_ratio = median(headwater_mainstem_ratio[succeeded]),
    min_ratio = min(headwater_mainstem_ratio[succeeded]),
    max_ratio = max(headwater_mainstem_ratio[succeeded]),
    fraction_headwater_greater_mainstem = mean(headwater_mainstem_ratio[succeeded] > 1),
    fraction_intermediate_greater_mainstem = mean(intermediate_mainstem_ratio[succeeded] > 1),
    fraction_headwater_greater_intermediate = mean(headwater_intermediate_ratio[succeeded] > 1),
    .groups = "drop"
  )
write_csv(balanced_summary, file.path(results_dir, "balanced_segment_summary.csv"))

# 6. Does each view's dispersion restate richness? ------------------------------
# A measure suited to comparing dispersion among groups should not rank sites
# by the number of features or ASVs detected in them. Correlations near one
# mean that the view mostly restates richness.
richness_rows <- list()
for (i in seq_len(nrow(test_design))) {
  metric <- test_design$metric[i]
  current <- filter(dispersion, .data$metric == .env$metric)
  if (metric %in% molecular_metrics) {
    richness_measure <- "detected_molecular_features"
  } else {
    richness_measure <- "detected_asvs"
  }
  current$richness <- current[[richness_measure]]
  within_group <- current %>%
    group_by(network_group) %>%
    summarize(rho = cor(distance, richness, method = "spearman"), .groups = "drop")
  richness_rows[[i]] <- tibble(
    metric = metric,
    role = test_design$role[i],
    richness_measure = richness_measure,
    spearman_all_sites = cor(current$distance, current$richness, method = "spearman"),
    spearman_headwater = within_group$rho[within_group$network_group == "Headwater"],
    spearman_intermediate = within_group$rho[within_group$network_group == "Intermediate"],
    spearman_mainstem = within_group$rho[within_group$network_group == "Mainstem"]
  )
}
richness_dependence <- bind_rows(richness_rows)
write_csv(richness_dependence, file.path(results_dir, "richness_dependence.csv"))

richness_panel <- dispersion %>%
  filter(metric %in% molecular_metrics) %>%
  mutate(metric = factor(metric, levels = molecular_metrics))
richness_plot <- ggplot(richness_panel,
    aes(detected_molecular_features, distance, color = network_group)) +
  geom_point(size = site_point_size, alpha = 0.7) +
  facet_wrap(~metric, scales = "free_y", ncol = 3, labeller = metric_labels) +
  scale_color_manual(values = group_colors) +
  labs(x = "Detected FT-ICR features", y = "Distance to group median", color = NULL) +
  plot_theme +
  theme(legend.position = "bottom") +
  fixed_panels(n_col = length(molecular_metrics))
save_figure(richness_plot,
  file.path(figures_dir, "2016_matched_sediment_dispersion_richness_dependence.pdf"))

# 7. Model the downstream decline in molecular richness -------------------------
# Three simple regressions describe the chain from network position to sediment
# organic content to detected features. The joint model then asks whether
# drainage area still matters once organic content is known. Extracts used a
# fixed sediment mass, so detected features are counted per unit sediment.
# The matched 33 sites are the primary set; all 44 molecular sites are a check.
# ASV richness at equal sequencing depth is the microbial contrast (33 only).
site_sets <- list(
  matched_33 = select(site, site_code, detected_molecular_features, detected_asvs),
  molecular_44 = transmute(network, site_code,
    detected_molecular_features = detected_primary_features, detected_asvs = NA_integer_)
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

# 8. Separation of every pair of sites along the stream network ----------------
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
# Every site lies within 1 m of the centerline, and its outlet distance agrees
# with the network-position audit, which was computed separately.
stopifnot(all(site$centerline_match_error_m < 1))
stopifnot(max(abs(site_outlet_distance - site$basin_outlet_stream_distance_m)) <
  distance_tolerance_m)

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

# 9. Divide Jaccard dissimilarity into replacement and richness difference -----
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

# 10. Test each component against separation, within each set of pairs -------
# Water carries material between flow-connected sites, so composition may
# change along a flow path and not between separate branches. The correlation
# with each separation is computed within flow-connected and within
# unconnected pairs, and the last test compares the two slopes. The null
# permutes whole sites in the component matrix (the permutations of section
# 4), while separations and flow connections stay in place. All tests are
# two-sided.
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

# 11. Figure 2: organic content, richness, and flow paths ----------------------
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

# 12. Dispersion panels for every view (supplement) ----------------------------
dispersion_panels <- list()
for (metric in test_design$metric) {
  panel <- filter(dispersion, .data$metric == .env$metric)
  sizes <- table(panel$network_group)
  x_labels <- paste0(group_levels, "\n(n = ", as.integer(sizes[group_levels]), ")")
  p <- ggplot(panel, aes(network_group, distance, color = network_group)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.5) +
    geom_point(position = position_jitter(width = 0.1, height = 0, seed = plot_seed),
      size = figure_point_size, alpha = point_alpha) +
    facet_wrap(~metric, labeller = metric_labels) +
    scale_color_manual(values = group_colors) +
    scale_x_discrete(labels = x_labels) +
    labs(x = NULL, y = "Distance to group median") +
    plot_theme +
    fixed_panels()
  dispersion_panels[[metric]] <- p
  save_figure(p, file.path(figures_dir,
    paste0("2016_matched_sediment_dispersion_", metric, ".pdf")))
}
comparison <- wrap_plots(dispersion_panels[c("molecular_jaccard", "microbial_hellinger")],
  ncol = 2) +
  plot_annotation(tag_levels = "A")
save_figure(comparison,
  file.path(figures_dir, "2016_matched_sediment_dispersion_comparison.pdf"))
replacement_comparison <- wrap_plots(
  dispersion_panels[c("molecular_replacement", "microbial_replacement")], ncol = 2) +
  plot_annotation(tag_levels = "A")
save_figure(replacement_comparison,
  file.path(figures_dir, "2016_matched_sediment_dispersion_replacement_comparison.pdf"))

# 13. Molecular class fractions on all 44 sites (supplement) --------------------
# Each site's fraction of detected features in each compound class was saved
# by supporting/02. Sites are ordered by network group, then drainage area.
class_table <- read_csv(file.path(class_results_dir, "site_class_fractions.csv"),
  col_types = cols(site_code = col_character()))
class_reference <- network[match(class_table$site_code, network$site_code), ]
class_site_order <- network %>%
  mutate(network_group = factor(network_group, levels = group_levels)) %>%
  arrange(network_group, site_drainage_area_ha, site_code)
class_table$network_group <- factor(class_reference$network_group, levels = group_levels)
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
class_group_counts <- table(factor(network$network_group, levels = group_levels))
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
  Headwater = "headwater", Intermediate = "intermediate", Mainstem = "mainstem")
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

# 14. Record the settings --------------------------------------------------------
run_settings <- tibble(n_permutations, n_balanced_draws, target_depth, target_features,
  n_feature_draws, permutation_seed, resampling_seed, plot_seed, balanced_runtime_seconds)
write_csv(run_settings, file.path(results_dir, "run_settings.csv"))
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(results_dir, "session_info.txt"))
print(tests)
print(balanced_summary)
print(richness_dependence)
print(richness_models, n = Inf)
print(partition_shares)
print(flow_tests, n = Inf)
