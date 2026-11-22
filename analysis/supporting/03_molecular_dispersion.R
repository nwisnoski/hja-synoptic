# Molecular heterogeneity across the 2016 stream network; no intensity weighting.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)
library(permute)
source(here("analysis", "figure_style.R"))

# 1. Settings and plotting theme ------------------------------------------------
results_dir <- here("results", "fticr_2016", "network_dispersion")
figures_dir <- here("figures", "supplement", "molecular")
null_seed <- 20261007
permutation_seed <- 20261008
resampling_seed <- 20261009
plot_seed <- 20261010
reuse_matching_null <- TRUE
n_null <- 1999
null_batch_size <- 20
n_permutations <- 9999
n_balanced_draws <- 1000
headwater_orders <- c(1, 2)
mainstem_order <- 5
chemistry_variables <- c("mean_detected_h_c", "mean_detected_o_c",
  "nitrogen_fraction", "protein_like_fraction", "tannin_like_fraction")
group_levels <- c("Headwater", "Intermediate", "Mainstem")
group_colors <- c(Headwater = "#009E73", Intermediate = "#E69F00",
  Mainstem = "#0072B2")
metric_labels <- c(
  jaccard = "Binary Jaccard",
  replacement = "Jaccard replacement",
  equal_features = "Equal-feature Jaccard",
  chemical_properties = "Formula properties"
)
# Text sizes, panel sizes, and the exporter come from figure_style.R.
plot_theme <- figure_theme

# 2. Match site identities and derive audited network positions ------------------
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
pa_path <- here("data", "derived", "fticr_2016", "sediment_44_presence_absence.csv")
composition_dir <- here("results", "fticr_2016", "river_composition")
site_path <- file.path(composition_dir, "site_formula_composition.csv")
components_path <- file.path(composition_dir, "molecular_pairwise_components.csv")
thinned_path <- file.path(composition_dir, "mean_subsampled_jaccard.csv")
centerline_path <- here("data", "StreamCenterline.csv")

pa_table <- read_csv(pa_path, col_types = cols(site_code = col_character()))
pa <- as.matrix(pa_table[, -1])
rownames(pa) <- pa_table$site_code
pa <- pa[, colSums(pa) > 0, drop = FALSE]
site <- read_csv(site_path, col_types = cols(site_code = col_character()))
site <- site[match(rownames(pa), site$site_code), ]
# Stop if a site is missing from the composition table, which match() would
# otherwise turn into a row of NAs.
stopifnot(identical(site$site_code, rownames(pa)))
site$network_group <- case_when(
  site$site_stream_order %in% headwater_orders ~ "Headwater",
  site$site_stream_order == mainstem_order ~ "Mainstem",
  TRUE ~ "Intermediate"
)
site$network_group <- factor(site$network_group, levels = group_levels)

# The raw header has a trailing comma but data rows have seven fields.
# D is basin-outlet stream distance; the site's original distance is
# valley-local. The outlet's elevation is NaN in the source; it is not used.
geometry <- read_csv(centerline_path, skip = 1,
  col_names = c("x", "y", "elevation", "outlet_distance", "upstream_area",
    "order", "segment"),
  col_types = cols(.default = col_double()))
# A malformed row would be read as NAs without an error.
stopifnot(nrow(problems(geometry)) == 0)
geometry_missingness <- tibble(
  variable = names(geometry),
  nonfinite_values = colSums(!is.finite(as.matrix(geometry)))
)
write_csv(geometry_missingness,
  file.path(results_dir, "geometry_missingness_audit.csv"))

# Match each site to the nearest centerline vertex on its own segment.
network_audit <- site %>%
  select(site_code, network_group, site_stream_order, site_segment_number,
    site_utm_x_m, site_utm_y_m, site_drainage_area_ha,
    detected_primary_features, site_distance_to_outlet_m)
network_audit$centerline_match_error_m <- NA_real_
network_audit$basin_outlet_stream_distance_m <- NA_real_
network_audit$centerline_stream_order <- NA_real_
network_audit$centerline_upstream_area_ha <- NA_real_
for (i in seq_len(nrow(site))) {
  candidates <- which(geometry$segment == site$site_segment_number[i])
  distance_squared <- (geometry$x[candidates] - site$site_utm_x_m[i])^2 +
    (geometry$y[candidates] - site$site_utm_y_m[i])^2
  nearest <- candidates[which.min(distance_squared)]
  network_audit$centerline_match_error_m[i] <- sqrt(min(distance_squared))
  network_audit$basin_outlet_stream_distance_m[i] <-
    geometry$outlet_distance[nearest]
  network_audit$centerline_stream_order[i] <- geometry$order[nearest]
  network_audit$centerline_upstream_area_ha[i] <-
    geometry$upstream_area[nearest] / 10000
}
network_audit$order_matches <-
  network_audit$site_stream_order == network_audit$centerline_stream_order
write_csv(network_audit,
  file.path(results_dir, "site_network_position_audit.csv"))

group_sampling <- site %>%
  group_by(network_group) %>%
  summarize(
    sites = n(),
    segments = n_distinct(site_segment_number),
    minimum_features = min(detected_primary_features),
    maximum_features = max(detected_primary_features),
    .groups = "drop"
  )
write_csv(group_sampling, file.path(results_dir, "group_sampling_summary.csv"))

# 3. Molecular incidence and standardized chemical-property distances -----------
jaccard <- as.matrix(vegdist(pa, method = "jaccard", binary = TRUE))

# Fill the replacement matrix from the pair table written by supporting 02.
components <- read_csv(components_path,
  col_types = cols(site_1 = col_character(), site_2 = col_character()))
replacement <- matrix(0, nrow(site), nrow(site), dimnames = dimnames(jaccard))
for (i in seq_len(nrow(components))) {
  a <- match(components$site_1[i], site$site_code)
  b <- match(components$site_2[i], site$site_code)
  replacement[a, b] <- components$replacement[i]
  replacement[b, a] <- components$replacement[i]
}

thinned <- read_csv(thinned_path, col_types = cols(site_code = col_character()))
thinned <- thinned[match(site$site_code, thinned$site_code), ]
equal_features <- as.matrix(thinned[, site$site_code])
dimnames(equal_features) <- dimnames(jaccard)

chemical_matrix <- scale(as.matrix(site[, chemistry_variables]))
rownames(chemical_matrix) <- site$site_code
chemical_scaling <- tibble(
  variable = chemistry_variables,
  center = attr(chemical_matrix, "scaled:center"),
  scale = attr(chemical_matrix, "scaled:scale")
)
write_csv(chemical_scaling,
  file.path(results_dir, "chemical_property_scaling.csv"))

distances <- list(
  jaccard = jaccard,
  replacement = replacement,
  equal_features = equal_features,
  chemical_properties = as.matrix(dist(chemical_matrix))
)

# 4. Richness-constrained Raup-Crick using one regional 44-site pool --------------
# r1 keeps each site's observed feature count and draws without replacement,
# weighted by feature frequency across all 44 sites. Groups use the same pool.
# Half of ties is explicit, matching the PNNL presence/absence RC workflow.
# Shared counts decrease as dissimilarity increases: null shared > observed
# contributes to a positive RC. Values run from -1 (similar) to +1 (different).
triangle <- lower.tri(jaccard)
key_path <- file.path(results_dir, "null_input_checksum.csv")
rc_path <- file.path(results_dir, "raup_crick_signed_matrix.csv")
rc_diagnostics_path <- file.path(results_dir,
  "raup_crick_pairwise_diagnostics.csv")
null_audit_path <- file.path(results_dir, "null_model_audit.csv")

# The null simulation is reused only if its input, model, and seed match.
current_null_key <- tibble(
  input_md5 = unname(tools::md5sum(pa_path)),
  null_model = "r1",
  tie_rule = "midpoint",
  simulations = n_null,
  seed = null_seed
)
null_files <- c(key_path, null_audit_path, rc_path, rc_diagnostics_path)
reuse_null <- FALSE
if (reuse_matching_null && all(file.exists(null_files))) {
  saved_key <- read_csv(key_path, show_col_types = FALSE)
  reuse_null <- isTRUE(all.equal(as.data.frame(saved_key),
    as.data.frame(current_null_key)))
}

if (reuse_null) {
  rc_table <- read_csv(rc_path, col_types = cols(site_code = col_character()))
  # The saved matrix must be in the current site order.
  stopifnot(identical(rc_table$site_code, site$site_code))
  rc <- as.matrix(rc_table[, site$site_code])
  dimnames(rc) <- dimnames(jaccard)
  null_diagnostics <- read_csv(rc_diagnostics_path,
    col_types = cols(site_1 = col_character(), site_2 = col_character()))
  message("Reusing checksum-, seed-, and simulation-matched null outputs.")
} else {
  set.seed(null_seed)
  null_timing <- system.time(
    null_fit <- oecosimu(pa, function(x) tcrossprod(x)[triangle],
      method = "r1", nsimul = n_null, batchsize = null_batch_size,
      parallel = 1, alternative = "greater")
  )
  observed_shared <- as.vector(tcrossprod(pa)[triangle])
  simulated_shared <- null_fit$oecosimu$simulated

  # Signed Raup-Crick for each pair of sites.
  greater_fraction <- rowMeans(simulated_shared > observed_shared)
  tie_fraction <- rowMeans(simulated_shared == observed_shared)
  rc_signed <- 2 * (greater_fraction + 0.5 * tie_fraction) - 1
  rc <- matrix(0, nrow(site), nrow(site), dimnames = dimnames(jaccard))
  rc[triangle] <- rc_signed
  rc <- rc + t(rc)
  write_csv(
    tibble(site_code = rownames(rc), as_tibble(rc, .name_repair = "minimal")),
    rc_path
  )

  exceeds_or_ties <- (simulated_shared > observed_shared) +
    0.5 * (simulated_shared == observed_shared)
  null_diagnostics <- tibble(
    site_1 = rownames(pa)[row(jaccard)[triangle]],
    site_2 = rownames(pa)[col(jaccard)[triangle]],
    observed_shared = observed_shared,
    null_mean_shared = rowMeans(simulated_shared),
    rc_signed = rc_signed,
    tie_fraction = tie_fraction,
    monte_carlo_se = 2 * apply(exceeds_or_ties, 1, sd) / sqrt(n_null)
  )
  write_csv(null_diagnostics, rc_diagnostics_path)

  null_audit <- tibble(
    null_model = "r1",
    sites = nrow(pa),
    regional_features = ncol(pa),
    simulations = n_null,
    seed = null_seed,
    elapsed_seconds = unname(null_timing["elapsed"]),
    saturated_minus_one = sum(rc_signed == -1),
    saturated_plus_one = sum(rc_signed == 1)
  )
  write_csv(null_audit, null_audit_path)
  write_csv(current_null_key, key_path)
  rm(null_fit, simulated_shared, exceeds_or_ties)
}

# 5. Three-group dispersion and site-label RC tests ------------------------------
# All 44 sites enter primary three-group tests. Pairwise contrasts are
# secondary. Spatial median, bias adjustment, and all dimensions are retained.
set.seed(permutation_seed)
permutations <- shuffleSet(nrow(site), nset = n_permutations)
contrast_names <- c("Headwater-Intermediate", "Headwater-Mainstem",
  "Intermediate-Mainstem")
dispersion_rows <- list()
omnibus_rows <- list()
contrast_rows <- list()
correction_rows <- list()
corrected_distances <- list()
for (metric in names(distances)) {
  # Add the Lingoes constant so the distances embed in Euclidean space.
  raw <- distances[[metric]]
  ordination <- wcmdscale(as.dist(raw), eig = TRUE, add = "lingoes")
  correction <- ordination$ac
  corrected <- sqrt(raw^2 + 2 * correction)
  diag(corrected) <- 0
  corrected_distances[[metric]] <- corrected
  correction_rows[[metric]] <- tibble(metric = metric,
    lingoes_constant = correction)

  fit <- betadisper(as.dist(corrected), site$network_group,
    type = "median", bias.adjust = TRUE)
  dispersion_rows[[metric]] <- tibble(
    site_code = site$site_code,
    network_group = site$network_group,
    metric = metric,
    distance = fit$distances
  )
  permutation_result <- permutest(fit, permutations = permutations,
    pairwise = TRUE, parallel = 1)
  means <- tapply(fit$distances, site$network_group, mean)
  omnibus_rows[[metric]] <- tibble(
    metric = metric,
    test = "Three-group PERMDISP",
    sites = nrow(site),
    headwater_mean = means["Headwater"],
    intermediate_mean = means["Intermediate"],
    mainstem_mean = means["Mainstem"],
    statistic = permutation_result$tab[1, "F"],
    p_value = permutation_result$tab[1, "Pr(>F)"]
  )
  for (contrast in contrast_names) {
    groups <- strsplit(contrast, "-", fixed = TRUE)[[1]]
    contrast_rows[[length(contrast_rows) + 1]] <- tibble(
      metric = metric,
      contrast = contrast,
      first_mean = means[groups[1]],
      second_mean = means[groups[2]],
      difference = means[groups[1]] - means[groups[2]],
      ratio = means[groups[1]] / means[groups[2]],
      p_two_sided = permutation_result$pairwise$permuted[contrast],
      p_first_greater = NA_real_
    )
  }
}
dispersion <- bind_rows(dispersion_rows)
write_csv(dispersion, file.path(results_dir, "site_dispersion.csv"))
write_csv(bind_rows(correction_rows),
  file.path(results_dir, "distance_correction_audit.csv"))

# RC group means compare within-group pairs. Permute sites across all three
# groups, preserving 24/14/6 labels. No pair is an independent replicate.
observed_rc_means <- numeric(length(group_levels))
names(observed_rc_means) <- group_levels
for (group in group_levels) {
  indices <- which(site$network_group == group)
  observed_rc_means[group] <- mean(as.dist(rc[indices, indices]))
}
observed_omnibus <- sum((observed_rc_means - mean(observed_rc_means))^2)

rc_permutation_means <- matrix(NA_real_, n_permutations, length(group_levels),
  dimnames = list(NULL, group_levels))
for (i in seq_len(n_permutations)) {
  labels <- site$network_group[permutations[i, ]]
  for (group in group_levels) {
    indices <- which(labels == group)
    rc_permutation_means[i, group] <- mean(as.dist(rc[indices, indices]))
  }
}
rc_permutation_omnibus <-
  rowSums((rc_permutation_means - rowMeans(rc_permutation_means))^2)

omnibus_rows$raup_crick <- tibble(
  metric = "raup_crick",
  test = "Three-group site-label RC spread",
  sites = nrow(site),
  headwater_mean = observed_rc_means["Headwater"],
  intermediate_mean = observed_rc_means["Intermediate"],
  mainstem_mean = observed_rc_means["Mainstem"],
  statistic = observed_omnibus,
  p_value = (1 + sum(rc_permutation_omnibus >= observed_omnibus)) /
    (1 + n_permutations)
)
for (contrast in contrast_names) {
  groups <- strsplit(contrast, "-", fixed = TRUE)[[1]]
  observed <- observed_rc_means[groups[1]] - observed_rc_means[groups[2]]
  simulated <- rc_permutation_means[, groups[1]] -
    rc_permutation_means[, groups[2]]
  contrast_rows[[length(contrast_rows) + 1]] <- tibble(
    metric = "raup_crick",
    contrast = contrast,
    first_mean = observed_rc_means[groups[1]],
    second_mean = observed_rc_means[groups[2]],
    difference = observed,
    ratio = NA_real_,
    p_two_sided = (1 + sum(abs(simulated) >= abs(observed))) /
      (1 + n_permutations),
    p_first_greater = (1 + sum(simulated >= observed)) / (1 + n_permutations)
  )
}

tests <- bind_rows(omnibus_rows) %>%
  mutate(p_bh_five_tests = p.adjust(p_value, method = "BH"))
contrasts <- bind_rows(contrast_rows) %>%
  mutate(p_bh_fifteen_contrasts = p.adjust(p_two_sided, method = "BH"))
write_csv(tests, file.path(results_dir, "three_group_tests.csv"))
write_csv(contrasts, file.path(results_dir, "pairwise_group_contrasts.csv"))
write_csv(filter(contrasts, contrast == "Headwater-Mainstem"),
  file.path(results_dir, "headwater_mainstem_tests.csv"))
rc_permutations <- tibble(
  permutation = seq_len(n_permutations),
  as_tibble(rc_permutation_means),
  omnibus_spread = rc_permutation_omnibus
)
write_csv(rc_permutations,
  file.path(results_dir, "raup_crick_site_label_permutations.csv"))

# Pair tables include geography to make differences in spatial extent
# inspectable.
site_coordinates <- as.matrix(site[, c("site_utm_x_m", "site_utm_y_m")])
pairwise <- null_diagnostics %>%
  mutate(
    group_1 = site$network_group[match(site_1, site$site_code)],
    group_2 = site$network_group[match(site_2, site$site_code)],
    within_group = ifelse(group_1 == group_2, as.character(group_1),
      NA_character_),
    geographic_distance_m = as.vector(dist(site_coordinates)),
    jaccard = as.vector(as.dist(jaccard)),
    replacement = as.vector(as.dist(replacement))
  )
write_csv(pairwise, file.path(results_dir, "molecular_network_pairs.csv"))

within_group_summary <- pairwise %>%
  filter(!is.na(within_group)) %>%
  group_by(within_group) %>%
  summarize(
    pairs = n(),
    mean_rc = mean(rc_signed),
    median_rc = median(rc_signed),
    mean_geographic_distance_m = mean(geographic_distance_m),
    .groups = "drop"
  )
write_csv(within_group_summary,
  file.path(results_dir, "within_group_pair_summary.csv"))

# 6. Balance site numbers and avoid sampling the same segment twice -------------
# Each draw selects six distinct headwater and six distinct intermediate
# segments, then one site per segment. All six mainstem sites are retained.
# These are sensitivity effect distributions, not confidence intervals or
# independent tests.
headwater_indices <- which(site$network_group == "Headwater")
headwater_segments <- unique(site$site_segment_number[headwater_indices])
intermediate_indices <- which(site$network_group == "Intermediate")
intermediate_segments <- unique(site$site_segment_number[intermediate_indices])
mainstem_indices <- which(site$network_group == "Mainstem")
# The design assumes six mainstem sites, each on its own segment.
stopifnot(length(mainstem_indices) == 6,
  n_distinct(site$site_segment_number[mainstem_indices]) == 6)

balanced_rows <- list()
selection_rows <- list()
for (run in seq_len(n_balanced_draws)) {
  set.seed(resampling_seed + run)
  # Six headwater segments, then one site in each.
  segments <- sample(headwater_segments, length(mainstem_indices))
  selected_head <- integer(length(segments))
  for (j in seq_along(segments)) {
    on_segment <- site$site_segment_number[headwater_indices] == segments[j]
    candidates <- headwater_indices[on_segment]
    selected_head[j] <- candidates[sample.int(length(candidates), 1)]
  }
  # Six intermediate segments, then one site in each.
  middle_segments <- sample(intermediate_segments, length(mainstem_indices))
  selected_middle <- integer(length(middle_segments))
  for (j in seq_along(middle_segments)) {
    on_segment <-
      site$site_segment_number[intermediate_indices] == middle_segments[j]
    candidates <- intermediate_indices[on_segment]
    selected_middle[j] <- candidates[sample.int(length(candidates), 1)]
  }
  selected <- c(selected_head, selected_middle, mainstem_indices)
  labels <- droplevels(site$network_group[selected])
  selection_rows[[run]] <- tibble(
    run = run,
    seed = resampling_seed + run,
    site_code = site$site_code[selected],
    network_group = labels,
    segment = site$site_segment_number[selected]
  )

  for (metric in names(corrected_distances)) {
    selected_distances <- corrected_distances[[metric]][selected, selected]
    fit <- betadisper(as.dist(selected_distances), labels,
      type = "median", bias.adjust = TRUE)
    means <- tapply(fit$distances, labels, mean)
    balanced_rows[[length(balanced_rows) + 1]] <- tibble(
      run = run,
      metric = metric,
      headwater_mean = means["Headwater"],
      intermediate_mean = means["Intermediate"],
      mainstem_mean = means["Mainstem"],
      intermediate_mainstem_ratio = means["Intermediate"] / means["Mainstem"],
      headwater_intermediate_ratio = means["Headwater"] / means["Intermediate"],
      difference = means["Headwater"] - means["Mainstem"],
      ratio = means["Headwater"] / means["Mainstem"]
    )
  }

  headwater_rc <- mean(as.dist(rc[selected_head, selected_head]))
  intermediate_rc <- mean(as.dist(rc[selected_middle, selected_middle]))
  mainstem_rc <- mean(as.dist(rc[mainstem_indices, mainstem_indices]))
  balanced_rows[[length(balanced_rows) + 1]] <- tibble(
    run = run,
    metric = "raup_crick",
    headwater_mean = headwater_rc,
    intermediate_mean = intermediate_rc,
    mainstem_mean = mainstem_rc,
    intermediate_mainstem_ratio = NA_real_,
    headwater_intermediate_ratio = NA_real_,
    difference = headwater_rc - mainstem_rc,
    ratio = NA_real_
  )
}
balanced <- bind_rows(balanced_rows)
write_csv(balanced, file.path(results_dir, "balanced_segment_draws.csv"))
write_csv(bind_rows(selection_rows),
  file.path(results_dir, "balanced_site_selection.csv"))

balanced_summary <- balanced %>%
  group_by(metric) %>%
  summarize(
    draws = n(),
    median_difference = median(difference),
    min_difference = min(difference),
    max_difference = max(difference),
    fraction_headwater_greater = mean(difference > 0),
    median_ratio = median(ratio),
    median_intermediate_mainstem_ratio = median(intermediate_mainstem_ratio),
    median_headwater_intermediate_ratio = median(headwater_intermediate_ratio),
    fraction_intermediate_greater_mainstem =
      mean(intermediate_mean > mainstem_mean),
    fraction_headwater_greater_intermediate =
      mean(headwater_mean > intermediate_mean),
    .groups = "drop"
  )
write_csv(balanced_summary,
  file.path(results_dir, "balanced_segment_summary.csv"))

# 7. Individual vector figures and reproducibility record -----------------------
# Only the plotted centerline is reduced to approximately 10-m vertex spacing.
map_lines <- geometry %>%
  group_by(segment) %>%
  filter(row_number() %% 10 == 1 | row_number() == n()) %>%
  ungroup()
p_map <- ggplot(map_lines, aes(x, y, group = segment)) +
  geom_path(color = "#B0B0B0", linewidth = 0.35) +
  geom_point(data = site,
    aes(site_utm_x_m, site_utm_y_m, color = network_group),
    inherit.aes = FALSE, size = figure_point_size) +
  scale_color_manual(values = group_colors, name = NULL) +
  coord_equal() +
  utm_km_scales +
  plot_theme +
  fixed_equal_panels(c(map_lines$x, site$site_utm_x_m),
    c(map_lines$y, site$site_utm_y_m))
save_figure(p_map, file.path(figures_dir, "2016_fticr_network_groups.pdf"))

set.seed(plot_seed)
for (metric in c("jaccard", "equal_features", "chemical_properties")) {
  panel <- dispersion[dispersion$metric == metric, ]
  p <- ggplot(panel, aes(network_group, distance, color = network_group)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.5) +
    geom_jitter(width = 0.1, height = 0, size = figure_point_size,
      alpha = 0.85) +
    scale_color_manual(values = group_colors, guide = "none") +
    labs(x = NULL, y = "Distance to group\nspatial median") +
    plot_theme +
    fixed_panels()
  save_figure(p,
    file.path(figures_dir, paste0("2016_fticr_dispersion_", metric, ".pdf")))
}

within_pairs <- pairwise %>%
  filter(!is.na(within_group)) %>%
  mutate(within_group = factor(within_group, levels = group_levels))
p_rc <- ggplot(within_pairs, aes(within_group, rc_signed, color = within_group)) +
  geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed",
    color = "#777777") +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, height = 0, size = figure_small_point_size,
    alpha = 0.4) +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_y_continuous(limits = c(-1, 1)) +
  labs(x = NULL, y = "Within-group\nRaup-Crick (signed)") +
  plot_theme +
  fixed_panels()
save_figure(p_rc, file.path(figures_dir, "2016_fticr_network_raup_crick.pdf"))

# Dispersion ratios across the balanced draws, for each distance.
ratio_columns <- c("ratio", "intermediate_mainstem_ratio",
  "headwater_intermediate_ratio")
ratio_labels <- c("Headwater / mainstem", "Intermediate / mainstem",
  "Headwater / intermediate")
balanced_plot <- balanced %>%
  filter(metric != "raup_crick") %>%
  select(run, metric, all_of(ratio_columns)) %>%
  pivot_longer(all_of(ratio_columns), names_to = "comparison",
    values_to = "ratio_value") %>%
  mutate(
    comparison = factor(comparison, levels = ratio_columns,
      labels = ratio_labels),
    metric = factor(metric, levels = names(metric_labels))
  )
p_balanced <- ggplot(balanced_plot, aes(metric, ratio_value, fill = comparison)) +
  geom_hline(yintercept = 1, color = "#777777", linetype = "dashed") +
  geom_boxplot(outlier.size = 0.3, width = 0.7, linewidth = 0.3,
    position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = c("#0072B2", "#E69F00", "#009E73"), name = NULL) +
  scale_x_discrete(labels = metric_labels) +
  coord_flip() +
  labs(x = NULL, y = "Dispersion ratio (6 sites per group)") +
  plot_theme +
  fixed_panels(figure_large_panel_width, figure_large_panel_height)
save_figure(p_balanced,
  file.path(figures_dir, "2016_fticr_balanced_dispersion.pdf"))

capture.output(sessionInfo(), file = file.path(results_dir, "session_info.txt"))
print(tests)
print(balanced_summary)
