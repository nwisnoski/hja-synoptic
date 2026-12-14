# Figure 1: habitat diversity, composition, and matched-habitat iCAMP process
# importance, with supplementary tests and the sampling map.
# Run 04_microbial_tables.R and 06_unifrac.R first; iCAMP results are saved.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(vegan)
library(permute)
library(sf)
library(ggplot2)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
data_dir <- here("data", "derived", "soil_porewater_sediment_2016")
results_dir <- here("results", "diversity_2016", "soil_porewater_sediment")
figures_dir <- here("figures", "supplement", "habitat_diversity")
icamp_figures_dir <- here("figures", "supplement", "icamp", "reviewed_pool")
manuscript_dir <- here("figures", "manuscript")
icamp_results_dir <- here("results", "icamp_2016", "reviewed_pool_castor")
figure_prefix <- "2016_soil_porewater_sediment_"

target_depth <- 10000L
n_permutations <- 9999L
base_seed <- 20261010L
alpha <- 0.05

# Soil inventory sensitivity: draw 3 of the 15 soils, 1000 times.
soil_inventory_draws <- 1000L
soil_inventory_size <- 3L

# Habitat labels, colors, and markers shared by every panel.
habitat_levels <- c("soil", "sediment", "hyporheic")
habitat_labels <- c(soil = "Soil", sediment = "Sediment", hyporheic = "Porewater")
habitat_colors <- c(soil = "#D55E00", sediment = "#009E73", hyporheic = "#0072B2")
habitat_shapes <- c(soil = 17, sediment = 16, hyporheic = 15)
group_levels <- c("Headwater", "Downstream")
diversity_labels <- c(
  q0 = "ASV richness (q = 0)",
  q1 = "Hill diversity (q = 1)",
  q2 = "Hill diversity (q = 2)"
)

# Plot details. Text sizes, panel sizes, and the exporter come from
# figure_style.R. Every 10th centerline point is enough to draw the map.
plot_theme <- figure_theme
point_alpha <- 0.5
centerline_stride <- 10L

# iCAMP processes. Figure 1 C-D shows all five for each stream group; the
# supplement shows the site pairs behind two of them.
icamp_habitats <- c("sediment", "hyporheic")
process_labels <- c(
  Heterogeneous.Selection = "Heterogeneous selection",
  Homogeneous.Selection = "Homogeneous selection",
  Dispersal.Limitation = "Dispersal limitation",
  Homogenizing.Dispersal = "Homogenizing dispersal",
  Drift.and.Others = "Drift and other processes"
)
# Color, marker, and horizontal offset of each process in Figure 1 C-D. The
# colors are distinct from the habitat colors and from each other under
# simulated color-vision deficiency. The offsets keep the interquartile bars of
# processes with similar importance from covering each other.
process_style <- tribble(
  ~process, ~color, ~shape, ~offset,
  "Heterogeneous.Selection", "#882255", 18, -0.12,
  "Homogeneous.Selection", "#332288", 15, -0.06,
  "Dispersal.Limitation", "#E69F00", 16, 0,
  "Homogenizing.Dispersal", "#666600", 25, 0.06,
  "Drift.and.Others", "#7F7F7F", 17, 0.12
)
process_colors <- setNames(process_style$color, process_style$process)
process_shapes <- setNames(process_style$shape, process_style$process)
# Heights (%) of the process names at the porewater end of the lines, set by
# hand so that names of processes with similar importance do not overlap.
process_label_heights <- tribble(
  ~network_group, ~process, ~label_y,
  "Headwater", "Dispersal.Limitation", 46.5,
  "Headwater", "Drift.and.Others", 40,
  "Headwater", "Homogeneous.Selection", 11,
  "Headwater", "Heterogeneous.Selection", 5.5,
  "Headwater", "Homogenizing.Dispersal", 0.5,
  "Downstream", "Drift.and.Others", 46.5,
  "Downstream", "Dispersal.Limitation", 40,
  "Downstream", "Homogeneous.Selection", 11,
  "Downstream", "Heterogeneous.Selection", 5.5,
  "Downstream", "Homogenizing.Dispersal", 0.5
)
process_label_x <- 2.3
# Processes whose individual site pairs are shown in the supplement.
icamp_processes <- tribble(
  ~panel, ~process, ~label,
  "icamp_dispersal_limitation", "Dispersal.Limitation", "Dispersal limitation",
  "icamp_homogeneous_selection", "Homogeneous.Selection", "Homogeneous selection"
)
# Pairs of sites from different stream groups are shown in the supplement only.
between_groups <- "Between groups"
icamp_axis_max <- 60
icamp_pair_point_alpha <- 0.35
icamp_jitter_width <- 0.16
icamp_point_seed <- 20261014L

# Weighted UniFrac is the one dissimilarity in this script, so every comparison
# of microbial composition matches the ordination in Figure 1.
distance_name <- "Weighted UniFrac"

# Habitat PERMANOVA and dispersion tests: one BH family of four tests, each with
# its own seed.
habitat_design <- tribble(
  ~comparison, ~first, ~second, ~seed,
  "All three habitats", NA, NA, base_seed + 5L,
  "Soil-sediment", "soil", "sediment", base_seed + 6L,
  "Soil-porewater", "soil", "hyporheic", base_seed + 7L,
  "Sediment-porewater", "sediment", "hyporheic", base_seed + 8L
)
# The paired test at the 18 sites with both habitats.
paired_seed <- base_seed + 21L

# Same-site resemblance of sediment and porewater: two measures, each tested
# against two ways of reassigning porewater profiles among sites.
pair_design <- tribble(
  ~metric, ~null, ~seed,
  "Weighted UniFrac", "All paired sites", base_seed + 103L,
  "Weighted UniFrac", "Within stream order", base_seed + 104L,
  "Sediment ASV read share", "All paired sites", base_seed + 107L,
  "Sediment ASV read share", "Within stream order", base_seed + 108L
)

# Stream group tests of composition within each stream habitat.
stream_group_design <- tribble(
  ~habitat, ~permanova_seed, ~dispersion_seed,
  "sediment", base_seed + 252L, base_seed + 253L,
  "hyporheic", base_seed + 250L, base_seed + 251L
)

# Variables tested against composition. Drainage area is tested in both stream
# habitats; the water chemistry and hydrology describe porewater only.
environment_design <- tribble(
  ~habitat, ~variable, ~transform,
  "hyporheic", "site_drainage_area_ha", "log10",
  "hyporheic", "hyporheic_npoc_mg_l", "log10",
  "hyporheic", "hyporheic_suva254", "identity",
  "hyporheic", "hyporheic_fluorescence_index", "identity",
  "hyporheic", "hyporheic_do_mg_l", "identity",
  "hyporheic", "hyporheic_water_temperature_c", "identity",
  "hyporheic", "hyporheic_tdn_mg_l", "log10",
  "hyporheic", "sediment_hydraulic_conductivity_geomean_m_s", "log10",
  "sediment", "site_drainage_area_ha", "log10"
)
environment_design$seed <- base_seed + 300L + seq_len(nrow(environment_design))

# 2. Read the cohort and the saved distances -----------------------------------
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(icamp_figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

counts_path <- here("data", "derived", "microbial_diversity_2016", "asv_counts_10k.csv")
metadata_path <- file.path(data_dir, "sample_metadata.csv")
pair_audit_path <- file.path(data_dir, "sediment_porewater_pair_audit.csv")
weighted_unifrac_path <- here("results", "diversity_2016", "tables",
  "unifrac_weighted_10k.csv")
centerline_path <- here("data", "StreamCenterline.csv")
# The 44 sediment sites with a molecular profile.
molecular_sites_path <- here("data", "derived", "analysis_inputs", "environment",
  "sediment_44_environment.csv")
icamp_pairwise_path <- file.path(icamp_results_dir, "pairwise_process_importance.csv")
icamp_checks_path <- file.path(icamp_results_dir, "input_checksums.csv")

# Samples are rows and ASVs are columns.
count_table <- read_csv(counts_path, show_col_types = FALSE)
counts <- t(as.matrix(count_table[, -1]))
colnames(counts) <- count_table$asv_id

# Metadata rows must be in the same order as the count rows.
metadata <- read_csv(metadata_path, col_types = cols(site_code = col_character()))
stopifnot(identical(metadata$sample_id, rownames(counts)))
metadata$habitat <- factor(metadata$habitat, levels = habitat_levels)
metadata$network_group <- factor(metadata$network_group, levels = group_levels)

# Weighted UniFrac distances come from 06_unifrac.R, put in metadata order.
saved_unifrac <- read_csv(weighted_unifrac_path, show_col_types = FALSE)
unifrac <- as.matrix(saved_unifrac[, -1])
rownames(unifrac) <- saved_unifrac$sample_id
unifrac <- unifrac[metadata$sample_id, metadata$sample_id]

# The 18 sites with both a sediment and a porewater library, sorted by site.
porewater_site_info <- metadata %>%
  filter(habitat == "hyporheic") %>%
  select(site_code, site_stream_order, site_segment_number, network_group)
pairs <- read_csv(pair_audit_path, col_types = cols(site_code = col_character())) %>%
  filter(paired_manuscript) %>%
  arrange(site_code) %>%
  left_join(porewater_site_info, by = "site_code")

# 3. Diversity, ordination, and habitat tests -----------------------------------
# Hill numbers of order 0, 1, and 2.
sample_summary <- metadata %>%
  mutate(
    q0 = specnumber(counts),
    q1 = exp(diversity(counts, "shannon")),
    q2 = diversity(counts, "invsimpson")
  )
write_csv(sample_summary, file.path(results_dir, "sample_summary.csv"))

# Weighted UniFrac PCoA (Figure 1B), with a Lingoes correction for negative
# eigenvalues. Axis percentages are shares of the positive eigenvalues.
weighted_pcoa <- wcmdscale(as.dist(unifrac), k = 2, eig = TRUE, add = "lingoes")
positive_eigenvalues <- weighted_pcoa$eig[weighted_pcoa$eig > 0]
weighted_percent <- 100 * weighted_pcoa$eig[1:2] / sum(positive_eigenvalues)
weighted_scores <- metadata %>%
  select(sample_id, site_code, habitat, network_group) %>%
  mutate(
    pcoa1 = weighted_pcoa$points[sample_id, 1],
    pcoa2 = weighted_pcoa$points[sample_id, 2]
  )
write_csv(weighted_scores, file.path(results_dir, "weighted_unifrac_scores.csv"))
weighted_summary <- tibble(
  samples = nrow(metadata),
  distance = "Normalized weighted UniFrac",
  correction = "Lingoes",
  correction_constant = weighted_pcoa$ac,
  axis1_percent = weighted_percent[1],
  axis2_percent = weighted_percent[2],
  distance_reference = "Fixed-10K table; tree midpoint-rooted after pruning"
)
write_csv(weighted_summary, file.path(results_dir, "weighted_unifrac_summary.csv"))

# Habitat PERMANOVA (location) and PERMDISP (dispersion), overall and for each
# pair of habitats. Labels are permuted freely, so spatial and repeated-site
# dependence are not controlled; these tests are exploratory.
habitat_rows <- list()
dispersion_rows <- list()
for (i in seq_len(nrow(habitat_design))) {
  seed <- habitat_design$seed[i]
  three_habitats <- is.na(habitat_design$first[i])
  if (three_habitats) {
    current <- metadata
  } else {
    tested <- c(habitat_design$first[i], habitat_design$second[i])
    current <- filter(metadata, habitat %in% tested)
  }
  current$habitat <- droplevels(current$habitat)
  d <- as.dist(unifrac[current$sample_id, current$sample_id])

  set.seed(seed)
  fit <- adonis2(d ~ habitat, data = current, permutations = n_permutations)
  dispersion <- betadisper(d, current$habitat, type = "median", bias.adjust = TRUE)
  set.seed(seed + 1000L)
  dispersion_test <- permutest(dispersion, permutations = n_permutations)

  habitat_rows[[i]] <- tibble(
    comparison = habitat_design$comparison[i],
    metric = distance_name,
    samples = nrow(current),
    r_squared = fit$R2[1],
    f = fit$F[1],
    p = fit$`Pr(>F)`[1],
    dispersion_f = dispersion_test$tab$F[1],
    dispersion_p = dispersion_test$tab$`Pr(>F)`[1],
    null = "Unrestricted labels; exploratory, spatial and repeated-site dependence not controlled"
  )
  # Each sample's distance to its habitat median, from the three-habitat fit.
  if (three_habitats) {
    dispersion_rows[[i]] <- tibble(
      sample_id = current$sample_id,
      metric = distance_name,
      habitat = current$habitat,
      distance_to_median = dispersion$distances
    )
  }
}
habitat_tests <- bind_rows(habitat_rows) %>%
  mutate(
    p_bh_family4 = p.adjust(p, "BH"),
    dispersion_p_bh_family4 = p.adjust(dispersion_p, "BH")
  )
write_csv(habitat_tests, file.path(results_dir, "habitat_distribution_tests.csv"))
write_csv(bind_rows(dispersion_rows), file.path(results_dir, "habitat_dispersion.csv"))

# Paired sediment-porewater PERMANOVA at the 18 sites with both habitats. Site is
# a conditioning term and habitat labels are exchanged only within each site, so
# differences among sites cannot produce a habitat effect. Site itself cannot be
# tested by within-site exchanges, so only the habitat row is saved.
paired_metadata <- filter(metadata, sample_id %in% c(pairs$sediment_id, pairs$porewater_id))
paired_metadata$pair_site <- factor(paired_metadata$site_code)
within_site <- how(nperm = n_permutations, blocks = paired_metadata$pair_site)
paired_d <- as.dist(unifrac[paired_metadata$sample_id, paired_metadata$sample_id])
set.seed(paired_seed)
paired_fit <- adonis2(paired_d ~ pair_site + habitat, data = paired_metadata,
  by = "margin", permutations = within_site)
paired_result <- tibble(
  term = rownames(paired_fit),
  metric = distance_name,
  as.data.frame(paired_fit),
  null = "Habitat labels exchangeable within each of 18 paired sites; site conditioned"
) %>%
  filter(term == "habitat")
write_csv(paired_result, file.path(results_dir, "paired_habitat_permanova.csv"))

# 4. Share of stream reads and ASVs detected in the soil inventory -------------
# The soil inventory is every ASV detected in at least one of the 15 soils.
soil_counts <- counts[metadata$habitat == "soil", , drop = FALSE]
receiving <- filter(sample_summary, habitat != "soil")
receiving_counts <- counts[receiving$sample_id, , drop = FALSE]
soil_detected <- colSums(soil_counts > 0) > 0
soil_shared_counts <- receiving_counts[, soil_detected, drop = FALSE]
sharing <- receiving %>%
  mutate(
    soil_read_percent = 100 * rowSums(soil_shared_counts) / target_depth,
    soil_asv_percent = 100 * rowSums(soil_shared_counts > 0) / q0
  )
soil_inventory <- tibble(
  asv_id = colnames(counts),
  soil_samples_detected = colSums(soil_counts > 0)
)
write_csv(soil_inventory, file.path(results_dir, "soil_inventory.csv"))

# Coverage sensitivity: hold the stream samples fixed and rebuild the soil
# inventory from three randomly chosen soils. This isolates how much the soil
# share depends on the number of soils sampled.
draw_rows <- list()
selection_rows <- list()
for (draw_id in seq_len(soil_inventory_draws)) {
  seed <- base_seed + 2000L + draw_id
  set.seed(seed)
  selected <- sample(seq_len(nrow(soil_counts)), soil_inventory_size)
  detected <- colSums(soil_counts[selected, , drop = FALSE] > 0) > 0
  shared_counts <- receiving_counts[, detected, drop = FALSE]
  selection_rows[[draw_id]] <- tibble(
    draw_id = draw_id,
    seed = seed,
    soil_sample_id = rownames(soil_counts)[selected]
  )
  current <- tibble(
    sample_id = receiving$sample_id,
    habitat = receiving$habitat,
    read_percent = 100 * rowSums(shared_counts) / target_depth,
    asv_percent = 100 * rowSums(shared_counts > 0) / receiving$q0
  )
  draw_rows[[draw_id]] <- current %>%
    group_by(habitat) %>%
    summarize(
      median_read_percent = median(read_percent),
      median_asv_percent = median(asv_percent),
      .groups = "drop"
    ) %>%
    mutate(draw_id = draw_id, seed = seed, soil_samples = soil_inventory_size,
      status = "ok")
}
draws <- bind_rows(draw_rows)
write_csv(draws, file.path(results_dir, "soil_inventory_draws.csv"))
write_csv(bind_rows(selection_rows), file.path(results_dir, "soil_inventory_selections.csv"))
draw_summary <- draws %>%
  group_by(habitat) %>%
  summarize(
    read_q025 = quantile(median_read_percent, 0.025),
    read_q975 = quantile(median_read_percent, 0.975),
    asv_q025 = quantile(median_asv_percent, 0.025),
    asv_q975 = quantile(median_asv_percent, 0.975),
    median_read_percent = median(median_read_percent),
    median_asv_percent = median(median_asv_percent),
    .groups = "drop"
  )
write_csv(draw_summary, file.path(results_dir, "soil_inventory_sensitivity_summary.csv"))
write_csv(sharing, file.path(results_dir, "soil_sharing_by_sample.csv"))
sharing_summary <- sharing %>%
  group_by(habitat) %>%
  summarize(
    samples = n(),
    median_read_percent = median(soil_read_percent),
    median_asv_percent = median(soil_asv_percent),
    .groups = "drop"
  )
write_csv(sharing_summary, file.path(results_dir, "soil_sharing_summary.csv"))

# Soil sharing against drainage area. Sites are averaged within stream
# segments first, so every site is used without treating sites on one segment
# as independent. The four slopes form one BH family.
segment_sharing <- sharing %>%
  group_by(habitat, site_segment_number) %>%
  summarize(
    log_drainage = mean(log10(site_drainage_area_ha)),
    soil_read_percent = mean(soil_read_percent),
    soil_asv_percent = mean(soil_asv_percent),
    sites = n(),
    .groups = "drop"
  )
slope_rows <- list()
for (habitat_name in c("sediment", "hyporheic")) {
  for (metric in c("soil_read_percent", "soil_asv_percent")) {
    current <- filter(segment_sharing, habitat == habitat_name)
    fit <- lm(current[[metric]] ~ current$log_drainage)
    fit_summary <- summary(fit)
    slope_rows[[length(slope_rows) + 1]] <- tibble(
      habitat = habitat_name,
      metric = metric,
      segments = nrow(current),
      sites = sum(current$sites),
      intercept = coef(fit)[1],
      slope = coef(fit)[2],
      p = fit_summary$coefficients[2, 4],
      r_squared = fit_summary$r.squared,
      status = "Exploratory segment-mean regression; residual spatial dependence possible"
    )
  }
}
slopes <- bind_rows(slope_rows)
slopes$p_bh_family4 <- p.adjust(slopes$p, "BH")
write_csv(segment_sharing, file.path(results_dir, "soil_sharing_segment_means.csv"))
write_csv(slopes, file.path(results_dir, "soil_sharing_drainage_slopes.csv"))

# 5. Same-site resemblance of sediment and porewater ---------------------------
# The resemblance of a sediment and a porewater profile is measured by weighted
# UniFrac and by shared reads. For each measure, a cross table has sediment
# profiles as rows and porewater profiles as columns, both in site order, so the
# diagonal holds the same-site pairs. The read-share table gives the percentage
# of each porewater library's reads that belong to ASVs detected in each sediment
# profile.
sediment_detected <- counts[pairs$sediment_id, , drop = FALSE] > 0
porewater_counts <- counts[pairs$porewater_id, , drop = FALSE]
read_share <- 100 * sediment_detected %*% t(porewater_counts) / target_depth
cross_tables <- list(
  "Weighted UniFrac" = unifrac[pairs$sediment_id, pairs$porewater_id],
  "Sediment ASV read share" = read_share
)

# The null reassigns porewater profiles among sites, either freely or only
# among sites of the same stream order, and recomputes the mean of the
# reassigned pairs. Same-site pairs should have lower distance, or higher
# read sharing, than reassigned ones.
n_pairs <- nrow(pairs)
pair_results <- list()
null_rows <- list()
pair_sample_rows <- list()
for (i in seq_len(nrow(pair_design))) {
  metric <- pair_design$metric[i]
  null <- pair_design$null[i]
  cross <- cross_tables[[metric]]
  same_site <- diag(cross)
  observed <- mean(same_site)

  set.seed(pair_design$seed[i])
  if (null == "Within stream order") {
    within_order <- how(blocks = factor(pairs$site_stream_order))
    permutations <- shuffleSet(n_pairs, nset = n_permutations, control = within_order)
  } else {
    permutations <- shuffleSet(n_pairs, nset = n_permutations)
  }
  null_values <- numeric(nrow(permutations))
  for (j in seq_len(nrow(permutations))) {
    null_values[j] <- mean(diag(cross[, permutations[j, ]]))
  }

  if (metric == "Sediment ASV read share") {
    extreme <- sum(null_values >= observed)
    alternative <- "Greater same-site sharing"
  } else {
    extreme <- sum(null_values <= observed)
    alternative <- "Lower same-site distance"
  }
  pair_results[[i]] <- tibble(
    metric = metric,
    null = null,
    pairs = n_pairs,
    observed_mean = observed,
    observed_median = median(same_site),
    offsite_mean = mean(cross[row(cross) != col(cross)]),
    random_assignment_mean = mean(null_values),
    p = (extreme + 1) / (length(null_values) + 1),
    permutations = length(null_values),
    alternative = alternative,
    status = "ok"
  )
  null_rows[[i]] <- tibble(
    metric = metric,
    null = null,
    draw_id = seq_along(null_values),
    seed = pair_design$seed[i],
    value = null_values
  )
  # Per-site values: each porewater profile against its own sediment and
  # against the mean of the other 17 sediment profiles.
  if (null == "All paired sites") {
    pair_sample_rows[[i]] <- pairs %>%
      mutate(
        metric = metric,
        same_site = same_site,
        other_site_mean = (colSums(cross) - same_site) / (n_pairs - 1)
      )
  }
}
pair_tests <- bind_rows(pair_results) %>%
  group_by(null) %>%
  mutate(p_bh_family2 = p.adjust(p, "BH")) %>%
  ungroup()
pair_samples <- bind_rows(pair_sample_rows)
write_csv(pair_tests, file.path(results_dir, "same_site_tests.csv"))
write_csv(bind_rows(null_rows), file.path(results_dir, "same_site_null_draws.csv"))
write_csv(pair_samples, file.path(results_dir, "same_site_sample_comparisons.csv"))

# Paired soil sharing: sediment minus porewater at each of the 18 sites, tested
# by randomly flipping the sign of each site's difference (exchanging the two
# habitats within a site).
sediment_soil_share <- sharing$soil_read_percent[match(pairs$sediment_id, sharing$sample_id)]
porewater_soil_share <- sharing$soil_read_percent[match(pairs$porewater_id, sharing$sample_id)]
soil_difference <- sediment_soil_share - porewater_soil_share
set.seed(base_seed + 200L)
soil_null <- numeric(n_permutations)
for (i in seq_len(n_permutations)) {
  signs <- sample(c(-1, 1), n_pairs, replace = TRUE)
  soil_null[i] <- mean(soil_difference * signs)
}
observed_difference <- mean(soil_difference)
paired_soil_test <- tibble(
  pairs = n_pairs,
  mean_difference_percentage_points = observed_difference,
  median_difference_percentage_points = median(soil_difference),
  p_two_sided = (1 + sum(abs(soil_null) >= abs(observed_difference))) / (1 + n_permutations),
  seed = base_seed + 200L,
  null = "Exchange sediment and porewater sharing within each paired site"
)
write_csv(paired_soil_test, file.path(results_dir, "paired_soil_sharing_test.csv"))

# 6. Stream composition against network position and chemistry ----------------
# Headwater against downstream sites within each stream habitat. PERMANOVA asks
# whether composition shifts between the groups, and PERMDISP asks whether sites
# vary more within one group than the other. Sites are permuted freely, so
# spatial dependence among sites is not controlled.
stream_group_rows <- list()
for (i in seq_len(nrow(stream_group_design))) {
  current <- filter(metadata, habitat == stream_group_design$habitat[i])
  d <- as.dist(unifrac[current$sample_id, current$sample_id])

  set.seed(stream_group_design$permanova_seed[i])
  fit <- adonis2(d ~ network_group, data = current, permutations = n_permutations)
  dispersion <- betadisper(d, current$network_group, type = "median", bias.adjust = TRUE)
  set.seed(stream_group_design$dispersion_seed[i])
  dispersion_test <- permutest(dispersion, permutations = n_permutations)

  stream_group_rows[[i]] <- tibble(
    habitat = stream_group_design$habitat[i],
    metric = distance_name,
    headwater_samples = sum(current$network_group == "Headwater"),
    downstream_samples = sum(current$network_group == "Downstream"),
    r_squared = fit$R2[1],
    f = fit$F[1],
    p = fit$`Pr(>F)`[1],
    headwater_distance_to_median = mean(dispersion$distances[current$network_group == "Headwater"]),
    downstream_distance_to_median = mean(dispersion$distances[current$network_group == "Downstream"]),
    dispersion_f = dispersion_test$tab$F[1],
    dispersion_p = dispersion_test$tab$`Pr(>F)`[1],
    null = "Unrestricted sites; exploratory network association"
  )
}
stream_group_tests <- bind_rows(stream_group_rows) %>%
  mutate(
    p_bh_family2 = p.adjust(p, "BH"),
    dispersion_p_bh_family2 = p.adjust(dispersion_p, "BH")
  )
write_csv(stream_group_tests, file.path(results_dir, "stream_group_tests.csv"))

# Mantel tests (Spearman) of composition against each variable, with sites permuted freely or only within stream order. Samples lacking a
# value, or with a nonpositive value on a log scale, are left out and recorded.
environment_rows <- list()
environment_audit <- list()
for (i in seq_len(nrow(environment_design))) {
  variable <- environment_design$variable[i]
  log_scale <- environment_design$transform[i] == "log10"
  samples <- filter(metadata, habitat == environment_design$habitat[i])
  x <- samples[[variable]]
  usable <- is.finite(x)
  if (log_scale) {
    usable <- usable & x > 0
  }
  environment_audit[[i]] <- tibble(
    sample_id = samples$sample_id,
    habitat = samples$habitat,
    variable = variable,
    included = usable,
    reason = ifelse(usable, "Included", "Missing, nonfinite, or nonpositive for log10")
  )
  current <- samples[usable, ]
  value <- x[usable]
  if (log_scale) {
    value <- log10(value)
  }
  enough_data <- nrow(current) >= 4 && length(unique(value)) >= 2
  d <- as.dist(unifrac[current$sample_id, current$sample_id])

  for (restriction in c("All sites", "Within stream order")) {
    if (!enough_data) {
      environment_rows[[length(environment_rows) + 1]] <- tibble(
        habitat = environment_design$habitat[i], variable = variable,
        restriction = restriction, samples = nrow(current),
        rho = NA_real_, p = NA_real_, status = "Insufficient variable data")
      next
    }
    if (restriction == "Within stream order") {
      control <- how(nperm = n_permutations, blocks = factor(current$site_stream_order))
    } else {
      control <- n_permutations
    }
    set.seed(environment_design$seed[i])
    fit <- mantel(d, dist(value), method = "spearman", permutations = control)
    environment_rows[[length(environment_rows) + 1]] <- tibble(
      habitat = environment_design$habitat[i],
      variable = variable,
      restriction = restriction,
      samples = nrow(current),
      rho = unname(fit$statistic),
      p = fit$signif,
      status = "ok; positive-association Mantel test"
    )
  }
}
# The eight porewater variables form one BH family under each restriction. The
# single sediment test is its own family, so its adjusted P equals its P.
environment_tests <- bind_rows(environment_rows) %>%
  mutate(metric = distance_name) %>%
  group_by(habitat, restriction) %>%
  mutate(p_bh = p.adjust(p, "BH")) %>%
  ungroup()
write_csv(environment_tests, file.path(results_dir, "composition_environment_tests.csv"))
write_csv(bind_rows(environment_audit),
  file.path(results_dir, "composition_environment_inclusion.csv"))

# 7. iCAMP process importance on the 18 paired sites ---------------------------
# iCAMP was run once on all 76 samples (07_icamp.R) and gives the importance of
# each process for every pair of samples. Comparing the habitats on the same
# sites and the same pairs of sites keeps site coverage from differing between
# them. Figure 1 uses pairs within a network group; the supplement adds pairs of
# one headwater and one downstream site. Pairs share sites, so group means are
# descriptive and are not tested.

# iCAMP is too slow to rerun with each figure, so stop if the counts, taxonomy,
# or tree has changed since the completed run. The sample table's labels may
# change; iCAMP used only its sample IDs, which 07_icamp.R checks.
icamp_checks <- read_csv(icamp_checks_path, show_col_types = FALSE) %>%
  filter(basename(input) != "sample_metadata.csv")
stopifnot(all(unname(tools::md5sum(here(icamp_checks$input))) == icamp_checks$md5))

icamp_pairwise <- read_csv(icamp_pairwise_path, show_col_types = FALSE)
icamp_rows <- list()
for (current_habitat in icamp_habitats) {
  site <- filter(metadata, habitat == current_habitat, site_code %in% pairs$site_code)
  habitat_pairs <- filter(icamp_pairwise,
    sample1 %in% site$sample_id, sample2 %in% site$sample_id)
  first <- match(habitat_pairs$sample1, site$sample_id)
  second <- match(habitat_pairs$sample2, site$sample_id)
  icamp_rows[[current_habitat]] <- habitat_pairs %>%
    mutate(
      habitat = habitat_labels[[current_habitat]],
      site_low = pmin(site$site_code[first], site$site_code[second]),
      site_high = pmax(site$site_code[first], site$site_code[second]),
      pair_group = if_else(site$network_group[first] == site$network_group[second],
        as.character(site$network_group[first]), between_groups),
      pair_group = factor(pair_group, levels = c("Headwater", between_groups, "Downstream"))
    ) %>%
    pivot_longer(all_of(names(process_labels)), names_to = "process",
      values_to = "importance") %>%
    select(site_low, site_high, pair_group, habitat, process, importance)
}
icamp_pairs <- bind_rows(icamp_rows) %>%
  pivot_wider(names_from = habitat, values_from = importance) %>%
  mutate(porewater_minus_sediment = Porewater - Sediment)
# The supplementary figure's labels state 11 and 7 sites (55, 77, and 21 pairs);
# a pair missing from one habitat would leave an NA in the contrast.
stopifnot(table(icamp_pairs$pair_group) == c(55, 77, 21) * length(process_labels),
  !anyNA(icamp_pairs))
icamp_summary <- icamp_pairs %>%
  group_by(pair_group, process) %>%
  summarize(
    pairs = n(),
    sediment_mean = mean(Sediment),
    porewater_mean = mean(Porewater),
    mean_difference = mean(porewater_minus_sediment),
    .groups = "drop"
  )
write_csv(icamp_pairs, file.path(icamp_results_dir, "matched_pair_contrasts.csv"))
write_csv(icamp_summary, file.path(icamp_results_dir, "matched_pair_summary.csv"))

# Number of paired sites in each network group, for the axis labels.
icamp_group_sizes <- count(pairs, network_group, name = "sites")

# Means and interquartile ranges across site pairs within each stream group, for
# Figure 1 C-D. The x position is the habitat's number (sediment 1, porewater 2)
# plus the process offset.
icamp_process_data <- icamp_pairs %>%
  filter(pair_group != between_groups) %>%
  pivot_longer(c(Sediment, Porewater), names_to = "habitat", values_to = "importance") %>%
  group_by(network_group = factor(pair_group, levels = group_levels), process, habitat) %>%
  summarize(
    pairs = n(),
    mean_percent = 100 * mean(importance),
    lower_quartile = 100 * quantile(importance, 0.25, names = FALSE),
    upper_quartile = 100 * quantile(importance, 0.75, names = FALSE),
    .groups = "drop"
  ) %>%
  left_join(process_style, by = "process") %>%
  mutate(plot_x = if_else(habitat == "Sediment", 1, 2) + offset)

# Within-group means for the two processes shown by site pair in the supplement,
# one row per habitat. The x position is the network group's number (1 or 2).
icamp_plot_data <- icamp_summary %>%
  filter(process %in% icamp_processes$process, pair_group != between_groups) %>%
  pivot_longer(c(sediment_mean, porewater_mean), names_to = "habitat",
    values_to = "importance") %>%
  mutate(
    habitat = if_else(habitat == "sediment_mean", "sediment", "hyporheic"),
    habitat = factor(habitat, levels = icamp_habitats),
    network_group = factor(pair_group, levels = group_levels),
    plot_x = as.integer(network_group)
  )

# Individual site pairs behind the means. Each site pair gets one random
# horizontal offset, shared by both habitats and both processes.
icamp_within_pairs <- icamp_pairs %>%
  filter(pair_group != between_groups) %>%
  mutate(network_group = factor(pair_group, levels = group_levels))
icamp_pair_positions <- icamp_within_pairs %>%
  distinct(site_low, site_high, network_group) %>%
  arrange(network_group, site_low, site_high)
set.seed(icamp_point_seed)
icamp_pair_positions$plot_x <- as.integer(icamp_pair_positions$network_group) +
  runif(nrow(icamp_pair_positions), -icamp_jitter_width, icamp_jitter_width)
icamp_pair_points <- icamp_within_pairs %>%
  filter(process %in% icamp_processes$process) %>%
  select(site_low, site_high, network_group, process, Sediment, Porewater) %>%
  left_join(icamp_pair_positions, by = c("site_low", "site_high", "network_group")) %>%
  pivot_longer(c(Sediment, Porewater), names_to = "habitat", values_to = "importance") %>%
  mutate(
    habitat = if_else(habitat == "Sediment", "sediment", "hyporheic"),
    habitat = factor(habitat, levels = icamp_habitats)
  )

# 8. Figures -------------------------------------------------------------------
plots <- list()

# Sampling map (supplement): one panel per data layer, so co-located samples
# do not hide each other. Circled points mark sediment sites with both a
# microbial and a molecular profile.
geometry <- read_csv(centerline_path, skip = 1,
  col_names = c("x", "y", "elevation", "outlet_distance", "upstream_area", "order", "segment"),
  col_types = cols(.default = col_double())) %>%
  group_by(segment) %>%
  filter(row_number() %% centerline_stride == 1 | row_number() == n()) %>%
  ungroup()
# Soil positions were recorded in degrees; the map uses UTM zone 10N (NAD83).
# Two soils have no usable position.
mapped_soils <- filter(metadata, habitat == "soil", !is.na(soil_latitude))
soil_utm <- mapped_soils %>%
  st_as_sf(coords = c("soil_longitude", "soil_latitude"), crs = 4326) %>%
  st_transform(26910) %>%
  st_coordinates()
molecular_sites <- read_csv(molecular_sites_path,
  col_types = cols(site_code = col_character())) %>%
  select(site_code, site_utm_x_m, site_utm_y_m)
sediment_site_codes <- metadata$site_code[metadata$habitat == "sediment"]

stream_points <- metadata %>%
  filter(habitat != "soil") %>%
  transmute(
    sample_id,
    site_code,
    layer = recode(as.character(habitat),
      sediment = "Sediment microbes (34)", hyporheic = "Porewater microbes (27)"),
    x = site_utm_x_m,
    y = site_utm_y_m,
    molecular_pair = habitat == "sediment" & site_code %in% molecular_sites$site_code
  )
soil_points <- tibble(
  sample_id = mapped_soils$sample_id,
  site_code = mapped_soils$site_code,
  layer = "Soil microbes (13 mapped / 15)",
  x = soil_utm[, "X"],
  y = soil_utm[, "Y"],
  molecular_pair = FALSE
)
# The panel label above states 13 mapped soils.
stopifnot(nrow(soil_points) == 13)
molecular_points <- molecular_sites %>%
  transmute(sample_id = NA_character_, site_code,
    layer = "Sediment molecular profiles (44)", x = site_utm_x_m, y = site_utm_y_m,
    molecular_pair = site_code %in% sediment_site_codes)
map_points <- bind_rows(stream_points, soil_points, molecular_points)
# The layer names state their sample counts (13 + 27 + 34 + 44 = 118).
stopifnot(nrow(map_points) == 118)
map_layers <- c("Soil microbes (13 mapped / 15)", "Porewater microbes (27)",
  "Sediment microbes (34)", "Sediment molecular profiles (44)")
map_points$layer <- factor(map_points$layer, levels = map_layers)
map_tags <- tibble(layer = factor(map_layers, levels = map_layers), tag = LETTERS[1:4])
map_x <- c(geometry$x, map_points$x) / 1000
map_y <- c(geometry$y, map_points$y) / 1000

plots$sampling_map <- ggplot(geometry, aes(x / 1000, y / 1000, group = segment)) +
  geom_path(color = "gray75", linewidth = 0.3) +
  geom_point(data = map_points, aes(x / 1000, y / 1000, color = layer),
    inherit.aes = FALSE, size = figure_point_size) +
  geom_point(data = filter(map_points, molecular_pair), aes(x / 1000, y / 1000),
    inherit.aes = FALSE, shape = 1, size = 1.5 * figure_point_size,
    color = "black", stroke = 0.4) +
  facet_wrap(~layer, ncol = 2, drop = FALSE) +
  coord_equal() +
  scale_color_manual(values = c("#D55E00", "#0072B2", "#009E73", "#CC79A7")) +
  labs(x = "Easting (km, UTM zone 10N)", y = "Northing (km)") +
  plot_theme +
  theme(legend.position = "none") +
  fixed_equal_panels(map_x, map_y, width = figure_large_panel_width, n_col = 2, n_row = 2) +
  geom_text(data = map_tags, aes(x = -Inf, y = Inf, label = tag), inherit.aes = FALSE,
    hjust = -0.5, vjust = 1.3, fontface = "bold", size = figure_tag_size / .pt)

# Diversity of each order by habitat. Figure 1A uses q = 1; q = 0 and q = 2
# are supplementary.
for (order in c("q0", "q1", "q2")) {
  plots[[paste0("diversity_", order)]] <- ggplot(sample_summary,
      aes(habitat, .data[[order]], color = habitat)) +
    geom_boxplot(outlier.shape = NA, color = "gray40") +
    geom_point(aes(shape = habitat),
      position = position_jitter(width = 0.12, seed = base_seed),
      size = figure_point_size, alpha = point_alpha) +
    scale_shape_manual(values = habitat_shapes, labels = habitat_labels) +
    scale_color_manual(values = habitat_colors) +
    scale_x_discrete(labels = habitat_labels) +
    labs(x = NULL, y = diversity_labels[[order]]) +
    plot_theme +
    theme(legend.position = "none") +
    fixed_panels()
}

# Weighted UniFrac PCoA (Figure 1B). Each habitat is named beside its cluster
# instead of in a legend: porewater above its points, sediment to the upper
# left, and soil to the left.
unifrac_labels <- weighted_scores %>%
  group_by(habitat) %>%
  summarize(
    left = min(pcoa1),
    center_x = mean(pcoa1),
    top = max(pcoa2),
    center_y = mean(pcoa2),
    .groups = "drop"
  ) %>%
  mutate(
    label = habitat_labels[as.character(habitat)],
    x = if_else(habitat == "hyporheic", center_x, left),
    y = if_else(habitat == "soil", center_y, top),
    hjust = if_else(habitat == "hyporheic", 0.5, 1.15),
    vjust = case_when(habitat == "hyporheic" ~ -0.6, habitat == "sediment" ~ 1, TRUE ~ 0.5)
  )
plots$weighted_unifrac <- ggplot(weighted_scores,
    aes(pcoa1, pcoa2, color = habitat, shape = habitat)) +
  geom_point(size = figure_point_size, alpha = point_alpha) +
  geom_text(data = unifrac_labels,
    aes(x, y, label = label, hjust = hjust, vjust = vjust),
    inherit.aes = FALSE, color = habitat_colors[as.character(unifrac_labels$habitat)],
    size = figure_text_size / .pt) +
  coord_equal(clip = "off") +
  scale_color_manual(values = habitat_colors, labels = habitat_labels) +
  scale_shape_manual(values = habitat_shapes, labels = habitat_labels) +
  labs(
    x = sprintf("PCoA1 (%.1f%%)", weighted_percent[1]),
    y = sprintf("PCoA2 (%.1f%%)", weighted_percent[2])
  ) +
  plot_theme +
  theme(legend.position = "none") +
  fixed_equal_panels(weighted_scores$pcoa1, weighted_scores$pcoa2,
    width = figure_large_panel_width)

# Soil sharing against drainage area (supplement). A line is drawn only for a
# segment-mean slope that passes the adjusted threshold.
sharing_y_labels <- c(
  soil_read_percent = "Reads shared with\nsoil inventory (%)",
  soil_asv_percent = "ASVs shared with\nsoil inventory (%)"
)
for (metric in names(sharing_y_labels)) {
  plot <- ggplot(sharing, aes(site_drainage_area_ha, .data[[metric]], color = habitat)) +
    geom_point(size = figure_point_size, alpha = point_alpha) +
    scale_x_log10(labels = scales::label_log()) +
    scale_color_manual(values = habitat_colors, labels = habitat_labels) +
    facet_wrap(~habitat, nrow = 1, labeller = as_labeller(habitat_labels)) +
    labs(x = "Drainage area (ha)", y = sharing_y_labels[[metric]], color = "Habitat") +
    plot_theme +
    theme(legend.position = "none") +
    fixed_panels(n_col = n_distinct(sharing$habitat))
  significant <- filter(slopes, .data$metric == .env$metric, p_bh_family4 <= alpha)
  if (nrow(significant) > 0) {
    plot <- plot + geom_abline(data = significant,
      aes(intercept = intercept, slope = slope, color = habitat), inherit.aes = FALSE)
  }
  plots[[metric]] <- plot
}

# Same-site against other-site resemblance (supplement), one line per site.
comparison_labels <- c(same_site = "Same site", other_site_mean = "Other sites\n(mean)")
comparison_data <- pair_samples %>%
  pivot_longer(c(same_site, other_site_mean), names_to = "comparison", values_to = "value") %>%
  mutate(comparison = factor(comparison, levels = names(comparison_labels)))
distance_data <- filter(comparison_data, metric == distance_name)
read_data <- filter(comparison_data, metric == "Sediment ASV read share")
plots$same_site_distances <- ggplot(distance_data, aes(comparison, value, group = site_code)) +
  geom_line(color = "gray70") +
  geom_point(size = figure_point_size, alpha = point_alpha, color = "#0072B2") +
  scale_x_discrete(labels = comparison_labels) +
  labs(x = NULL, y = "Sediment-porewater\nweighted UniFrac") +
  plot_theme +
  fixed_panels()
plots$same_site_read_sharing <- ggplot(read_data, aes(comparison, value, group = site_code)) +
  geom_line(color = "gray70") +
  geom_point(size = figure_point_size, alpha = point_alpha, color = "#0072B2") +
  scale_x_discrete(labels = comparison_labels) +
  labs(x = NULL, y = "Porewater reads\ndetected in sediment (%)") +
  plot_theme +
  fixed_panels()

supplement_panels <- c("sampling_map", "diversity_q0", "diversity_q1",
  "diversity_q2", "soil_read_percent", "soil_asv_percent", "same_site_distances",
  "same_site_read_sharing")
for (panel in supplement_panels) {
  save_figure(plots[[panel]], file.path(figures_dir, paste0(figure_prefix, panel, ".pdf")))
}
save_figure(plots$diversity_q1, file.path(figures_dir, "2016_manuscript_alpha_diversity.pdf"))
save_figure(plots$weighted_unifrac,
  file.path(figures_dir, "2016_manuscript_weighted_unifrac.pdf"))

# iCAMP process importance by habitat (Figure 1 C-D), one panel per stream group.
# Points are means across site pairs, vertical bars are interquartile ranges, and
# each line joins the sediment and porewater means of one process. A thin line
# leads from each porewater mean to the name of its process.
for (group in group_levels) {
  profile <- filter(icamp_process_data, network_group == group)
  profile_labels <- profile %>%
    filter(habitat == "Porewater") %>%
    inner_join(filter(process_label_heights, network_group == group), by = "process")
  group_title <- sprintf("%s (%d sites, %d pairs)", group,
    icamp_group_sizes$sites[icamp_group_sizes$network_group == group], profile$pairs[1])
  panel_name <- paste0("icamp_", tolower(group))

  plots[[panel_name]] <- ggplot(profile,
      aes(plot_x, mean_percent, color = process, fill = process, shape = process,
        group = process)) +
    geom_segment(data = profile_labels,
      aes(x = plot_x + 0.06, xend = process_label_x - 0.03, yend = label_y),
      linewidth = 0.25) +
    geom_linerange(aes(ymin = lower_quartile, ymax = upper_quartile), linewidth = 0.35) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.5 * figure_point_size) +
    geom_text(data = profile_labels,
      aes(x = process_label_x, y = label_y, label = process_labels[process]),
      inherit.aes = FALSE, hjust = 0, size = figure_label_size) +
    scale_color_manual(values = process_colors) +
    scale_fill_manual(values = process_colors) +
    scale_shape_manual(values = process_shapes) +
    scale_x_continuous(breaks = 1:2, labels = c("Sediment", "Porewater"),
      limits = c(0.75, 4.05), expand = expansion(0)) +
    scale_y_continuous(limits = c(-2, icamp_axis_max), breaks = seq(0, icamp_axis_max, 20),
      expand = expansion(mult = c(0.02, 0.04))) +
    facet_wrap(~network_group, labeller = as_labeller(setNames(group_title, group))) +
    labs(x = NULL, y = "Pairwise importance (%)") +
    plot_theme +
    theme(legend.position = "none") +
    fixed_panels(figure_large_panel_width, figure_large_panel_height)
  save_figure(plots[[panel_name]],
    file.path(figures_dir, paste0("2016_manuscript_", panel_name, ".pdf")))
}

# The site pairs behind two of the processes, by network group (supplement).
# Large points and lines are group means; small points are site pairs.
# Each line is named above it, midway between the two groups where no pair
# points fall, clearing the higher of the two means.
icamp_x_labels <- paste0(group_levels, "\n(n = ", icamp_group_sizes$sites, ")")
icamp_label_x <- 1.5
icamp_label_offset <- 4
icamp_facet_labels <- as_labeller(setNames(icamp_processes$label, icamp_processes$process))
for (i in seq_len(nrow(icamp_processes))) {
  process_name <- icamp_processes$process[i]
  panel_name <- icamp_processes$panel[i]
  means <- filter(icamp_plot_data, process == process_name)
  pair_points <- filter(icamp_pair_points, process == process_name)
  line_labels <- means %>%
    group_by(habitat) %>%
    summarize(y = 100 * max(importance) + icamp_label_offset, .groups = "drop") %>%
    mutate(x = icamp_label_x, label = habitat_labels[as.character(habitat)])

  plots[[panel_name]] <- ggplot(means,
      aes(plot_x, 100 * importance, color = habitat, shape = habitat, group = habitat)) +
    geom_point(data = pair_points, size = figure_small_point_size,
      alpha = icamp_pair_point_alpha, show.legend = FALSE) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.5 * figure_point_size) +
    geom_text(data = line_labels, aes(x, y, label = label, color = habitat),
      inherit.aes = FALSE, size = figure_text_size / .pt, show.legend = FALSE) +
    scale_color_manual(values = habitat_colors[icamp_habitats],
      labels = habitat_labels[icamp_habitats], name = "Habitat") +
    scale_shape_manual(values = habitat_shapes[icamp_habitats],
      labels = habitat_labels[icamp_habitats], name = "Habitat") +
    scale_x_continuous(breaks = seq_along(group_levels), limits = c(0.5, 2.5),
      labels = icamp_x_labels) +
    scale_y_continuous(limits = c(0, icamp_axis_max), breaks = seq(0, icamp_axis_max, 20),
      expand = expansion(mult = c(0.02, 0.04))) +
    facet_wrap(~process, labeller = icamp_facet_labels) +
    labs(x = NULL, y = "Pairwise importance (%)") +
    plot_theme +
    theme(legend.position = "none") +
    fixed_panels(figure_large_panel_width, figure_large_panel_height)
  save_figure(plots[[panel_name]],
    file.path(icamp_figures_dir, paste0("2016_", panel_name, ".pdf")))
}

# All five processes on the same sites, with the pairs between network groups
# (supplement). Habitat colors and markers match Figure 1.
matched_plot_data <- icamp_summary %>%
  pivot_longer(c(sediment_mean, porewater_mean), names_to = "habitat",
    values_to = "importance") %>%
  mutate(habitat = if_else(habitat == "sediment_mean", "Sediment", "Porewater"))
matched_group_labels <- c("Headwater\n11 sites\n55 pairs",
  "Between\ngroups\n77 pairs", "Downstream\n7 sites\n21 pairs")
matched_panels <- list()
for (i in seq_along(process_labels)) {
  panel <- filter(matched_plot_data, process == names(process_labels)[i])
  matched_plot <- ggplot(panel,
    aes(pair_group, 100 * importance, color = habitat, group = habitat)) +
    geom_line(linewidth = 0.6) +
    geom_point(aes(shape = habitat), size = 1.5 * figure_point_size) +
    scale_color_manual(values = c(Sediment = habitat_colors[["sediment"]], Porewater = habitat_colors[["hyporheic"]]),
      name = NULL) +
    scale_shape_manual(values = c(Sediment = 16, Porewater = 15), name = NULL) +
    scale_x_discrete(labels = matched_group_labels) +
    scale_y_continuous(limits = c(0, NA),
      expand = expansion(mult = c(0.03, 0.06))) +
    facet_wrap(~process, labeller = as_labeller(process_labels)) +
    labs(x = NULL, y = "Mean pairwise\nimportance (%)") +
    plot_theme +
    fixed_panels()
  matched_panels[[i]] <- matched_plot
}
matched_set <- wrap_plots(matched_panels, ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
save_figure(matched_set,
  file.path(icamp_figures_dir, "2016_reviewed_pool_icamp_matched_habitats.pdf"))

# Figure 1: diversity and composition on the top row, iCAMP processes below.
# The diversity panel takes the ordination's height so the two align. The
# layout is flat so the canvas can be measured around the fixed panels.
unifrac_height <- figure_large_panel_width * diff(range(weighted_scores$pcoa2)) /
  diff(range(weighted_scores$pcoa1))
figure_1 <- wrap_plots(
  A = plots$diversity_q1 + fixed_panels(figure_large_panel_width, unifrac_height),
  B = plots$weighted_unifrac,
  C = plots$icamp_headwater,
  D = plots$icamp_downstream,
  design = "AB\nCD"
) +
  plot_annotation(tag_levels = "A")
save_figure(figure_1, file.path(manuscript_dir, "fig1_habitat_diversity_assembly.pdf"))

# 9. Save session information ---------------------------------------------------
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(results_dir, "session_info.txt"))
print(habitat_tests)
print(pair_tests)
print(environment_tests)
message("Figure 1 complete: 76 samples and 18 sediment-porewater pairs.")
