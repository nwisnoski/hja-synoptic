# Describe the identities and catchment distribution of a completed stable group.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings and plotting theme ------------------------------------------------
core_id <- 2L
target_depth <- 10000L
label_seed <- 20261044L
expected_asvs <- 38L
expected_asv_patterns <- 37L
expected_molecules <- 8L
results_dir <- here("results", "fticr_2016", "stable_group_distribution")
figures_dir <- here("figures", "supplement", "networks")
network_dir <- here("results", "fticr_2016", "bipartite_networks")
figure_prefix <- "2016_sediment_stable_group"
# Text sizes, panel sizes, and the exporter come from figure_style.R. The
# labeled maps use the wider map of Figure 4 so site labels stay legible.
plot_theme <- figure_theme
map_width <- 4.2

# 2. Retain the existing identities; do not infer a new group --------------------
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
metadata_path <- here("data", "derived", "microbial_diversity_2016",
  "sample_metadata.csv")
counts_path <- here("data", "derived", "microbial_diversity_2016",
  "asv_counts_10k.csv")
molecular_path <- here("data", "derived", "fticr_2016",
  "sediment_44_presence_absence.csv")
network_audit_path <- here("results", "fticr_2016", "network_dispersion",
  "site_network_position_audit.csv")
centerline_path <- here("data", "StreamCenterline.csv")

asvs <- read_csv(file.path(network_dir, "stable_core_asv_taxonomy.csv"),
  show_col_types = FALSE) %>%
  filter(core == core_id)
molecules <- read_csv(file.path(network_dir,
  "stable_core_molecular_properties.csv"), show_col_types = FALSE) %>%
  filter(core == core_id)
metadata <- read_csv(metadata_path,
  col_types = cols(site_code = col_character())) %>%
  filter(included_10k, habitat == "sediment")
counts <- read_csv(counts_path, show_col_types = FALSE)
molecular <- read_csv(molecular_path,
  col_types = cols(site_code = col_character()))
# The map legends and file names state these group sizes.
stopifnot(nrow(asvs) == expected_asvs,
  n_distinct(asvs$pattern_id) == expected_asv_patterns,
  nrow(molecules) == expected_molecules)

core_counts <- as.matrix(counts[match(asvs$feature_id, counts$asv_id),
  metadata$sample_id])
rownames(core_counts) <- asvs$feature_id
representatives <- distinct(asvs, pattern_id, .keep_all = TRUE)
core_pattern_counts <- core_counts[representatives$feature_id, , drop = FALSE]
asvs <- asvs %>%
  mutate(
    detected_sediment_sites_34 = rowSums(core_counts > 0),
    reads_sediment_sites_34 = rowSums(core_counts),
    fraction_core_reads_34 = reads_sediment_sites_34 / sum(core_counts)
  )
write_csv(asvs, file.path(results_dir, "core_asv_identities.csv"))
write_csv(count(asvs, Phylum, name = "asvs", sort = TRUE),
  file.path(results_dir, "core_phylum_summary.csv"))
write_csv(count(asvs, Genus, name = "asvs", sort = TRUE),
  file.path(results_dir, "core_genus_summary.csv"))

# Formulas are the workbook assignments, not identified structures. Keep its
# Candidates field rather than treating every assignment as unique.
element_columns <- c(C = "carbon_count", H = "hydrogen_count",
  N = "nitrogen_count", O = "oxygen_count", P = "phosphorus_count",
  S = "sulfur_count", Na = "sodium_count")
molecules$formula <- ""
for (element in names(element_columns)) {
  number <- molecules[[element_columns[[element]]]]
  # Write C1 as C and leave out elements with a count of zero.
  term <- ifelse(number == 1, element, paste0(element, number))
  term[number == 0] <- ""
  molecules$formula <- paste0(molecules$formula, term)
}
molecules <- molecules %>%
  mutate(
    broad_signature = recode(molecular_class_source,
      Protein = "Protein-like",
      Lipid = "Lipid-like",
      ConHC = "Condensed-hydrocarbon-like"),
    multiple_formula_candidates = candidate_count > 1
  )
write_csv(molecules, file.path(results_dir, "core_molecular_identities.csv"))

# 3. Describe all available sites, keeping unmeasured profiles as missing ------
asv_site <- metadata %>%
  transmute(
    site_code,
    sample_id,
    core_asvs_detected = colSums(core_counts > 0),
    core_asv_reads = colSums(core_counts),
    core_asv_read_percent = 100 * core_asv_reads / target_depth
  )
# Report patterns only on the inference sites. For the microbial-only site,
# report original ASV detections and reads without extrapolating equivalence.
pattern_site <- tibble(
  site_code = metadata$site_code,
  core_asv_patterns_detected = colSums(core_pattern_counts > 0)
)
not_inference_site <- !pattern_site$site_code %in% molecular$site_code
pattern_site$core_asv_patterns_detected[not_inference_site] <- NA
asv_site <- left_join(asv_site, pattern_site, by = "site_code")

mol_incidence <- as.matrix(molecular[molecules$feature_id])
molecular_site <- molecular %>%
  transmute(site_code, core_molecules_detected = rowSums(mol_incidence))

# Network position of the 44 molecular sites, plus the microbial-only site.
network <- read_csv(network_audit_path,
  col_types = cols(site_code = col_character())) %>%
  select(site_code, network_group, site_stream_order, site_segment_number,
    site_utm_x_m, site_utm_y_m, site_drainage_area_ha)
extra <- metadata %>%
  anti_join(network, by = "site_code") %>%
  select(site_code, site_stream_order, site_segment_number, site_utm_x_m,
    site_utm_y_m, site_drainage_area_ha) %>%
  mutate(network_group = case_when(
    site_stream_order <= 2 ~ "Headwater",
    site_stream_order <= 4 ~ "Intermediate",
    site_stream_order == 5 ~ "Mainstem"
  ))
network <- bind_rows(network, extra)

# Match each site to the nearest centerline vertex on its own segment.
geometry <- read_csv(centerline_path, skip = 1,
  col_names = c("x", "y", "elevation", "outlet_distance", "upstream_area",
    "order", "segment"),
  col_types = cols(.default = col_double()))
network$centerline_match_error_m <- NA_real_
network$basin_outlet_stream_distance_m <- NA_real_
network$centerline_stream_order <- NA_real_
for (i in seq_len(nrow(network))) {
  current <- filter(geometry, segment == network$site_segment_number[i])
  distance <- sqrt((current$x - network$site_utm_x_m[i])^2 +
    (current$y - network$site_utm_y_m[i])^2)
  closest <- which.min(distance)
  network$centerline_match_error_m[i] <- distance[closest]
  network$basin_outlet_stream_distance_m[i] <- current$outlet_distance[closest]
  network$centerline_stream_order[i] <- current$order[closest]
}
# A site far from its segment's centerline has the wrong segment number or
# coordinates, and its outlet distance would be wrong.
stopifnot(all(network$centerline_match_error_m < 1))
write_csv(network, file.path(results_dir, "site_network_audit.csv"))

site <- full_join(asv_site, molecular_site, by = "site_code") %>%
  left_join(network, by = "site_code") %>%
  mutate(
    microbial_profile_available = !is.na(core_asvs_detected),
    molecular_profile_available = !is.na(core_molecules_detected),
    inference_site = microbial_profile_available & molecular_profile_available,
    core_asv_fraction = core_asvs_detected / expected_asvs,
    core_asv_pattern_fraction = core_asv_patterns_detected / expected_asv_patterns,
    core_molecular_fraction = core_molecules_detected / expected_molecules,
    network_group = factor(network_group,
      levels = c("Headwater", "Intermediate", "Mainstem"))
  )
# The comments and summaries refer to 34 microbial, 44 molecular, and 33
# paired sites.
stopifnot(sum(site$microbial_profile_available) == 34,
  sum(site$molecular_profile_available) == 44,
  sum(site$inference_site) == 33)
write_csv(site, file.path(results_dir, "core_site_profiles.csv"))

summary <- site %>%
  group_by(network_group) %>%
  summarize(
    microbial_sites = sum(microbial_profile_available),
    molecular_sites = sum(molecular_profile_available),
    paired_sites = sum(inference_site),
    median_asvs_detected = median(core_asvs_detected, na.rm = TRUE),
    median_asv_read_percent = median(core_asv_read_percent, na.rm = TRUE),
    median_molecules_detected = median(core_molecules_detected, na.rm = TRUE),
    paired_median_asvs_detected = median(core_asvs_detected[inference_site]),
    paired_median_asv_read_percent =
      median(core_asv_read_percent[inference_site]),
    paired_median_molecules_detected =
      median(core_molecules_detected[inference_site]),
    .groups = "drop"
  )
write_csv(summary, file.path(results_dir, "core_network_group_summary.csv"))

# Long tables of every detection, one row per feature and site.
sample_sites <- select(metadata, sample_id, site_code)
asv_long <- as.data.frame(t(core_counts)) %>%
  mutate(sample_id = rownames(.)) %>%
  pivot_longer(-sample_id, names_to = "feature_id", values_to = "reads") %>%
  left_join(sample_sites, by = "sample_id") %>%
  mutate(detected = reads > 0)
write_csv(asv_long, file.path(results_dir, "core_asv_site_detections.csv"))
molecular_long <- molecular %>%
  select(site_code, all_of(molecules$feature_id)) %>%
  pivot_longer(-site_code, names_to = "feature_id", values_to = "detected")
write_csv(molecular_long,
  file.path(results_dir, "core_molecular_site_detections.csv"))

# 4. Map the microbial and molecular components separately ----------------------
# Use original ASV fractions on all 34 microbial sites. This avoids imputing a
# paired-site occurrence-pattern equivalence at the unmatched site 43.
map_lines <- geometry %>%
  group_by(segment) %>%
  filter(row_number() %% 10 == 1 | row_number() == n()) %>%
  ungroup()
components <- tribble(
  ~component, ~fraction_column, ~legend, ~suffix,
  "ASVs", "core_asv_fraction", "Fraction of 38 ASVs detected", "asv_map",
  "Molecular features", "core_molecular_fraction",
  "Fraction of 8 molecular features detected", "molecular_map"
)
maps <- list()
for (k in seq_len(nrow(components))) {
  current <- mutate(site, detected_fraction = .data[[components$fraction_column[k]]])
  measured <- filter(current, !is.na(detected_fraction))
  unmeasured <- filter(current, is.na(detected_fraction))
  map <- ggplot(map_lines, aes(x, y, group = segment)) +
    geom_path(color = "#C0C0C0", linewidth = 0.35) +
    geom_point(data = measured,
      aes(site_utm_x_m, site_utm_y_m, fill = detected_fraction),
      inherit.aes = FALSE, shape = 21, size = 1.5 * figure_point_size,
      color = "black", stroke = 0.4) +
    geom_point(data = unmeasured,
      aes(site_utm_x_m, site_utm_y_m, shape = "Profile unavailable"),
      inherit.aes = FALSE, color = "#666666", size = figure_point_size) +
    geom_text_repel(data = current,
      aes(site_utm_x_m, site_utm_y_m, label = site_code),
      inherit.aes = FALSE, seed = label_seed, size = figure_label_size,
      max.overlaps = Inf, box.padding = 0.3, point.padding = 0.25,
      min.segment.length = 0, segment.color = "#999999", segment.size = 0.2) +
    scale_fill_viridis_c(option = "C", direction = -1, limits = c(0, 1),
      breaks = c(0, 0.5, 1), labels = c("0%", "50%", "100%"),
      name = components$legend[k]) +
    scale_shape_manual(values = c("Profile unavailable" = 4), name = NULL) +
    coord_equal() +
    utm_km_scales +
    plot_theme +
    fixed_equal_panels(c(map_lines$x, current$site_utm_x_m),
      c(map_lines$y, current$site_utm_y_m), width = map_width)
  maps[[components$component[k]]] <- map
  save_figure(map, file.path(figures_dir,
    paste0(figure_prefix, "_", components$suffix[k], ".pdf")))
}
combined <- maps[["ASVs"]] + maps[["Molecular features"]] +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "A")
save_figure(combined,
  file.path(figures_dir, paste0(figure_prefix, "_catchment_maps.pdf")))

# 5. Record the scope -----------------------------------------------------------
scope <- tibble(
  core = core_id,
  original_asvs = expected_asvs,
  paired_asv_patterns = expected_asv_patterns,
  molecular_features = expected_molecules,
  microbial_sites = sum(site$microbial_profile_available),
  molecular_sites = sum(site$molecular_profile_available),
  paired_sites = sum(site$inference_site),
  inferential_tests_run = FALSE,
  label_seed = label_seed
)
write_csv(scope, file.path(results_dir, "settings.csv"))
writeLines(trimws(capture.output(sessionInfo()), which = "right"),
  file.path(results_dir, "session_info.txt"))
print(summary, width = Inf)
inference_sites <- site %>%
  filter(inference_site) %>%
  arrange(desc(core_asv_read_percent)) %>%
  select(site_code, network_group, core_asvs_detected, core_asv_read_percent,
    core_molecules_detected)
print(inference_sites, n = 33)
