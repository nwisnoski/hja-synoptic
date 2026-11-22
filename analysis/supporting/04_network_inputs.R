# Audit the data available for sediment ASV-molecular bipartite networks.
# This script does not infer edges, fit modules, or run network null models.
library(here)
library(readr)
library(dplyr)
library(tidyr)

# 1. Settings ------------------------------------------------------------------
results_dir <- here("results", "fticr_2016", "bipartite_feasibility")
metadata_path <- here("data", "derived", "microbial_diversity_2016",
  "sample_metadata.csv")
counts_path <- here("data", "derived", "microbial_diversity_2016",
  "asv_counts_10k.csv")
molecular_path <- here("data", "derived", "fticr_2016",
  "sediment_44_presence_absence.csv")
# Each threshold keeps features present at, and absent from, at least that
# many sites.
prevalence_design <- tibble(
  minimum_present_and_absent = c(5L, 7L, 10L, 11L),
  asvs = NA_integer_,
  molecular_features = NA_integer_,
  candidate_pairs = NA_integer_,
  distinct_asv_patterns = NA_integer_,
  distinct_molecular_patterns = NA_integer_
)

# 2. Record which sediment sites have both data types ---------------------------
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
metadata <- read_csv(metadata_path,
  col_types = cols(site_code = col_character())) %>%
  filter(included_10k, habitat == "sediment") %>%
  select(sample_id, site_code, site_stream_order, site_segment_number,
    site_drainage_area_ha, site_utm_x_m, site_utm_y_m)
molecular <- read_csv(molecular_path,
  col_types = cols(site_code = col_character()))

microbial_sites <- transmute(metadata, site_code, sample_id, sediment_10k = TRUE)
molecular_sites <- transmute(molecular, site_code, molecular_profile = TRUE)
inclusion <- full_join(microbial_sites, molecular_sites, by = "site_code") %>%
  mutate(
    sediment_10k = replace_na(sediment_10k, FALSE),
    molecular_profile = replace_na(molecular_profile, FALSE),
    included = sediment_10k & molecular_profile,
    reason = case_when(
      included ~ "paired sediment observations",
      !molecular_profile ~ "no molecular profile",
      !sediment_10k ~ "no sediment sample retained at 10K"
    )
  )
write_csv(inclusion, file.path(results_dir, "site_inclusion_audit.csv"))
site <- metadata %>%
  filter(site_code %in% molecular$site_code) %>%
  arrange(site_code)

# 3. Audit incidence rather than interpret millions of candidate edges -----------
count_table <- read_csv(counts_path, show_col_types = FALSE)
counts <- t(as.matrix(count_table[, site$sample_id]))
colnames(counts) <- count_table$asv_id
rownames(counts) <- site$site_code
pa <- as.matrix(molecular[match(site$site_code, molecular$site_code), -1])
rownames(pa) <- site$site_code

asv_prevalence <- colSums(counts > 0)
molecular_prevalence <- colSums(pa)
prevalence <- bind_rows(
  tibble(node_type = "ASV", feature_id = colnames(counts),
    present = asv_prevalence),
  tibble(node_type = "Molecular feature", feature_id = colnames(pa),
    present = molecular_prevalence)
) %>%
  mutate(
    absent = nrow(site) - present,
    prevalence_fraction = present / nrow(site)
  )
write_csv(prevalence, file.path(results_dir, "feature_prevalence.csv"))

site <- site %>%
  mutate(
    asv_richness = rowSums(counts > 0),
    detected_molecular_features = rowSums(pa)
  )
write_csv(site, file.path(results_dir, "matched_site_manifest.csv"))
write_csv(count(site, site_stream_order, name = "sites"),
  file.path(results_dir, "stream_order_counts.csv"))
write_csv(count(site, site_segment_number, name = "sites"),
  file.path(results_dir, "segment_counts.csv"))

detected_asvs <- sum(asv_prevalence > 0)
detected_molecules <- sum(molecular_prevalence > 0)
summary <- tibble(
  paired_sites = nrow(site),
  distinct_segments = n_distinct(site$site_segment_number),
  detected_asvs = detected_asvs,
  detected_molecular_features = detected_molecules,
  all_detected_candidate_pairs = detected_asvs * detected_molecules,
  minimum_molecular_detections = min(rowSums(pa)),
  maximum_molecular_detections = max(rowSums(pa)),
  richness_spearman_rho = cor(site$asv_richness,
    site$detected_molecular_features, method = "spearman")
)
write_csv(summary, file.path(results_dir, "data_summary.csv"))

# These thresholds describe feasibility for a binary-binary network.
# They are not a fitted-model grid or a selected final analysis threshold.
for (run in seq_len(nrow(prevalence_design))) {
  minimum <- prevalence_design$minimum_present_and_absent[run]
  maximum <- nrow(site) - minimum
  keep_asv <- asv_prevalence >= minimum & asv_prevalence <= maximum
  keep_molecular <- molecular_prevalence >= minimum &
    molecular_prevalence <= maximum
  prevalence_design$asvs[run] <- sum(keep_asv)
  prevalence_design$molecular_features[run] <- sum(keep_molecular)
  prevalence_design$candidate_pairs[run] <- sum(keep_asv) * sum(keep_molecular)
  # Identical detection patterns cannot support distinct incidence-based links.
  asv_patterns <- unique(t(counts[, keep_asv] > 0))
  molecular_patterns <- unique(t(pa[, keep_molecular]))
  prevalence_design$distinct_asv_patterns[run] <- nrow(asv_patterns)
  prevalence_design$distinct_molecular_patterns[run] <- nrow(molecular_patterns)
}
write_csv(prevalence_design,
  file.path(results_dir, "prevalence_feasibility.csv"))

# 4. Record the software --------------------------------------------------------
writeLines(trimws(capture.output(sessionInfo()), which = "right"),
  file.path(results_dir, "session_info.txt"))
print(summary)
print(prevalence_design)
