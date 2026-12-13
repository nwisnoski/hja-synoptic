# Describe the soil-porewater-sediment cohort: every library that reached the
# 10,000-read threshold in 04_microbial_tables.R. Planktonic libraries and the
# four suspect porewater libraries were excluded before DADA2
# (analysis/preparation/01_sample_manifest.R records why), so no sample is
# removed here. This script assigns every stream site to a network group, labels
# the samples, and audits the sediment-porewater pairs, including pairs lost to
# exclusion or depth.
library(here)
library(readr)
library(dplyr)

# 1. Settings ------------------------------------------------------------------
target_depth <- 10000L
# Two network groups split the sites about evenly: stream orders 1-2 and 3-5.
headwater_orders <- 1:2
downstream_orders <- 3:5
input_dir <- here("data", "derived", "microbial_diversity_2016")
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
site_path <- here("data", "derived", "analysis_inputs", "environment",
  "aquatic_site_environment.csv")
output_dir <- here("data", "derived", "soil_porewater_sediment_2016")

# 2. Read the libraries --------------------------------------------------------
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
libraries <- read_csv(file.path(input_dir, "sample_metadata.csv"),
  col_types = cols(site_code = col_character()))
counts <- read_csv(file.path(input_dir, "asv_counts_10k.csv"), show_col_types = FALSE)
manifest <- read_csv(manifest_path, col_types = cols(site_code = col_character()))

# Every read percentage downstream assumes each sample has exactly 10,000 reads.
stopifnot(all(colSums(counts[, -1]) == target_depth))

# 3. Assign each stream site to a network group --------------------------------
# This is the only place the groups are defined. The table covers every sampled
# stream site, including those with a molecular profile and no microbial sample.
stream_groups <- read_csv(site_path, col_types = cols(site_code = col_character())) %>%
  transmute(
    site_code,
    site_stream_order,
    network_group = case_when(
      site_stream_order %in% headwater_orders ~ "Headwater",
      site_stream_order %in% downstream_orders ~ "Downstream"
    )
  )
write_csv(stream_groups, file.path(output_dir, "stream_groups.csv"))

# 4. Label the cohort ----------------------------------------------------------
# Soils belong to no network group.
metadata <- libraries %>%
  filter(included_10k) %>%
  mutate(
    habitat_label = recode(habitat,
      soil = "Soil", hyporheic = "Porewater", sediment = "Sediment"),
    network_group = stream_groups$network_group[match(site_code, stream_groups$site_code)]
  )
# An unmatched site would silently drop out of every group comparison.
stopifnot(identical(is.na(metadata$network_group), metadata$habitat == "soil"))
# Put the samples in the column order of the count table.
metadata <- metadata[match(names(counts)[-1], metadata$sample_id), ]
stopifnot(identical(metadata$sample_id, names(counts)[-1]))

# The cohort: 15 soil, 27 porewater, and 34 sediment samples.
habitat_counts <- table(metadata$habitat)
stopifnot(habitat_counts[["soil"]] == 15, habitat_counts[["hyporheic"]] == 27,
  habitat_counts[["sediment"]] == 34)

write_csv(metadata, file.path(output_dir, "sample_metadata.csv"))
write_csv(count(metadata, habitat, name = "samples"),
  file.path(output_dir, "cohort_summary.csv"))

# 5. Audit every sediment-porewater pair, including those lost along the way ---
# Porewater libraries excluded before DADA2 appear only in the manifest.
sediment <- libraries %>%
  filter(habitat == "sediment") %>%
  select(site_code, sediment_id = sample_id, sediment_10k = included_10k)
porewater <- manifest %>%
  filter(sample_type == "hyporheic water") %>%
  select(site_code, porewater_id = sample_id,
    porewater_processed = include, porewater_exclusion = exclusion_reason) %>%
  left_join(select(libraries, porewater_id = sample_id, porewater_10k = included_10k),
    by = "porewater_id")

pairs <- full_join(sediment, porewater, by = "site_code") %>%
  mutate(
    paired_manuscript = coalesce(sediment_10k & porewater_10k, FALSE),
    pairing_status = case_when(
      is.na(sediment_id) ~ "No sediment library",
      is.na(porewater_id) ~ "No porewater library",
      !porewater_processed ~ "Porewater library excluded before DADA2",
      !sediment_10k | !porewater_10k ~ "One or both below 10K",
      TRUE ~ "Paired"
    )
  )
# The 18 paired sites are quoted in the text and figure captions.
stopifnot(sum(pairs$paired_manuscript) == 18)
write_csv(pairs, file.path(output_dir, "sediment_porewater_pair_audit.csv"))
message("Prepared ", nrow(metadata), " samples; ",
  sum(pairs$paired_manuscript), " sediment-porewater pairs.")
