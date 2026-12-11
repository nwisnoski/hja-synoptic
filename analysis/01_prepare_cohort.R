# Describe the soil-porewater-sediment cohort: every library that reached the
# 10,000-read threshold in 04_microbial_tables.R. Planktonic libraries and the
# four suspect porewater libraries were excluded before DADA2
# (analysis/preparation/01_sample_manifest.R records why), so no sample is
# removed here. This script labels the samples and audits the sediment-porewater
# pairs, including pairs lost to exclusion or depth.
library(here)
library(readr)
library(dplyr)

# 1. Settings ------------------------------------------------------------------
target_depth <- 10000L
input_dir <- here("data", "derived", "microbial_diversity_2016")
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
output_dir <- here("data", "derived", "soil_porewater_sediment_2016")

# 2. Read the libraries --------------------------------------------------------
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
libraries <- read_csv(file.path(input_dir, "sample_metadata.csv"),
  col_types = cols(site_code = col_character()))
counts <- read_csv(file.path(input_dir, "asv_counts_10k.csv"), show_col_types = FALSE)
manifest <- read_csv(manifest_path, col_types = cols(site_code = col_character()))

# Every read percentage downstream assumes each sample has exactly 10,000 reads.
stopifnot(all(colSums(counts[, -1]) == target_depth))

# 3. Label the cohort ----------------------------------------------------------
metadata <- libraries %>%
  filter(included_10k) %>%
  mutate(
    habitat_label = recode(habitat,
      soil = "Soil", hyporheic = "Porewater", sediment = "Sediment"),
    network_group = case_when(
      habitat == "soil" ~ NA_character_,
      site_stream_order %in% 1:2 ~ "Headwater",
      site_stream_order %in% 3:4 ~ "Intermediate",
      site_stream_order == 5 ~ "Mainstem"
    )
  )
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

# 4. Audit every sediment-porewater pair, including those lost along the way ---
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
