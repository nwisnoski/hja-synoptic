# Build the reviewed soil-porewater-sediment cohort from the existing 10K
# rarefied table. No new rarefaction is drawn: samples are only removed.
library(here)
library(readr)
library(dplyr)

# 1. Settings ------------------------------------------------------------------
target_depth <- 10000L
input_dir <- here("data", "derived", "microbial_diversity_2016")
output_dir <- here("data", "derived", "soil_porewater_sediment_2016")
habitats <- c("soil", "hyporheic", "sediment")

# The 15 libraries flagged in the October 10 review, listed individually rather
# than as a range of IDs. Their cause (contamination or a sample-identity
# problem) is unresolved. Each row records what the metadata should say about
# the library, as a check that the right libraries are removed.
flagged <- tribble(
  ~sample_id, ~expected_site, ~expected_habitat, ~expected_lane_sample,
  "hja2016_099", "162", "planktonic", "S1",
  "hja2016_100", "64", "planktonic", "S2",
  "hja2016_101", "58", "planktonic", "S3",
  "hja2016_102", "73", "hyporheic", "S4",
  "hja2016_103", "260", "planktonic", "S5",
  "hja2016_105", "178", "planktonic", "S6",
  "hja2016_106", "170", "planktonic", "S7",
  "hja2016_107", "57", "hyporheic", "S8",
  "hja2016_109", "169", "planktonic", "S9",
  "hja2016_110", "76", "hyporheic", "S10",
  "hja2016_111", "160", "planktonic", "S11",
  "hja2016_114", "WS1-5", "planktonic", "S60",
  "hja2016_116", "53", "planktonic", "S13",
  "hja2016_119", "56", "planktonic", "S14",
  "hja2016_121", "84", "hyporheic", "S15"
)

# 2. Read the inputs and check the flagged libraries ---------------------------
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
metadata_path <- file.path(input_dir, "sample_metadata.csv")
counts_path <- file.path(input_dir, "asv_counts_10k.csv")

metadata <- read_csv(metadata_path, col_types = cols(site_code = col_character()))
original <- read_csv(counts_path, show_col_types = FALSE)

# Stop if any flagged ID no longer points to the library it was flagged for,
# so a renumbering upstream cannot remove the wrong samples.
flagged_metadata <- left_join(flagged, metadata, by = "sample_id")
stopifnot(all(flagged_metadata$site_code == flagged_metadata$expected_site &
  flagged_metadata$habitat == flagged_metadata$expected_habitat &
  flagged_metadata$lane_sample == flagged_metadata$expected_lane_sample))

# 3. Record why each sample is kept or excluded --------------------------------
# QC exclusions (depth, suspect libraries) are kept apart from the scope
# decision to leave out planktonic communities.
in_10k_table <- metadata$sample_id %in% names(original)[-1]
audit <- metadata %>%
  mutate(
    in_fixed_10k_table = in_10k_table,
    excluded_suspect_library = sample_id %in% flagged$sample_id,
    manuscript_habitat = habitat %in% habitats,
    included_manuscript = in_fixed_10k_table & !excluded_suspect_library &
      manuscript_habitat,
    exclusion_reason = case_when(
      excluded_suspect_library ~
        "Suspected contamination or sample-identity problem; cause unresolved",
      !in_fixed_10k_table ~ "Below established 10K target-read threshold",
      !manuscript_habitat ~ "Planktonic community outside manuscript scope",
      TRUE ~ "Included"
    )
  )
write_csv(audit, file.path(output_dir, "sample_inclusion_audit.csv"))
write_csv(filter(audit, excluded_suspect_library),
  file.path(output_dir, "excluded_libraries.csv"))

# 4. Subset the existing draw --------------------------------------------------
# Keep the included samples in their original column order, then drop ASVs
# that no longer occur in any retained sample.
included_ids <- audit$sample_id[audit$included_manuscript]
sample_ids <- names(original)[-1]
sample_ids <- sample_ids[sample_ids %in% included_ids]

# Every read percentage downstream assumes each sample has exactly 10,000 reads.
counts <- as.matrix(original[, sample_ids])
stopifnot(all(colSums(counts) == target_depth))
present <- rowSums(counts) > 0
cohort <- original[present, c("asv_id", sample_ids)]

metadata <- audit[match(sample_ids, audit$sample_id), ] %>%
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
# The reviewed cohort: 15 soil, 27 porewater, and 34 sediment samples.
habitat_counts <- table(metadata$habitat)
stopifnot(habitat_counts[["soil"]] == 15, habitat_counts[["hyporheic"]] == 27,
  habitat_counts[["sediment"]] == 34)

write_csv(cohort, file.path(output_dir, "asv_counts_10k.csv"))
write_csv(metadata, file.path(output_dir, "sample_metadata.csv"))
write_csv(count(metadata, habitat, name = "samples"),
  file.path(output_dir, "cohort_summary.csv"))

# 5. Audit every sediment-porewater pair, including those lost to filtering -----
sediment <- audit %>%
  filter(habitat == "sediment") %>%
  select(site_code,
    sediment_id = sample_id,
    sediment_10k = in_fixed_10k_table,
    sediment_included = included_manuscript)
porewater <- audit %>%
  filter(habitat == "hyporheic") %>%
  select(site_code,
    porewater_id = sample_id,
    porewater_10k = in_fixed_10k_table,
    porewater_flagged = excluded_suspect_library,
    porewater_included = included_manuscript)

pairs <- full_join(sediment, porewater, by = "site_code") %>%
  mutate(
    paired_10k_before_qc = coalesce(sediment_10k & porewater_10k, FALSE),
    paired_manuscript = coalesce(sediment_included & porewater_included, FALSE),
    pairing_status = case_when(
      is.na(sediment_id) ~ "No sediment library",
      is.na(porewater_id) ~ "No porewater library",
      !sediment_10k | !porewater_10k ~ "One or both below 10K",
      porewater_flagged ~ "Porewater library excluded by review",
      TRUE ~ "Paired"
    )
  )
stopifnot(sum(pairs$paired_manuscript) == 18)
write_csv(pairs, file.path(output_dir, "sediment_porewater_pair_audit.csv"))
message("Prepared 76 samples and ", nrow(cohort),
  " ASVs; 18 sediment-porewater pairs.")
