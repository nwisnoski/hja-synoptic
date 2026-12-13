# Build the microbial tables every analysis reads. The script screens the ASV
# catalog, rarefies each library once to 10,000 reads, and then labels the
# cohort: the 76 soil, porewater, and sediment samples that reached that depth.
# Definitions shared by several figures are made here and nowhere else: the two
# stream network groups, the sediment-porewater pairs, and the soil-core ASVs.
# Planktonic libraries and four suspect porewater libraries were excluded before
# DADA2; 01_sample_manifest.R records why.
library(here)
library(vegan)
library(readr)
library(dplyr)

# 1. Settings ------------------------------------------------------------------
rarefaction_depth <- 10000L
random_seed <- 2016L
target_kingdoms <- c("Bacteria", "Archaea")
organelle_ranks <- c("Class", "Order", "Family", "Genus")
organelle_pattern <- "mitochond|chloroplast"
# The 515F/806R V4 amplicon is 253 bp after primer removal. Sequences outside
# this window are off-target products that align poorly and form long branches.
amplicon_length_range <- c(250L, 256L)
# Two network groups split the stream sites about evenly by stream order.
headwater_orders <- 1:2
downstream_orders <- 3:5
# An ASV is soil-core if it occurs in at least this many of the 15 soils. The
# class uses soil samples only, so the stream data it is tested on play no part
# in defining it.
soil_core_min <- 5L

dada2_dir <- here("results", "dada2_2016")
input_dir <- here("data", "derived", "analysis_inputs")
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
soil_path <- here("data", "hja-synoptic_env-data-soils.csv")
output_dir <- here("data", "derived", "microbial_diversity_2016")
cohort_dir <- here("data", "derived", "soil_porewater_sediment_2016")
# Give the three sample types short habitat names.
habitat_names <- c(
  "hyporheic water" = "hyporheic",
  "stream sediment" = "sediment",
  "terrestrial soil" = "soil"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cohort_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read the DADA2 tables and screen the ASV catalog ---------------------------
# Read the DADA2 counts and sample information.
count_table <- read.csv(
  file.path(dada2_dir, "asv_count_table.csv"),
  check.names = FALSE
)
rownames(count_table) <- count_table$sample_id
count_table$sample_id <- NULL
raw_counts <- as.matrix(count_table)
storage.mode(raw_counts) <- "integer"

# Keep bacterial and archaeal 16S sequences only. SILVA places chloroplast and
# mitochondrial sequences within Bacteria, so remove those assignments too.
taxonomy <- read.csv(
  file.path(dada2_dir, "asv_taxonomy.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
taxonomy <- taxonomy[match(colnames(raw_counts), taxonomy$asv_id), ]
if (anyNA(taxonomy$asv_id)) stop("Some ASVs do not have taxonomy records.")

organelle <- rep(FALSE, nrow(taxonomy))
for (rank in organelle_ranks) {
  organelle <- organelle | grepl(organelle_pattern, taxonomy[[rank]], ignore.case = TRUE)
}

# Keep sequences within the expected amplicon length.
sequences <- read.csv(
  file.path(dada2_dir, "asv_sequences.csv"),
  stringsAsFactors = FALSE
)
sequences <- sequences[match(colnames(raw_counts), sequences$asv_id), ]
if (anyNA(sequences$asv_id) || anyDuplicated(sequences$asv_id)) {
  stop("Some ASVs are missing sequences or have duplicate sequence records.")
}
amplicon_length <- nchar(sequences$sequence)
expected_length <- amplicon_length >= amplicon_length_range[1] &
  amplicon_length <= amplicon_length_range[2]

target_asvs <- taxonomy$Kingdom %in% target_kingdoms & !organelle & expected_length
target_counts <- raw_counts[, target_asvs, drop = FALSE]

# Save the full screened ASV catalog for the master phylogeny. This catalog is
# independent of sample-depth thresholds and rarefaction.
screened_asvs <- cbind(
  sequences[target_asvs, ],
  taxonomy[target_asvs, setdiff(names(taxonomy), "asv_id")]
)

metadata <- read.csv(
  file.path(dada2_dir, "sample_metadata_and_read_tracking.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
if (!setequal(rownames(raw_counts), metadata$sample_id)) {
  stop("The ASV table and sample metadata contain different sample IDs.")
}
metadata <- metadata[match(rownames(raw_counts), metadata$sample_id), ]

# Add the DADA2 quality summaries.
qc <- read.csv(
  file.path(dada2_dir, "qc", "sample_qc_flags.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
qc <- qc[match(metadata$sample_id, qc$sample_id), ]
metadata <- cbind(
  metadata,
  qc[c("filter_retention", "merge_retention", "final_retention", "qc_flag")]
)

metadata$habitat <- unname(habitat_names[metadata$sample_type])
if (anyNA(metadata$habitat)) stop("An unexpected sample type was found.")

# 3. Join the site and soil metadata --------------------------------------------
environment <- read.csv(
  file.path(input_dir, "environment", "aquatic_site_environment.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
aquatic <- metadata$habitat != "soil"
environment_rows <- match(metadata$site_code, environment$site_code)
if (anyNA(environment_rows[aquatic])) {
  stop("At least one aquatic sample does not match the environmental table.")
}
environment_columns <- setdiff(
  names(environment),
  c("site_code", "hyporheic_sample_id", "sediment_sample_id")
)
environment_values <- environment[environment_rows, environment_columns]
environment_values[!aquatic, ] <- NA
metadata <- cbind(metadata, environment_values)

# Add the soil coordinates. Soils are a regional pool, not paired with stream
# sites; soil 04 has no GPS position and hja2016_200 no resolved identity.
soil <- read.csv(soil_path, stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN"))
is_soil <- metadata$habitat == "soil"
soil_rows <- match(metadata$site_code, soil$Site.Code)
soil_rows[!is_soil] <- NA
metadata$soil_latitude <- soil$latitude[soil_rows]
metadata$soil_longitude <- soil$longitude[soil_rows]
metadata$soil_elevation_ft <- soil$elevation_ft[soil_rows]

# Record whether an FT-ICR-MS profile is available at each aquatic site.
fticr <- read.csv(
  file.path(input_dir, "audit", "fticr_site_summary.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
fticr_values <- fticr[
  match(metadata$site_code, fticr$site_code),
  setdiff(names(fticr), "site_code")
]
fticr_values[!aquatic, ] <- NA
metadata <- cbind(metadata, fticr_values)
metadata$fticr_profile_available <- aquatic &
  !is.na(metadata$detected_primary_features)

# 4. Summarize sequencing and select the samples with enough reads --------------
metadata$dada2_reads <- rowSums(raw_counts)
metadata$target_reads <- rowSums(target_counts)
metadata$non_target_reads_removed <- metadata$dada2_reads - metadata$target_reads
metadata$observed_asvs <- specnumber(target_counts)
metadata$singleton_asvs <- rowSums(target_counts == 1)
metadata$goods_coverage <- 1 - metadata$singleton_asvs / metadata$target_reads
metadata$included_10k <- metadata$target_reads >= rarefaction_depth

if (!all(metadata$dada2_reads == metadata$nonchim)) {
  stop("ASV counts do not agree with the DADA2 read totals.")
}

unrarefied_counts <- target_counts[metadata$included_10k, , drop = FALSE]
unrarefied_counts <- unrarefied_counts[
  , colSums(unrarefied_counts) > 0, drop = FALSE
]

# 5. Rarefy once ----------------------------------------------------------------
set.seed(random_seed)
counts_10k <- rrarefy(unrarefied_counts, sample = rarefaction_depth)
counts_10k <- counts_10k[, colSums(counts_10k) > 0, drop = FALSE]

# 6. Save the count and metadata tables -----------------------------------------
# ASVs are rows in the written count tables so the CSVs can be opened easily.
unrarefied_table <- data.frame(
  asv_id = colnames(unrarefied_counts),
  t(unrarefied_counts),
  check.names = FALSE
)
counts_10k_table <- data.frame(
  asv_id = colnames(counts_10k),
  t(counts_10k),
  check.names = FALSE
)

write.csv(
  metadata,
  file.path(output_dir, "sample_metadata.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  unrarefied_table,
  file.path(output_dir, "asv_counts_unrarefied.csv"),
  row.names = FALSE
)
write.csv(
  counts_10k_table,
  file.path(output_dir, "asv_counts_10k.csv"),
  row.names = FALSE
)
write.csv(
  screened_asvs,
  file.path(output_dir, "asv_metadata_screened.csv"),
  row.names = FALSE,
  na = ""
)

# 7. Assign each stream site to a network group --------------------------------
# The table covers every sampled stream site, including those with a molecular
# profile and no microbial sample.
stream_groups <- read_csv(
  file.path(input_dir, "environment", "aquatic_site_environment.csv"),
  col_types = cols(site_code = col_character())) %>%
  transmute(
    site_code,
    site_stream_order,
    network_group = case_when(
      site_stream_order %in% headwater_orders ~ "Headwater",
      site_stream_order %in% downstream_orders ~ "Downstream"
    )
  )
write_csv(stream_groups, file.path(cohort_dir, "stream_groups.csv"))

# 8. Label the cohort ----------------------------------------------------------
# Soils belong to no network group.
# The libraries are read back from the saved table, so the cohort holds exactly
# the values written there.
libraries <- read_csv(file.path(output_dir, "sample_metadata.csv"),
  col_types = cols(site_code = col_character()))
cohort <- libraries %>%
  filter(included_10k) %>%
  mutate(
    habitat_label = recode(habitat,
      soil = "Soil", hyporheic = "Porewater", sediment = "Sediment"),
    network_group = stream_groups$network_group[match(site_code, stream_groups$site_code)]
  )
# An unmatched site would silently drop out of every group comparison.
stopifnot(identical(is.na(cohort$network_group), cohort$habitat == "soil"))
# Put the samples in the column order of the count table.
cohort <- cohort[match(rownames(counts_10k), cohort$sample_id), ]
stopifnot(identical(cohort$sample_id, rownames(counts_10k)))

# The cohort: 15 soil, 27 porewater, and 34 sediment samples.
habitat_counts <- table(cohort$habitat)
stopifnot(habitat_counts[["soil"]] == 15, habitat_counts[["hyporheic"]] == 27,
  habitat_counts[["sediment"]] == 34)

write_csv(cohort, file.path(cohort_dir, "sample_metadata.csv"))
write_csv(count(cohort, habitat, name = "samples"),
  file.path(cohort_dir, "cohort_summary.csv"))

# 9. Audit every sediment-porewater pair, including those lost along the way ---
# Porewater libraries excluded before DADA2 appear only in the manifest.
sediment <- libraries %>%
  filter(habitat == "sediment") %>%
  select(site_code, sediment_id = sample_id, sediment_10k = included_10k)
porewater <- read_csv(manifest_path, col_types = cols(site_code = col_character())) %>%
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
write_csv(pairs, file.path(cohort_dir, "sediment_porewater_pair_audit.csv"))

# 10. Soil-core ASVs -----------------------------------------------------------
# Every ASV of the 10K table that occurs in soil, with the number of soils.
soils_detected <- colSums(counts_10k[cohort$habitat == "soil", ] > 0)
soil_asvs <- tibble(asv_id = colnames(counts_10k), soils_detected) %>%
  filter(soils_detected > 0) %>%
  mutate(soil_core = soils_detected >= soil_core_min)
write_csv(soil_asvs, file.path(cohort_dir, "soil_asvs.csv"))

message("Cohort: ", nrow(cohort), " samples, ", ncol(counts_10k), " ASVs, ",
  sum(pairs$paired_manuscript), " sediment-porewater pairs, and ",
  sum(soil_asvs$soil_core), " soil-core ASVs.")
