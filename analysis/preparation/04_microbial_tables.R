# Prepare the 2016 microbial data used by downstream analyses.
# Run directly in Positron from any working directory inside this project.

library(here)
library(vegan)

# 1. Settings.
rarefaction_depth <- 10000L
random_seed <- 2016L
target_kingdoms <- c("Bacteria", "Archaea")
organelle_ranks <- c("Class", "Order", "Family", "Genus")
organelle_pattern <- "mitochond|chloroplast"
# The 515F/806R V4 amplicon is 253 bp after primer removal. Sequences outside
# this window are off-target products that align poorly and form long branches.
amplicon_length_range <- c(250L, 256L)
dada2_dir <- here("results", "dada2_2016")
output_dir <- here("data", "derived", "microbial_diversity_2016")
# Give the three sample types short habitat names.
habitat_names <- c(
  "hyporheic water" = "hyporheic",
  "stream sediment" = "sediment",
  "terrestrial soil" = "soil"
)

# 2. Read completed DADA2 tables and screen the ASV catalog.
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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

# 3. Join aquatic and soil metadata, preserving unresolved identities.
environment <- read.csv(
  here("data", "derived", "analysis_inputs", "environment", "aquatic_site_environment.csv"),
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

# Add the available soil coordinates and source-pool labels.
soil <- read.csv(
  here("data", "derived", "analysis_inputs", "source_pools", "regional_soil_sample_metadata.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
soil_columns <- c(
  "soil_latitude", "soil_longitude", "soil_elevation_ft",
  "source_pool_role", "comparison_warning"
)
soil_values <- soil[match(metadata$sample_id, soil$sample_id), soil_columns]
metadata <- cbind(metadata, soil_values)

# Record whether an FT-ICR-MS profile is available at each aquatic site.
fticr <- read.csv(
  here("data", "derived", "analysis_inputs", "audit", "fticr_site_summary.csv"),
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

# 4. Summarize sequencing and select the fixed-depth analysis set.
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

# 5. Rarefy once with the recorded seed; keep sample and ASV order unchanged.
set.seed(random_seed)
counts_10k <- rrarefy(unrarefied_counts, sample = rarefaction_depth)
counts_10k <- counts_10k[, colSums(counts_10k) > 0, drop = FALSE]

# 6. Save inspectable count and metadata tables.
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

print(table(metadata$habitat, metadata$included_10k))
message("Prepared flat analysis tables in: ", output_dir)
