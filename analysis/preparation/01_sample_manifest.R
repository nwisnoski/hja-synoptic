# Reconcile the 2016 HJA FASTQ files with the sequence sample list and the
# environmental metadata, and decide which libraries DADA2 processes. Source
# files are read only; all outputs go to data/derived. Only FASTQ file names
# are read, not their contents.
library(here)

# 1. Settings ------------------------------------------------------------------
# Read paths are written relative to the repository root, so the manifest works
# on any machine with the reads in sequences/.
sequence_dir <- "sequences"
sample_list_path <- here("data", "hja-synoptic_sequence-sample-list.csv")
aquatic_path <- here("data", "hja-env_data_clean.csv")
soil_path <- here("data", "hja-synoptic_env-data-soils.csv")
output_dir <- here("data", "derived")

sample_type_map <- c(
  "Stream" = "planktonic streamwater",
  "Hyporheic" = "hyporheic water",
  "Sediment" = "stream sediment",
  "Terrestrial soil" = "terrestrial soil"
)
aquatic_types <- c("Stream", "Hyporheic", "Sediment")
presence_columns <- c("planktonic_streamwater", "hyporheic_water", "stream_sediment")
aquatic_labels <- c("planktonic streamwater", "hyporheic water", "stream sediment")

# DADA2 processes only the habitats in the manuscript's scope.
in_scope_types <- c("terrestrial soil", "hyporheic water", "stream sediment")

# The 15 libraries flagged in the October 10 review. Their cause
# (contamination or a sample-identity problem) is unresolved. The 11 planktonic
# libraries are already out of scope; the 4 porewater libraries are removed
# before DADA2 so they do not inform the Plate 2 error model. Each row records
# what the manifest should say about the library, as a check that the right
# libraries are removed.
suspect_libraries <- data.frame(
  sample_id = c(
    "hja2016_099", "hja2016_100", "hja2016_101", "hja2016_102",
    "hja2016_103", "hja2016_105", "hja2016_106", "hja2016_107",
    "hja2016_109", "hja2016_110", "hja2016_111", "hja2016_114",
    "hja2016_116", "hja2016_119", "hja2016_121"
  ),
  site_code = c(
    "162", "64", "58", "73",
    "260", "178", "170", "57",
    "169", "76", "160", "WS1-5",
    "53", "56", "84"
  ),
  sample_type = c(
    "planktonic streamwater", "planktonic streamwater",
    "planktonic streamwater", "hyporheic water",
    "planktonic streamwater", "planktonic streamwater",
    "planktonic streamwater", "hyporheic water",
    "planktonic streamwater", "hyporheic water",
    "planktonic streamwater", "planktonic streamwater",
    "planktonic streamwater", "planktonic streamwater",
    "hyporheic water"
  ),
  lane_sample = c(
    "S1", "S2", "S3", "S4",
    "S5", "S6", "S7", "S8",
    "S9", "S10", "S11", "S60",
    "S13", "S14", "S15"
  ),
  stringsAsFactors = FALSE
)

# Text fields are trimmed, and empty strings become NA.
clean_text <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

# 2. Inventory the paired FASTQ files -------------------------------------------
# File names look like GSF2238-Lennon-Plate1-hja2016_001_S1_L001_R1_001.fastq.gz.
fastq_names <- sort(list.files(
  here(sequence_dir),
  pattern = "_R[12]_001[.]fastq[.]gz$"
))
file_index <- data.frame(
  sample_id = sub(".*(hja2016_[0-9]{3}).*", "\\1", fastq_names),
  read_direction = sub(".*_(R[12])_001[.]fastq[.]gz$", "\\1", fastq_names),
  plate = sub(".*-(Plate[0-9]+)-.*", "\\1", fastq_names),
  lane_sample = sub(".*_(S[0-9]+)_L[0-9]+_R[12]_001[.]fastq[.]gz$", "\\1", fastq_names),
  filename = fastq_names,
  stringsAsFactors = FALSE
)

forward <- file_index[file_index$read_direction == "R1", ]
forward <- forward[c("sample_id", "plate", "lane_sample", "filename")]
names(forward)[4] <- "forward_filename"
reverse <- file_index[file_index$read_direction == "R2", ]
reverse <- reverse[c("sample_id", "plate", "lane_sample", "filename")]
names(reverse)[4] <- "reverse_filename"
pairs <- merge(
  forward,
  reverse,
  by = c("sample_id", "plate", "lane_sample"),
  all = TRUE,
  sort = TRUE
)
# A file name that does not fit the pattern, a duplicated library, or a library
# with only one read file would otherwise pass through as a malformed row.
stopifnot(
  !any(file_index$sample_id == fastq_names),
  !anyDuplicated(pairs$sample_id),
  !anyNA(pairs$forward_filename),
  !anyNA(pairs$reverse_filename)
)
pairs$run_id <- paste0("HJA2016_", pairs$plate)
pairs$forward_path <- file.path(sequence_dir, pairs$forward_filename)
pairs$reverse_path <- file.path(sequence_dir, pairs$reverse_filename)

# 3. Translate sample-list identities -------------------------------------------
read_source_csv <- function(path) {
  read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN"),
    strip.white = FALSE
  )
}
sample_list <- read_source_csv(sample_list_path)
sample_list <- sample_list[c("Sample Name", "Site Code", "Sample Type")]
names(sample_list) <- c("sample_id", "site_code_raw", "sample_type_original")
sample_list$sample_id <- clean_text(sample_list$sample_id)
sample_list$site_code_raw <- clean_text(sample_list$site_code_raw)
sample_list$sample_type_original <- clean_text(sample_list$sample_type_original)

crosswalk <- merge(pairs, sample_list, by = "sample_id", all.x = TRUE, sort = TRUE)

# One site code in the sample list differs from the master metadata.
crosswalk$site_code <- crosswalk$site_code_raw
crosswalk$site_code[crosswalk$site_code_raw == "WS1_S8"] <- "WS1-8"
crosswalk$normalization_note <- NA_character_
crosswalk$normalization_note[crosswalk$site_code_raw == "WS1_S8"] <-
  "Normalized WS1_S8 to master-data site code WS1-8."

# hja2016_200 is missing from both the CSV and the original Numbers sheet.
# The public archive identifies it only as a soil metagenome (SAMN12129905).
unresolved_200 <- crosswalk$sample_id == "hja2016_200" &
  is.na(crosswalk$sample_type_original)
crosswalk$sample_type_original[unresolved_200] <- "Terrestrial soil"
crosswalk$normalization_note[unresolved_200] <- paste(
  "Missing from local sample list; NCBI BioSample SAMN12129905 identifies",
  "a soil metagenome, but the soil site is unresolved."
)

crosswalk$sample_type <- unname(sample_type_map[crosswalk$sample_type_original])
crosswalk$sample_year <- 2016L
crosswalk$is_control <- FALSE
crosswalk$control_type <- NA_character_
crosswalk$biosample_accession <- NA_character_
crosswalk$sra_run_accession <- NA_character_
crosswalk$biosample_accession[crosswalk$sample_id == "hja2016_200"] <- "SAMN12129905"
crosswalk$sra_run_accession[crosswalk$sample_id == "hja2016_200"] <- "SRR9592656"

# 4. Decide which libraries DADA2 processes -------------------------------------
# Excluded libraries keep their row, with the reason, so the manifest is also
# the exclusion audit. Low-depth in-scope libraries stay in: they inform the
# error model, and the 10,000-read threshold is applied after DADA2.
suspect_rows <- match(suspect_libraries$sample_id, crosswalk$sample_id)
# Stop if a flagged ID no longer points to the library it was flagged for,
# so a renumbering upstream cannot exclude the wrong libraries.
stopifnot(isTRUE(all(
  crosswalk$site_code[suspect_rows] == suspect_libraries$site_code &
    crosswalk$sample_type[suspect_rows] == suspect_libraries$sample_type &
    crosswalk$lane_sample[suspect_rows] == suspect_libraries$lane_sample
)))
crosswalk$suspect_library <- crosswalk$sample_id %in% suspect_libraries$sample_id
out_of_scope <- !crosswalk$sample_type %in% in_scope_types
suspect_in_scope <- crosswalk$suspect_library & !out_of_scope
crosswalk$exclusion_reason <- NA_character_
crosswalk$exclusion_reason[out_of_scope] <-
  "Planktonic community outside manuscript scope"
crosswalk$exclusion_reason[suspect_in_scope] <-
  "Suspect library flagged October 10; cause unresolved"
crosswalk$include <- is.na(crosswalk$exclusion_reason)

# 5. Match aquatic and soil metadata --------------------------------------------
# Aquatic rows are keyed by site and sample type, soil rows by site. The
# metadata row is the line number in the source CSV, counting the header.
aquatic <- read_source_csv(aquatic_path)
aquatic$`Site Code` <- clean_text(aquatic$`Site Code`)
aquatic$`Sample Type` <- clean_text(aquatic$`Sample Type`)
aquatic$.metadata_row <- seq_len(nrow(aquatic)) + 1L
aquatic <- aquatic[!is.na(aquatic$`Site Code`) & !is.na(aquatic$`Sample Type`), ]
aquatic_key <- paste(aquatic$`Site Code`, aquatic$`Sample Type`, sep = "\r")

soils <- read_source_csv(soil_path)
soils$Site.Code <- clean_text(soils$Site.Code)
soils$.metadata_row <- seq_len(nrow(soils)) + 1L

# match() takes the first of duplicated keys without warning.
stopifnot(
  !anyDuplicated(sample_list$sample_id),
  !anyDuplicated(aquatic_key),
  !anyDuplicated(soils$Site.Code[!is.na(soils$Site.Code)])
)

crosswalk$metadata_source <- ifelse(
  crosswalk$sample_type_original == "Terrestrial soil",
  "data/hja-synoptic_env-data-soils.csv",
  "data/hja-env_data_clean.csv"
)
crosswalk$metadata_row <- NA_integer_
crosswalk$mapping_status <- "REVIEW_NO_METADATA_MATCH"

aquatic_rows <- crosswalk$sample_type_original %in% aquatic_types
crosswalk_key <- paste(crosswalk$site_code, crosswalk$sample_type_original, sep = "\r")
aquatic_match <- match(crosswalk_key, aquatic_key)
aquatic_match[!aquatic_rows] <- NA
crosswalk$metadata_row[aquatic_rows] <- aquatic$.metadata_row[aquatic_match[aquatic_rows]]
crosswalk$mapping_status[!is.na(aquatic_match)] <- "MATCHED"
normalized_match <- !is.na(aquatic_match) &
  !is.na(crosswalk$site_code_raw) &
  crosswalk$site_code_raw != crosswalk$site_code
crosswalk$mapping_status[normalized_match] <- "MATCHED_NORMALIZED_SITE_CODE"

soil_rows <- crosswalk$sample_type_original == "Terrestrial soil"
soil_match <- match(crosswalk$site_code, soils$Site.Code)
soil_match[!soil_rows] <- NA
crosswalk$metadata_row[soil_rows] <- soils$.metadata_row[soil_match[soil_rows]]
crosswalk$mapping_status[!is.na(soil_match)] <- "MATCHED"
crosswalk$mapping_status[unresolved_200] <- "REVIEW_UNRESOLVED_SITE"

manifest_columns <- c(
  "sample_id", "sample_year", "run_id", "plate", "lane_sample",
  "site_code_raw", "site_code", "sample_type_original", "sample_type",
  "forward_filename", "reverse_filename", "forward_path", "reverse_path",
  "include", "suspect_library", "exclusion_reason",
  "is_control", "control_type", "metadata_source", "metadata_row",
  "mapping_status", "normalization_note", "biosample_accession",
  "sra_run_accession"
)
crosswalk <- crosswalk[order(crosswalk$sample_id), manifest_columns]

# 6. Attach environmental metadata and audit aquatic triplets --------------------
# Source columns are prefixed so they cannot collide with manifest columns.
aquatic_crosswalk <- crosswalk[crosswalk$sample_type_original %in% aquatic_types, ]
aquatic_index <- match(
  paste(aquatic_crosswalk$site_code, aquatic_crosswalk$sample_type_original, sep = "\r"),
  aquatic_key
)
aquatic_prefixed <- aquatic[aquatic_index, ]
names(aquatic_prefixed) <- paste0("env_", names(aquatic_prefixed))
aquatic_joined <- cbind(aquatic_crosswalk, aquatic_prefixed)

soil_crosswalk <- crosswalk[crosswalk$sample_type_original == "Terrestrial soil", ]
soil_prefixed <- soils[match(soil_crosswalk$site_code, soils$Site.Code), ]
names(soil_prefixed) <- paste0("soil_", names(soil_prefixed))
soil_joined <- cbind(soil_crosswalk, soil_prefixed)

# Which of the three aquatic sample types were sequenced at each site.
site_completeness <- data.frame(
  site_code = sort(unique(aquatic_crosswalk$site_code)),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(site_completeness))) {
  at_site <- aquatic_crosswalk$site_code == site_completeness$site_code[i]
  types <- aquatic_crosswalk$sample_type_original[at_site]
  site_completeness$planktonic_streamwater[i] <- "Stream" %in% types
  site_completeness$hyporheic_water[i] <- "Hyporheic" %in% types
  site_completeness$stream_sediment[i] <- "Sediment" %in% types
}
site_completeness$sample_type_count <- rowSums(site_completeness[presence_columns])
site_completeness$complete_triplet <- site_completeness$sample_type_count == 3L
site_completeness$missing_sample_types <- ""
for (i in seq_len(nrow(site_completeness))) {
  present <- as.logical(site_completeness[i, presence_columns])
  site_completeness$missing_sample_types[i] <- paste(aquatic_labels[!present], collapse = "; ")
}

# 7. Record mapping issues ------------------------------------------------------
normalized <- crosswalk$mapping_status == "MATCHED_NORMALIZED_SITE_CODE"
issue_normalized <- data.frame(
  issue_type = "NORMALIZED_SITE_CODE",
  sample_id = crosswalk$sample_id[normalized],
  site_code = crosswalk$site_code[normalized],
  detail = "Sequence sample list used WS1_S8; master metadata uses WS1-8.",
  action = "Automatically normalized to WS1-8.",
  stringsAsFactors = FALSE
)
issue_unresolved <- data.frame(
  issue_type = "UNRESOLVED_SOIL_SITE",
  sample_id = "hja2016_200",
  site_code = NA_character_,
  detail = paste(
    "The local CSV and original Numbers sheet omit this library.",
    "NCBI SAMN12129905 confirms soil metagenome but does not identify the site."
  ),
  action = paste(
    "Keep in DADA2; do not attach site-level environmental metadata until",
    "identity is confirmed."
  ),
  stringsAsFactors = FALSE
)
soil_without_sequences <- setdiff(soils$Site.Code, soil_crosswalk$site_code)
issue_soil <- data.frame(
  issue_type = "SOIL_METADATA_WITHOUT_SEQUENCE",
  sample_id = NA_character_,
  site_code = soil_without_sequences,
  detail = "Soil metadata row has no mapped FASTQ library.",
  action = "Retain metadata; exclude from sequence analyses unless a library is identified.",
  stringsAsFactors = FALSE
)
incomplete_sites <- site_completeness[!site_completeness$complete_triplet, ]
issue_triplet <- data.frame(
  issue_type = "INCOMPLETE_AQUATIC_TRIPLET",
  sample_id = NA_character_,
  site_code = incomplete_sites$site_code,
  detail = paste0("Missing: ", incomplete_sites$missing_sample_types),
  action = "Treat the design as unbalanced; do not synthesize missing libraries.",
  stringsAsFactors = FALSE
)
issues <- rbind(issue_normalized, issue_unresolved, issue_soil, issue_triplet)

# 8. Summarize and save ---------------------------------------------------------
summary <- data.frame(
  metric = c(
    "FASTQ files", "paired libraries", "sample-list rows",
    "mapped without normalization", "mapped after site-code normalization",
    "unresolved libraries", "planktonic streamwater libraries",
    "hyporheic-water libraries", "stream-sediment libraries",
    "terrestrial-soil libraries", "aquatic sites represented",
    "complete aquatic triplets", "incomplete aquatic sites",
    "soil metadata rows without sequences",
    "libraries excluded as out of scope",
    "in-scope libraries excluded as suspect",
    "libraries processed by DADA2"
  ),
  value = c(
    nrow(file_index),
    nrow(crosswalk),
    nrow(sample_list),
    sum(crosswalk$mapping_status == "MATCHED"),
    sum(crosswalk$mapping_status == "MATCHED_NORMALIZED_SITE_CODE"),
    sum(grepl("^REVIEW", crosswalk$mapping_status)),
    sum(crosswalk$sample_type == "planktonic streamwater"),
    sum(crosswalk$sample_type == "hyporheic water"),
    sum(crosswalk$sample_type == "stream sediment"),
    sum(crosswalk$sample_type == "terrestrial soil"),
    nrow(site_completeness),
    sum(site_completeness$complete_triplet),
    sum(!site_completeness$complete_triplet),
    length(soil_without_sequences),
    sum(out_of_scope),
    sum(suspect_in_scope),
    sum(crosswalk$include)
  ),
  stringsAsFactors = FALSE
)
print(summary, row.names = FALSE)

# The audited totals: 120 libraries, 118 matched directly, 1 after site-code
# normalization, 1 unresolved, and 92 processed by DADA2.
stopifnot(
  nrow(crosswalk) == 120,
  sum(crosswalk$mapping_status == "MATCHED") == 118,
  sum(crosswalk$mapping_status == "MATCHED_NORMALIZED_SITE_CODE") == 1,
  sum(crosswalk$mapping_status == "REVIEW_UNRESOLVED_SITE") == 1,
  sum(crosswalk$include) == 92
)

write.csv(crosswalk, file.path(output_dir, "hja_2016_sample_manifest.csv"),
  row.names = FALSE, na = "")
write.csv(aquatic_joined, file.path(output_dir, "hja_2016_aquatic_sequence_metadata.csv"),
  row.names = FALSE, na = "")
write.csv(soil_joined, file.path(output_dir, "hja_2016_soil_sequence_metadata.csv"),
  row.names = FALSE, na = "")
write.csv(site_completeness, file.path(output_dir, "hja_2016_site_completeness.csv"),
  row.names = FALSE, na = "")
write.csv(issues, file.path(output_dir, "hja_2016_mapping_issues.csv"),
  row.names = FALSE, na = "")
write.csv(summary, file.path(output_dir, "hja_2016_mapping_summary.csv"),
  row.names = FALSE, na = "")
