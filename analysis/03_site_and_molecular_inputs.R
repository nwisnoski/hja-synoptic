# Build the site-level tables the analyses read: environmental measurements for
# every sampled stream site, and the FT-ICR features detected in sediment at the
# sites that also have a sediment sequence library. Source workbooks are read
# only. Run 01_sample_manifest.R first.
library(here)
library(readxl)

# 1. Settings ------------------------------------------------------------------
environment_path <- here("data", "hja-env_data_clean.csv")
fticr_path <- here("data", "hja-FTICRMS.xlsx")
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
# Each row maps one source column to its analysis name, with its units.
variable_path <- here("config", "environment_variables.csv")
environment_dir <- here("data", "derived", "analysis_inputs", "environment")
audit_dir <- here("data", "derived", "analysis_inputs", "audit")
feature_dir <- here("data", "derived", "analysis_inputs", "fticr")
molecular_dir <- here("data", "derived", "fticr_2016")

# Column positions in the FT-ICR workbook: feature descriptions, 60 sediment
# sites, and two laboratory standards.
description_columns <- 1:14
site_columns <- 15:74
standard_columns <- 75:76
description_headers <- c(
  "Measured Ionic Mass (m/z)", "C", "H", "O", "N", "C13", "S", "P",
  "Na", "El_comp", "Class", "NeutralMass", "Error_ppm", "Candidates"
)
description_names <- c(
  "measured_mz", "carbon_count", "hydrogen_count", "oxygen_count",
  "nitrogen_count", "c13_indicator", "sulfur_count", "phosphorus_count",
  "sodium_count", "elemental_composition_source",
  "molecular_class_source", "neutral_mass", "mass_error_ppm",
  "candidate_count"
)
column_types <- c(rep("numeric", 9), "text", "text", rep("numeric", 65))

# A feature is kept if its mass is in range, it is not a 13C isotope peak, it
# has an assigned formula, and it was detected in enough of the 60 sites.
minimum_mass <- 200
maximum_mass <- 900
maximum_c13_indicator <- 0
minimum_detected_sites <- 2

# Compound classes named in the workbook; their original rules are unknown.
class_order <- c("Lipid", "Protein", "AminoSugar", "Carb", "Lignin", "Tannin",
  "ConHC", "UnsatHC", "Other")

for (directory in c(environment_dir, audit_dir, feature_dir, molecular_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# 2. Read the source tables ----------------------------------------------------
read_source_csv <- function(path) {
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
    na.strings = c("", "NA", "NaN"), strip.white = FALSE)
}
variables <- read_source_csv(variable_path)
master <- read_source_csv(environment_path)
stopifnot(all(variables$source_column %in% names(master)))
# The row of the source CSV, counting the header.
master$source_row <- seq_len(nrow(master)) + 1L
master_key <- paste(master[["Site Code"]], master[["Sample Type"]], sep = "::")

manifest <- read_source_csv(manifest_path)
manifest <- manifest[manifest$include, ]
manifest_key <- paste(manifest$site_code, manifest$sample_type, sep = "::")

# match() takes the first of duplicated keys without warning. Rows with no site
# code are blank lines in the source file and the soil of unresolved origin.
stopifnot(
  !anyDuplicated(master_key[!is.na(master[["Site Code"]])]),
  !anyDuplicated(manifest_key[!is.na(manifest$site_code)])
)

workbook <- suppressMessages(read_xlsx(fticr_path, col_types = column_types,
  .name_repair = "minimal"))
# The columns are read by position, so stop if the workbook's layout changes.
stopifnot(
  ncol(workbook) == 76,
  identical(names(workbook)[description_columns], description_headers)
)
fticr_sites <- names(workbook)[site_columns]
stopifnot(!anyDuplicated(fticr_sites))

# 3. Match the molecular sites to the sequenced samples ------------------------
# Of the 60 sites with an FT-ICR profile, 44 also have a sediment library and a
# complete set of environmental records.
crosswalk <- data.frame(fticr_source_column = site_columns, site_code = fticr_sites)
crosswalk$sediment_sample_id <- manifest$sample_id[
  match(paste(fticr_sites, "stream sediment", sep = "::"), manifest_key)]
crosswalk$hyporheic_sample_id <- manifest$sample_id[
  match(paste(fticr_sites, "hyporheic water", sep = "::"), manifest_key)]
crosswalk$stream_master_row <- master$source_row[
  match(paste(fticr_sites, "Stream", sep = "::"), master_key)]
crosswalk$hyporheic_master_row <- master$source_row[
  match(paste(fticr_sites, "Hyporheic", sep = "::"), master_key)]
crosswalk$sediment_master_row <- master$source_row[
  match(paste(fticr_sites, "Sediment", sep = "::"), master_key)]
has_sediment <- !is.na(crosswalk$sediment_sample_id)
has_records <- !is.na(crosswalk$stream_master_row) &
  !is.na(crosswalk$hyporheic_master_row) & !is.na(crosswalk$sediment_master_row)
crosswalk$in_sediment_44 <- has_sediment & has_records
stopifnot(nrow(crosswalk) == 60, sum(crosswalk$in_sediment_44) == 44)
write.csv(crosswalk, file.path(audit_dir, "sediment_site_crosswalk.csv"),
  row.names = FALSE, na = "")

# Samples and sites that fall out of the paired tables, and why.
sediment_sites <- manifest$site_code[manifest$sample_type == "stream sediment"]
issues <- rbind(
  data.frame(
    issue_type = "FTICR_SITE_WITHOUT_SEDIMENT_SEQUENCE",
    site_code = crosswalk$site_code[!has_sediment],
    detail = "Retained in the 60-site FT-ICR table; excluded from the paired sediment table."
  ),
  data.frame(
    issue_type = "SEDIMENT_SEQUENCE_WITHOUT_FTICR_SITE",
    site_code = setdiff(sediment_sites, fticr_sites),
    detail = "Retained in microbial-only analyses; excluded from the paired sediment table."
  ),
  data.frame(
    issue_type = "SOIL_SAMPLE_WITH_UNRESOLVED_LOCATION",
    site_code = manifest$sample_id[manifest$sample_type == "terrestrial soil" &
      is.na(manifest$site_code)],
    detail = "Retained as a regional soil source-pool sample with unresolved location."
  )
)
write.csv(issues, file.path(audit_dir, "crosswalk_issues.csv"), row.names = FALSE, na = "")

# 4. Environmental tables ------------------------------------------------------
# One row per site. Each variable comes from the record of one sample type at
# that site, as listed in config/environment_variables.csv.
environment_table <- function(site_codes) {
  result <- data.frame(site_code = site_codes)
  for (i in seq_len(nrow(variables))) {
    key <- paste(site_codes, variables$source_sample_type[i], sep = "::")
    values <- master[[variables$source_column[i]]]
    result[[variables$analysis_column[i]]] <- values[match(key, master_key)]
  }
  result
}

# The 52 sites with a sequenced sediment or porewater sample. The survey is
# unbalanced, so a site can lack one of the two.
aquatic <- manifest[manifest$sample_type %in% c("hyporheic water", "stream sediment"), ]
aquatic_sites <- unique(aquatic$site_code)
aquatic_index <- data.frame(site_code = aquatic_sites)
aquatic_index$hyporheic_sample_id <- manifest$sample_id[
  match(paste(aquatic_sites, "hyporheic water", sep = "::"), manifest_key)]
aquatic_index$sediment_sample_id <- manifest$sample_id[
  match(paste(aquatic_sites, "stream sediment", sep = "::"), manifest_key)]
aquatic_index$fticr_source_column <- crosswalk$fticr_source_column[
  match(aquatic_sites, crosswalk$site_code)]
aquatic_index$has_fticr_profile <- !is.na(aquatic_index$fticr_source_column)
environment_aquatic <- cbind(aquatic_index, environment_table(aquatic_sites)[-1])

# The 60 sites with an FT-ICR profile, and the 44 matched to sediment samples.
environment_60 <- cbind(crosswalk, environment_table(crosswalk$site_code)[-1])
environment_44 <- environment_60[environment_60$in_sediment_44, ]
write.csv(environment_aquatic, file.path(environment_dir, "aquatic_site_environment.csv"),
  row.names = FALSE, na = "")
write.csv(environment_60, file.path(environment_dir, "fticr_60_site_environment.csv"),
  row.names = FALSE, na = "")
write.csv(environment_44, file.path(environment_dir, "sediment_44_environment.csv"),
  row.names = FALSE, na = "")

# How many sites have each variable.
missingness <- variables[c("analysis_column", "source_sample_type", "source_column",
  "predictor_block")]
missingness$observed_of_52_aquatic_sites <-
  colSums(!is.na(environment_aquatic[variables$analysis_column]))
missingness$observed_of_44_molecular_sites <-
  colSums(!is.na(environment_44[variables$analysis_column]))
write.csv(missingness, file.path(audit_dir, "environment_missingness.csv"),
  row.names = FALSE, na = "")

# 5. Filter the FT-ICR features ------------------------------------------------
# Features are named by their row in the workbook.
features <- data.frame(
  peak_id = sprintf("FTICR_%05d", seq_len(nrow(workbook))),
  source_workbook_row = seq_len(nrow(workbook)) + 1L,
  setNames(workbook[description_columns], description_names)
)
intensity <- t(as.matrix(workbook[site_columns]))
colnames(intensity) <- features$peak_id

features$detected_site_count <- colSums(intensity > 0, na.rm = TRUE)
features$within_mass_range <- features$measured_mz >= minimum_mass &
  features$measured_mz <= maximum_mass
features$c13_allowed <- !is.na(features$c13_indicator) &
  features$c13_indicator <= maximum_c13_indicator
features$detected_in_minimum_sites <- features$detected_site_count >= minimum_detected_sites
features$formula_assigned <- !is.na(features$carbon_count) & features$carbon_count > 0
features$included <- features$within_mass_range & features$c13_allowed &
  features$detected_in_minimum_sites & features$formula_assigned
# The numbers of raw and retained features are quoted in the text.
stopifnot(nrow(features) == 33741, sum(features$included) == 4760)
write.csv(features, gzfile(file.path(feature_dir, "fticr_features.csv.gz")),
  row.names = FALSE, na = "")

passed_mass <- features$within_mass_range
passed_c13 <- passed_mass & features$c13_allowed
passed_sites <- passed_c13 & features$detected_in_minimum_sites
filter_log <- data.frame(
  step = c(
    "raw_features", "mass_200_to_900", "then_c13_indicator_zero",
    "then_detected_in_at_least_2_sites", "then_formula_assigned_carbon_count_gt_zero"
  ),
  retained_features = c(nrow(features), sum(passed_mass), sum(passed_c13),
    sum(passed_sites), sum(features$included))
)
write.csv(filter_log, file.path(audit_dir, "fticr_filter_log.csv"), row.names = FALSE)

# Detected features and summed intensity at each site, before and after the
# filter. Intensity is a diagnostic, not a concentration.
retained <- intensity[, features$included]
site_summary <- data.frame(
  site_code = rownames(intensity),
  detected_raw_features = rowSums(intensity > 0, na.rm = TRUE),
  total_raw_intensity = rowSums(intensity, na.rm = TRUE),
  detected_primary_features = rowSums(retained > 0, na.rm = TRUE),
  total_primary_intensity = rowSums(retained, na.rm = TRUE)
)
write.csv(site_summary, file.path(audit_dir, "fticr_site_summary.csv"), row.names = FALSE)

# 6. Molecular tables for the 44 sediment sites --------------------------------
# Presence or absence of every retained feature.
detected <- retained[environment_44$site_code, ] > 0
presence_absence <- data.frame(site_code = rownames(detected), 1L * detected)
write.csv(presence_absence, file.path(molecular_dir, "sediment_44_presence_absence.csv"),
  row.names = FALSE)

# Fraction of each site's detected features in each compound class. A class
# missing from class_order would silently drop out of the fractions.
feature_class <- features$molecular_class_source[features$included]
stopifnot(all(feature_class %in% class_order))
class_rows <- list()
for (source_class in class_order) {
  in_class <- feature_class == source_class
  class_rows[[source_class]] <- data.frame(
    site_code = rownames(detected),
    source_class = source_class,
    fraction_detected = rowSums(detected[, in_class, drop = FALSE]) / rowSums(detected)
  )
}
class_fractions <- do.call(rbind, class_rows)
write.csv(class_fractions, file.path(molecular_dir, "sediment_44_class_fractions.csv"),
  row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(audit_dir, "session_info.txt"))
message("Site tables: ", nrow(environment_aquatic), " sequenced stream sites; ",
  nrow(environment_44), " sediment sites with ", sum(features$included),
  " molecular features.")
