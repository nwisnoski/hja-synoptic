#!/usr/bin/env Rscript

library(here)

# 1. Settings and shared source-column definitions.
source(here("analysis", "preparation", "environment", "config.R"), local = TRUE)
source(here("analysis", "preparation", "environment", "helpers.R"), local = TRUE)
output_root <- prep_config$paths$output_root

# 2. Read inputs.
audit_dir <- file.path(output_root, "audit")
source_dir <- file.path(output_root, "source_pools")
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

dada2_dir <- prep_config$paths$dada2_output
completion_marker <- file.path(dada2_dir, "session_info.txt")
if (!file.exists(completion_marker)) {
  stop(
    "DADA2 completion marker is absent: ", completion_marker,
    ". This script will not read partial DADA2 output.",
    call. = FALSE
  )
}
manifest <- read_source_csv(prep_config$paths$sample_manifest)
soil_raw <- read_source_csv(prep_config$paths$soil_metadata)
asv_data <- read_source_csv(file.path(dada2_dir, "asv_count_table.csv"))
assert_columns(asv_data, "sample_id", "DADA2 ASV table")
assert_unique_key(asv_data$sample_id, "DADA2 ASV table")

# 3. Index the regional soil pool.
soil_manifest <- manifest[
  manifest$include & !manifest$is_control & manifest$sample_type == "terrestrial soil",
  ,
  drop = FALSE
]
soil_asv_rows <- match(soil_manifest$sample_id, asv_data$sample_id)
soil_asv <- as.matrix(
  asv_data[soil_asv_rows, setdiff(names(asv_data), "sample_id"), drop = FALSE]
)
storage.mode(soil_asv) <- "numeric"
rownames(soil_asv) <- soil_manifest$sample_id

# 4. Join soil metadata without assigning unresolved locations.
soil_metadata <- soil_manifest
soil_match <- match(soil_metadata$site_code, soil_raw[["Site.Code"]])
for (column in names(soil_raw)) {
  soil_metadata[[paste0("soil_", column)]] <- soil_raw[[column]][soil_match]
}
soil_metadata$source_pool_role <- ifelse(
  soil_metadata$mapping_status == "MATCHED",
  "regional terrestrial source pool",
  "regional terrestrial source pool; location unresolved"
)
soil_metadata$comparison_warning <-
  "Regional soil context only; not spatially paired to aquatic site_code."

# 5. Write the soil-pool inputs and verify sample coverage.
write_audit_csv(
  soil_metadata,
  file.path(source_dir, "regional_soil_sample_metadata.csv")
)
saveRDS(soil_asv, file.path(source_dir, "regional_soil_asv_counts.rds"))
write_matrix_csv_gz(
  soil_asv, "sample_id",
  file.path(source_dir, "regional_soil_asv_counts.csv.gz")
)
stopifnot(
  !anyNA(soil_asv_rows),
  nrow(soil_manifest) == 15L,
  sum(soil_manifest$mapping_status == "MATCHED") == 14L
)
capture_session(file.path(audit_dir, "session_info_source_pools.txt"))
message("Regional soil-pool tables complete.")
