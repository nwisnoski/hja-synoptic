# Two FT-ICR tables for the 44 sediment sites, read by the figure scripts:
# the presence or absence of every retained feature, and the fraction of each
# site's detected features in each compound class.
library(here)
library(readr)
library(dplyr)
library(tidyr)

# 1. Settings ------------------------------------------------------------------
# The feature filter is in environment/config.R.
input_dir <- here("data", "derived", "analysis_inputs")
output_dir <- here("data", "derived", "fticr_2016")
presence_threshold <- 0
class_order <- c("Lipid", "Protein", "AminoSugar", "Carb", "Lignin", "Tannin",
  "ConHC", "UnsatHC", "Other")

# 2. Presence or absence of each feature ---------------------------------------
intensity <- readRDS(file.path(input_dir, "fticr", "fticr_site_by_peak_primary.rds"))
peaks <- read_csv(file.path(input_dir, "fticr", "fticr_peak_metadata.csv.gz"),
  show_col_types = FALSE)
environment <- read_csv(file.path(input_dir, "environment", "sediment_44_environment.csv"),
  col_types = cols(site_code = col_character()))

# Keep the 44 sediment sites, in the order of the environmental table.
detected <- intensity[environment$site_code, , drop = FALSE] > presence_threshold
presence_absence <- bind_cols(
  tibble(site_code = rownames(detected)),
  as_tibble(1L * detected)
)
write_csv(presence_absence, file.path(output_dir, "sediment_44_presence_absence.csv"))

# 3. Fraction of detected features in each compound class ----------------------
# These are the source file's classes; their original rules are unknown. A class
# missing from class_order would silently drop out of the fractions.
feature_class <- peaks$molecular_class_source[match(colnames(detected), peaks$peak_id)]
stopifnot(all(feature_class %in% class_order))
class_fractions <- matrix(0, nrow(detected), length(class_order),
  dimnames = list(rownames(detected), class_order))
for (source_class in class_order) {
  in_class <- feature_class == source_class
  class_fractions[, source_class] <- rowSums(detected[, in_class, drop = FALSE]) /
    rowSums(detected)
}
class_table <- bind_cols(tibble(site_code = rownames(detected)),
  as_tibble(class_fractions)) %>%
  pivot_longer(-site_code, names_to = "source_class", values_to = "fraction_detected")
write_csv(class_table, file.path(output_dir, "sediment_44_class_fractions.csv"))
message("Molecular tables: ", nrow(detected), " sites, ", ncol(detected), " features.")
