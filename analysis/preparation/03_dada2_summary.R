# Read retention through the DADA2 steps, by library and by sequencing run, and
# the length distribution of the inferred ASVs. Flags are prompts for review,
# not exclusion rules; the 10,000-read threshold is applied in
# 04_microbial_tables.R.
library(here)

# 1. Settings ------------------------------------------------------------------
input_dir <- here("results", "dada2_2016_inscope")
qc_dir <- file.path(input_dir, "qc")

# Libraries that keep less than this share of their input reads are flagged.
min_final_retention <- 0.20

# 2. Read retention by library -------------------------------------------------
tracking <- read.csv(file.path(input_dir, "read_tracking.csv"), stringsAsFactors = FALSE)
asvs <- read.csv(file.path(input_dir, "asv_sequences.csv"), stringsAsFactors = FALSE)

tracking$filter_retention <- tracking$filtered / tracking$input
tracking$merge_retention <- tracking$merged / tracking$filtered
tracking$final_retention <- tracking$nonchim / tracking$input
tracking$qc_flag <- "OK"
tracking$qc_flag[tracking$final_retention < min_final_retention] <- "LOW_FINAL_RETENTION"
tracking$qc_flag[tracking$nonchim == 0] <- "NO_NONCHIMERIC_READS"

# 3. Read retention by run -----------------------------------------------------
run_summary <- list()
for (run_id in sort(unique(tracking$run_id))) {
  in_run <- tracking[tracking$run_id == run_id, ]
  run_summary[[run_id]] <- data.frame(
    run_id = run_id,
    samples = nrow(in_run),
    input_reads = sum(in_run$input),
    filtered_reads = sum(in_run$filtered),
    merged_reads = sum(in_run$merged),
    nonchim_reads = sum(in_run$nonchim),
    median_filter_retention = median(in_run$filter_retention),
    median_merge_retention = median(in_run$merge_retention),
    median_final_retention = median(in_run$final_retention),
    flagged_samples = sum(in_run$qc_flag != "OK")
  )
}
run_summary <- do.call(rbind, run_summary)
print(run_summary, row.names = FALSE)

# 4. ASV lengths ---------------------------------------------------------------
# The merged V4 amplicon is about 253 bp; other lengths are worth a look.
length_summary <- data.frame(
  sequence_length = sort(unique(asvs$sequence_length))
)
for (i in seq_len(nrow(length_summary))) {
  of_length <- asvs$sequence_length == length_summary$sequence_length[i]
  length_summary$asv_count[i] <- sum(of_length)
  length_summary$total_abundance[i] <- sum(asvs$total_abundance[of_length])
}

# 5. Save ----------------------------------------------------------------------
dir.create(qc_dir, showWarnings = FALSE)
write.csv(run_summary, file.path(qc_dir, "run_qc_summary.csv"), row.names = FALSE)
write.csv(tracking[order(tracking$qc_flag, tracking$sample_id), ],
  file.path(qc_dir, "sample_qc_flags.csv"), row.names = FALSE)
write.csv(length_summary, file.path(qc_dir, "asv_length_summary.csv"), row.names = FALSE)
