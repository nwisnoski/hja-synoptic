#!/usr/bin/env Rscript

# Share of reads that pass the DADA2 filter at a grid of candidate truncation
# lengths, for every library DADA2 will process. Every other filter setting is
# read from the run configuration, so the row for the configured truncation
# reproduces the filter step of a DADA2 run. Each library and candidate pair is
# one task, so the largest libraries do not hold up the rest. Runs on the
# cluster through analysis/cluster/run_truncation_check.sh, or locally.

library(here)
library(parallel)

# 1. Settings ------------------------------------------------------------------
test_run <- FALSE
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
run_config_path <- here("config", "dada2_run_config.csv")
output_dir <- here("results", "dada2_2016_inscope")

# The merged V4 amplicon is about 253 bp, so every pair here overlaps by at
# least 107 bp and merging does not constrain the choice.
candidate_trunc_f <- c(250L, 240L, 230L, 220L)
candidate_trunc_r <- c(200L, 180L, 160L, 140L)

# The worker count describes the machine, not the analysis.
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))

# 2. Libraries and filter settings ---------------------------------------------
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
manifest <- manifest[manifest$include, , drop = FALSE]
manifest$forward_file <- here(manifest$forward_path)
manifest$reverse_file <- here(manifest$reverse_path)
manifest$forward_bytes <- file.size(manifest$forward_file)
# A missing FASTQ would otherwise show up only as a failed task.
stopifnot(!anyNA(manifest$forward_bytes), all(file.exists(manifest$reverse_file)))

run_config <- read.csv(run_config_path, stringsAsFactors = FALSE)
candidates <- expand.grid(
  trunc_len_f = candidate_trunc_f,
  trunc_len_r = candidate_trunc_r
)

if (test_run) {
  # The three smallest libraries in each run, two candidates, and a scratch
  # output directory.
  smallest <- character()
  for (run_id in unique(manifest$run_id)) {
    in_run <- manifest[manifest$run_id == run_id, , drop = FALSE]
    in_run <- in_run[order(in_run$forward_bytes), , drop = FALSE]
    smallest <- c(smallest, head(in_run$sample_id, 3))
  }
  manifest <- manifest[manifest$sample_id %in% smallest, , drop = FALSE]
  candidates <- candidates[c(2, 6), , drop = FALSE]
  output_dir <- file.path(tempdir(), "truncation_test")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 3. Design table: one row per library and candidate pair ----------------------
library_columns <- c(
  "sample_id", "run_id", "sample_type", "forward_file", "reverse_file",
  "forward_bytes"
)
tasks <- merge(manifest[library_columns], candidates, by = NULL)
# The candidates replace the configured truncation lengths.
filter_settings <- run_config[setdiff(names(run_config), c("trunc_len_f", "trunc_len_r"))]
tasks <- merge(tasks, filter_settings, by = "run_id")
# Start the largest libraries first so they finish alongside the small ones.
tasks <- tasks[order(-tasks$forward_bytes), , drop = FALSE]
rownames(tasks) <- NULL
message(nrow(tasks), " filter tasks on ", cores, " cores")

# 4. Filter each library at each candidate pair --------------------------------
# Filtered reads go to temporary files that are deleted once counted. A task
# that fails is kept as a flagged row rather than dropped.
start_time <- Sys.time()
results <- mclapply(
  seq_len(nrow(tasks)),
  function(i) {
    task <- tasks[i, ]
    filtered_f <- tempfile(fileext = "_F.fastq.gz")
    filtered_r <- tempfile(fileext = "_R.fastq.gz")
    counts <- tryCatch(
      dada2::filterAndTrim(
        task$forward_file,
        filtered_f,
        task$reverse_file,
        filtered_r,
        trimLeft = c(task$trim_left_f, task$trim_left_r),
        truncLen = c(task$trunc_len_f, task$trunc_len_r),
        maxEE = c(task$max_ee_f, task$max_ee_r),
        truncQ = task$trunc_q,
        minLen = task$min_len,
        maxN = task$max_n,
        rm.phix = task$rm_phix,
        compress = TRUE,
        multithread = FALSE,
        verbose = FALSE
      ),
      error = function(e) conditionMessage(e)
    )
    unlink(c(filtered_f, filtered_r))
    ran <- is.matrix(counts)
    data.frame(
      run_id = task$run_id,
      sample_id = task$sample_id,
      sample_type = task$sample_type,
      trunc_len_f = task$trunc_len_f,
      trunc_len_r = task$trunc_len_r,
      ran = ran,
      reads_in = if (ran) counts[1, "reads.in"] else NA_integer_,
      reads_out = if (ran) counts[1, "reads.out"] else NA_integer_,
      error = if (ran) NA_character_ else counts,
      stringsAsFactors = FALSE
    )
  },
  mc.cores = cores,
  mc.preschedule = FALSE
)
elapsed_minutes <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))

# 5. Save the per-library table and print a summary ----------------------------
retention <- do.call(rbind, results)
retention <- retention[order(
  retention$run_id,
  retention$sample_id,
  -retention$trunc_len_f,
  -retention$trunc_len_r
), , drop = FALSE]
write.csv(
  retention,
  file.path(output_dir, "truncation_candidates.csv"),
  row.names = FALSE
)

retention$share_out <- retention$reads_out / retention$reads_in
summary_table <- aggregate(
  share_out ~ run_id + trunc_len_f + trunc_len_r,
  data = retention,
  FUN = median
)
print(summary_table, row.names = FALSE)
message(
  "Failed tasks: ", sum(!retention$ran),
  "; elapsed minutes: ", round(elapsed_minutes, 1),
  "; wrote ", file.path(output_dir, "truncation_candidates.csv")
)
