# Read quality profiles for the libraries DADA2 processes, as the evidence for
# the truncation lengths in config/dada2_run_config.csv. For each sequencing
# run this draws profiles of individual libraries spaced through the run and an
# aggregate profile over every library, and tabulates quality by cycle.
# check_truncation.R tests read retention at candidate truncation lengths.
library(here)
library(dada2)
library(ggplot2)

# 1. Settings ------------------------------------------------------------------
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
output_dir <- here("results", "dada2_2016_inscope")

# Libraries drawn individually per run, spaced through the run in sample-ID
# order so the review is not limited to the first files.
samples_per_run <- 12

# 2. Libraries ------------------------------------------------------------------
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
manifest <- manifest[manifest$include, ]
manifest <- manifest[order(manifest$run_id, manifest$sample_id), ]
manifest$forward_file <- here(manifest$forward_path)
manifest$reverse_file <- here(manifest$reverse_path)
run_ids <- unique(manifest$run_id)

# 3. Profiles of individual libraries -------------------------------------------
selected_libraries <- list()
for (run_id in run_ids) {
  in_run <- manifest[manifest$run_id == run_id, ]
  picks <- unique(round(seq(1, nrow(in_run), length.out = samples_per_run)))
  selected <- in_run[picks, ]

  run_dir <- file.path(output_dir, "runs", run_id)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  pdf(file.path(run_dir, "quality_profiles_input.pdf"), width = 9, height = 6)
  for (i in seq_len(nrow(selected))) {
    forward_plot <- plotQualityProfile(selected$forward_file[i]) +
      ggtitle(paste(selected$sample_id[i], "forward"))
    reverse_plot <- plotQualityProfile(selected$reverse_file[i]) +
      ggtitle(paste(selected$sample_id[i], "reverse"))
    print(forward_plot)
    print(reverse_plot)
  }
  dev.off()

  selected_libraries[[run_id]] <- data.frame(
    run_id = run_id,
    sample_id = selected$sample_id,
    forward_path = selected$forward_path,
    reverse_path = selected$reverse_path,
    stringsAsFactors = FALSE
  )
}
selected_libraries <- do.call(rbind, selected_libraries)
write.csv(selected_libraries, file.path(output_dir, "quality_profile_samples.csv"),
  row.names = FALSE)

# 4. Aggregate profile over every library in each run ---------------------------
# plotQualityProfile(aggregate = TRUE) sums base counts by cycle and quality
# score across files; the mean and quartiles at each cycle come from those
# counts.
score_quantile <- function(score, count, q) {
  ordered <- order(score)
  cumulative_share <- cumsum(count[ordered]) / sum(count)
  score[ordered][which(cumulative_share >= q)[1]]
}

quality_by_cycle <- list()
for (run_id in run_ids) {
  in_run <- manifest[manifest$run_id == run_id, ]
  run_dir <- file.path(output_dir, "runs", run_id)
  pdf(file.path(run_dir, "quality_profiles_aggregate.pdf"), width = 9, height = 6)
  for (direction in c("forward", "reverse")) {
    if (direction == "forward") {
      files <- in_run$forward_file
    } else {
      files <- in_run$reverse_file
    }
    profile <- plotQualityProfile(files, aggregate = TRUE) +
      ggtitle(paste(run_id, direction, "aggregate"))
    print(profile)

    counts <- profile$data
    for (cycle in sort(unique(counts$Cycle))) {
      at_cycle <- counts[counts$Cycle == cycle, ]
      quality_by_cycle[[length(quality_by_cycle) + 1]] <- data.frame(
        run_id = run_id,
        direction = direction,
        libraries = length(files),
        cycle = cycle,
        bases = sum(at_cycle$Count),
        mean_quality = weighted.mean(at_cycle$Score, at_cycle$Count),
        q25_quality = score_quantile(at_cycle$Score, at_cycle$Count, 0.25),
        median_quality = score_quantile(at_cycle$Score, at_cycle$Count, 0.50),
        q75_quality = score_quantile(at_cycle$Score, at_cycle$Count, 0.75),
        share_below_q20 = sum(at_cycle$Count[at_cycle$Score < 20]) / sum(at_cycle$Count),
        stringsAsFactors = FALSE
      )
    }
  }
  dev.off()
}
quality_by_cycle <- do.call(rbind, quality_by_cycle)
write.csv(quality_by_cycle, file.path(output_dir, "quality_by_cycle.csv"),
  row.names = FALSE)
