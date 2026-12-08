#!/usr/bin/env Rscript

# Create input quality profiles before the long DADA2 run, as evidence for the
# truncation lengths in config/dada2_run_config.csv. Two outputs per run:
# profiles of individual samples spaced across the run (so the review is not
# biased toward the first FASTQ files) and an aggregate profile over every
# included library. check_truncation.R tests read retention at candidate
# truncation lengths.

parse_args <- function(args) {
  values <- list(
    project_root = ".",
    manifest = "data/derived/hja_2016_sample_manifest.csv",
    output = "results/dada2_2016_inscope",
    samples_per_run = 12L
  )
  flags <- c(
    "--project-root" = "project_root",
    "--manifest" = "manifest",
    "--output" = "output",
    "--samples-per-run" = "samples_per_run"
  )
  i <- 1L
  while (i <= length(args)) {
    flag <- args[[i]]
    if (!flag %in% names(flags) || i == length(args)) {
      stop("Unknown or incomplete argument: ", flag, call. = FALSE)
    }
    values[[flags[[flag]]]] <- args[[i + 1L]]
    i <- i + 2L
  }
  values$samples_per_run <- as.integer(values$samples_per_run)
  if (is.na(values$samples_per_run) || values$samples_per_run < 1L) {
    stop("--samples-per-run must be a positive integer.", call. = FALSE)
  }
  values
}

is_absolute <- function(path) grepl("^(/|[A-Za-z]:[/\\\\])", path)
under_root <- function(path, root) {
  if (is_absolute(path)) path else file.path(root, path)
}
as_flag <- function(x) {
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "YES", "Y", "1")
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
if (!requireNamespace("dada2", quietly = TRUE)) {
  stop("The Bioconductor package dada2 is required.", call. = FALSE)
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("The CRAN package ggplot2 is required.", call. = FALSE)
}

root <- normalizePath(args$project_root, mustWork = TRUE)
manifest_path <- under_root(args$manifest, root)
output_dir <- under_root(args$output, root)
if (!file.exists(manifest_path)) {
  stop("Missing manifest: ", manifest_path, call. = FALSE)
}

manifest <- read.csv(
  manifest_path,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
required <- c("sample_id", "run_id", "forward_path", "reverse_path", "include")
if (!all(required %in% names(manifest))) {
  stop(
    "Manifest is missing: ",
    paste(setdiff(required, names(manifest)), collapse = ", "),
    call. = FALSE
  )
}
manifest <- manifest[as_flag(manifest$include), , drop = FALSE]
manifest$forward_file <- vapply(
  manifest$forward_path,
  under_root,
  root = root,
  FUN.VALUE = character(1)
)
manifest$reverse_file <- vapply(
  manifest$reverse_path,
  under_root,
  root = root,
  FUN.VALUE = character(1)
)
missing_fastqs <- unique(c(
  manifest$forward_file[!file.exists(manifest$forward_file)],
  manifest$reverse_file[!file.exists(manifest$reverse_file)]
))
if (length(missing_fastqs)) {
  stop("Missing FASTQ file(s): ", paste(missing_fastqs, collapse = ", "), call. = FALSE)
}

selected_rows <- list()
for (run_id in unique(manifest$run_id)) {
  run_samples <- manifest[manifest$run_id == run_id, , drop = FALSE]
  run_samples <- run_samples[order(run_samples$sample_id), , drop = FALSE]
  n_select <- min(args$samples_per_run, nrow(run_samples))
  selected_index <- unique(as.integer(round(seq(
    1,
    nrow(run_samples),
    length.out = n_select
  ))))
  selected <- run_samples[selected_index, , drop = FALSE]
  run_dir <- file.path(output_dir, "runs", run_id)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(run_dir, "quality_profiles_input.pdf")

  grDevices::pdf(pdf_path, width = 9, height = 6, onefile = TRUE)
  for (i in seq_len(nrow(selected))) {
    print(
      dada2::plotQualityProfile(selected$forward_file[[i]]) +
        ggplot2::ggtitle(paste(selected$sample_id[[i]], "forward"))
    )
    print(
      dada2::plotQualityProfile(selected$reverse_file[[i]]) +
        ggplot2::ggtitle(paste(selected$sample_id[[i]], "reverse"))
    )
  }
  grDevices::dev.off()

  selected_rows[[run_id]] <- data.frame(
    run_id = run_id,
    sample_id = selected$sample_id,
    forward_path = selected$forward_path,
    reverse_path = selected$reverse_path,
    quality_pdf = file.path(
      args$output,
      "runs",
      run_id,
      "quality_profiles_input.pdf"
    ),
    stringsAsFactors = FALSE
  )
  message("Wrote ", normalizePath(pdf_path))
}

quality_index <- do.call(rbind, selected_rows)
rownames(quality_index) <- NULL
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(
  quality_index,
  file.path(output_dir, "quality_profile_samples.csv"),
  row.names = FALSE,
  na = ""
)

# Aggregate quality over every included library in each run. dada2 sums the
# base counts by cycle and quality score across files; the mean and quartiles
# of the score at each cycle are computed from those counts.
quantile_from_counts <- function(score, count, q) {
  ordered <- order(score)
  score <- score[ordered]
  count <- count[ordered]
  score[which(cumsum(count) / sum(count) >= q)[1]]
}

cycle_rows <- list()
for (run_id in unique(manifest$run_id)) {
  run_samples <- manifest[manifest$run_id == run_id, , drop = FALSE]
  run_dir <- file.path(output_dir, "runs", run_id)
  pdf_path <- file.path(run_dir, "quality_profiles_aggregate.pdf")
  grDevices::pdf(pdf_path, width = 9, height = 6, onefile = TRUE)
  for (direction in c("forward", "reverse")) {
    if (direction == "forward") {
      files <- run_samples$forward_file
    } else {
      files <- run_samples$reverse_file
    }
    profile <- dada2::plotQualityProfile(files, aggregate = TRUE) +
      ggplot2::ggtitle(paste(run_id, direction, "aggregate"))
    print(profile)

    counts <- profile$data
    for (cycle in sort(unique(counts$Cycle))) {
      at_cycle <- counts[counts$Cycle == cycle, , drop = FALSE]
      cycle_rows[[length(cycle_rows) + 1L]] <- data.frame(
        run_id = run_id,
        direction = direction,
        libraries = length(files),
        cycle = cycle,
        bases = sum(at_cycle$Count),
        mean_quality = sum(at_cycle$Score * at_cycle$Count) / sum(at_cycle$Count),
        q25_quality = quantile_from_counts(at_cycle$Score, at_cycle$Count, 0.25),
        median_quality = quantile_from_counts(at_cycle$Score, at_cycle$Count, 0.50),
        q75_quality = quantile_from_counts(at_cycle$Score, at_cycle$Count, 0.75),
        share_below_q20 = sum(at_cycle$Count[at_cycle$Score < 20]) /
          sum(at_cycle$Count),
        stringsAsFactors = FALSE
      )
    }
  }
  grDevices::dev.off()
  message("Wrote ", normalizePath(pdf_path))
}
cycle_quality <- do.call(rbind, cycle_rows)
write.csv(
  cycle_quality,
  file.path(output_dir, "quality_by_cycle.csv"),
  row.names = FALSE
)

message(
  "\nQuality review is ready. Inspect every PDF before running dada2_pipeline.R."
)
