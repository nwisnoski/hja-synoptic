# Infer exact 16S V4 amplicon sequence variants (ASVs) with DADA2 and assign
# SILVA taxonomy. Each sequencing run (one per plate) is filtered, learns its
# own error model, and is denoised on its own, because error rates differ
# between runs. The runs' sequence tables are then merged before chimeras are
# removed, so a chimera is judged against parents from both runs. Runs on the
# cluster through analysis/cluster/run_dada2.sh.
library(here)
library(dada2)

# 1. Settings ------------------------------------------------------------------
test_run <- FALSE
manifest_path <- here("data", "derived", "hja_2016_sample_manifest.csv")
run_config_path <- here("config", "dada2_run_config.csv")
genus_reference <- here("reference", "silva_nr99_v138.2_toGenus_trainset.fa.gz")
species_reference <- here("reference", "silva_v138.2_assignSpecies.fa.gz")
output_dir <- here("results", "dada2_2016_inscope")
seed <- 2016

# The worker count describes the machine, not the analysis.
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))

# 2. Libraries and run settings -------------------------------------------------
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
manifest <- manifest[manifest$include, ]
manifest <- manifest[order(manifest$run_id, manifest$sample_id), ]
run_config <- read.csv(run_config_path, stringsAsFactors = FALSE)
run_ids <- unique(manifest$run_id)

if (test_run) {
  # Four libraries per run, spaced through the run, written to a separate
  # folder that is not tracked.
  test_ids <- character()
  for (run_id in run_ids) {
    in_run <- manifest$sample_id[manifest$run_id == run_id]
    test_ids <- c(test_ids, in_run[round(seq(1, length(in_run), length.out = 4))])
  }
  manifest <- manifest[manifest$sample_id %in% test_ids, ]
  output_dir <- here("results", "dada2_2016_inscope_test")
}

# A run without a row in the configuration would otherwise get NA settings.
stopifnot(all(run_ids %in% run_config$run_id))

# A completed run is never overwritten; rerunning needs a new output folder.
stopifnot(!file.exists(file.path(output_dir, "sequence_table_asv.rds")))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(manifest, file.path(output_dir, "manifest_used.csv"), row.names = FALSE, na = "")
write.csv(run_config, file.path(output_dir, "run_config_used.csv"), row.names = FALSE)
workflow_versions <- data.frame(
  parameter = c("random_seed", "dada2_version", "r_version"),
  value = c(seed, as.character(packageVersion("dada2")), R.version.string)
)
write.csv(workflow_versions, file.path(output_dir, "workflow_versions.csv"), row.names = FALSE)

# Error learning draws libraries in random order, so the seed fixes the result.
set.seed(seed)

# 3. Denoise each run -----------------------------------------------------------
run_tables <- list()
run_tracking <- list()
for (run_id in run_ids) {
  message("Processing ", run_id)
  in_run <- manifest[manifest$run_id == run_id, ]
  settings <- run_config[run_config$run_id == run_id, ]
  run_dir <- file.path(output_dir, "runs", run_id)
  dir.create(file.path(run_dir, "filtered"), recursive = TRUE, showWarnings = FALSE)

  # Filter: truncate reads where quality declines, then drop reads with more
  # expected errors than allowed, any ambiguous base, or a PhiX match.
  forward_raw <- here(in_run$forward_path)
  reverse_raw <- here(in_run$reverse_path)
  forward_filtered <- file.path(run_dir, "filtered", paste0(in_run$sample_id, "_F_filt.fastq.gz"))
  reverse_filtered <- file.path(run_dir, "filtered", paste0(in_run$sample_id, "_R_filt.fastq.gz"))
  names(forward_filtered) <- in_run$sample_id
  names(reverse_filtered) <- in_run$sample_id
  filter_counts <- filterAndTrim(
    fwd = forward_raw,
    filt = forward_filtered,
    rev = reverse_raw,
    filt.rev = reverse_filtered,
    trimLeft = c(settings$trim_left_f, settings$trim_left_r),
    truncLen = c(settings$trunc_len_f, settings$trunc_len_r),
    maxEE = c(settings$max_ee_f, settings$max_ee_r),
    truncQ = settings$trunc_q,
    minLen = settings$min_len,
    maxN = settings$max_n,
    rm.phix = settings$rm_phix,
    compress = TRUE,
    multithread = cores
  )
  filter_tracking <- data.frame(
    reads.in = filter_counts[, "reads.in"],
    reads.out = filter_counts[, "reads.out"],
    sample_id = in_run$sample_id,
    row.names = NULL
  )
  write.csv(filter_tracking, file.path(run_dir, "filter_tracking.csv"), row.names = FALSE)

  # A library with no reads left has no filtered file, so it is dropped here
  # and stays visible in filter_tracking.csv.
  kept <- filter_tracking$sample_id[filter_tracking$reads.out > 0]
  forward_filtered <- forward_filtered[kept]
  reverse_filtered <- reverse_filtered[kept]

  # Learn the run's error rates, separately for forward and reverse reads.
  error_forward <- learnErrors(forward_filtered, multithread = cores, randomize = TRUE)
  error_reverse <- learnErrors(reverse_filtered, multithread = cores, randomize = TRUE)
  saveRDS(error_forward, file.path(run_dir, "error_model_forward.rds"))
  saveRDS(error_reverse, file.path(run_dir, "error_model_reverse.rds"))
  pdf(file.path(run_dir, "error_models.pdf"), width = 9, height = 6)
  print(plotErrors(error_forward, nominalQ = TRUE))
  print(plotErrors(error_reverse, nominalQ = TRUE))
  dev.off()

  # Denoise each direction, then merge read pairs into full amplicons.
  # Pseudo-pooling shares rare variants across libraries within the run.
  pool <- settings$pool
  if (pool %in% c("TRUE", "FALSE")) {
    pool <- as.logical(pool)
  }
  dada_forward <- dada(forward_filtered, err = error_forward, pool = pool, multithread = cores)
  dada_reverse <- dada(reverse_filtered, err = error_reverse, pool = pool, multithread = cores)
  merged_pairs <- mergePairs(
    dada_forward,
    forward_filtered,
    dada_reverse,
    reverse_filtered,
    minOverlap = settings$min_overlap,
    maxMismatch = settings$max_mismatch,
    verbose = TRUE
  )
  run_table <- makeSequenceTable(merged_pairs)
  saveRDS(run_table, file.path(run_dir, "sequence_table_prechimera.rds"))
  run_tables[[run_id]] <- run_table

  # Reads remaining after each step, per library.
  count_reads <- function(x) sum(getUniques(x))
  tracking <- data.frame(
    sample_id = kept,
    run_id = run_id,
    input = filter_tracking$reads.in[match(kept, filter_tracking$sample_id)],
    filtered = filter_tracking$reads.out[match(kept, filter_tracking$sample_id)],
    denoised_forward = sapply(dada_forward, count_reads),
    denoised_reverse = sapply(dada_reverse, count_reads),
    merged = sapply(merged_pairs, count_reads),
    row.names = NULL
  )
  write.csv(tracking, file.path(run_dir, "read_tracking_prechimera.csv"), row.names = FALSE)
  run_tracking[[run_id]] <- tracking
}

# 4. Merge runs and remove chimeras ---------------------------------------------
# Identical sequences from the two runs are the same ASV; a chimera is a
# sequence better explained as a join of two more abundant parents.
sequence_table <- mergeSequenceTables(tables = run_tables, tryRC = FALSE)
saveRDS(sequence_table, file.path(output_dir, "sequence_table_all_prechimera.rds"))
nonchimeric <- removeBimeraDenovo(
  sequence_table,
  method = "consensus",
  multithread = cores,
  verbose = TRUE
)

tracking <- do.call(rbind, run_tracking)
tracking$nonchim <- rowSums(nonchimeric)[tracking$sample_id]
# Every library tracked through denoising must have a row in the final table,
# or its final count above would be NA.
stopifnot(setequal(rownames(nonchimeric), tracking$sample_id))
tracking <- tracking[order(tracking$sample_id), ]
write.csv(tracking, file.path(output_dir, "read_tracking.csv"), row.names = FALSE)

# 5. Name ASVs and save the tables ----------------------------------------------
# ASVs are numbered from most to least abundant, with ties broken by sequence.
abundance <- colSums(nonchimeric)
asv_order <- order(-abundance, colnames(nonchimeric))
nonchimeric <- nonchimeric[, asv_order, drop = FALSE]
sequences <- colnames(nonchimeric)
asv_ids <- sprintf("ASV_%06d", seq_along(sequences))
saveRDS(nonchimeric, file.path(output_dir, "sequence_table_asv.rds"))

asv_counts <- data.frame(sample_id = rownames(nonchimeric), nonchimeric, check.names = FALSE)
names(asv_counts) <- c("sample_id", asv_ids)
write.csv(asv_counts, file.path(output_dir, "asv_count_table.csv"), row.names = FALSE)

asv_sequences <- data.frame(
  asv_id = asv_ids,
  sequence = sequences,
  total_abundance = colSums(nonchimeric),
  sequence_length = nchar(sequences),
  row.names = NULL
)
write.csv(asv_sequences, file.path(output_dir, "asv_sequences.csv"), row.names = FALSE)
writeLines(paste0(">", asv_ids, "\n", sequences), file.path(output_dir, "asv_sequences.fasta"))

# 6. Assign taxonomy ------------------------------------------------------------
# Genus level with the naive Bayesian classifier, then species by exact match.
taxonomy <- assignTaxonomy(sequences, genus_reference, multithread = cores, tryRC = TRUE)
taxonomy <- addSpecies(taxonomy, species_reference, allowMultiple = TRUE)
# The taxonomy rows are matched to ASV IDs by position.
stopifnot(identical(rownames(taxonomy), sequences))
saveRDS(taxonomy, file.path(output_dir, "asv_taxonomy.rds"))
asv_taxonomy <- data.frame(asv_id = asv_ids, taxonomy, row.names = NULL)
write.csv(asv_taxonomy, file.path(output_dir, "asv_taxonomy.csv"), row.names = FALSE, na = "")

# 7. Sample metadata with read tracking -----------------------------------------
sample_tracking <- merge(manifest, tracking, by = c("sample_id", "run_id"), all.x = TRUE)
write.csv(sample_tracking, file.path(output_dir, "sample_metadata_and_read_tracking.csv"),
  row.names = FALSE, na = "")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
