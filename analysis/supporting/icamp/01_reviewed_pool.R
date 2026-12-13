# iCAMP community assembly processes for the 76 soil, porewater, and sediment
# communities, from one null model on their pooled regional ASV pool. When the
# completed result exists, the script only rewrites its tables and the
# supplementary figure of the 18 sites with both stream habitats; Figure 1C-D
# reads the same tables.
library(ape)
library(phangorn)
library(iCAMP)
library(here)
library(castor)
library(bigmemory)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
data_dir <- here("data", "derived", "soil_porewater_sediment_2016")
counts_file <- here("data", "derived", "microbial_diversity_2016", "asv_counts_10k.csv")
taxonomy_file <- here("data", "derived", "microbial_diversity_2016",
  "asv_metadata_screened.csv")
tree_file <- here("results", "phylogeny_2016", "asv_tree_screened_fasttree.nwk")
output_dir <- here("results", "icamp_2016", "reviewed_pool_castor")
pd_dir <- file.path(output_dir, "phylogenetic_distance")
figures_dir <- here("figures", "supplement", "icamp", "reviewed_pool")
rand_time <- 1000L
random_seed <- 2016L
nworker <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))
memory_gb <- 150
distance_block_size <- 256L
distance_tolerance <- 1e-8
required_icamp_version <- "1.9.1"
# This workflow always starts fresh randomizations. Do not load historical,
# sediment-only, or pilot checkpoints. Same-run recovery requires a separate
# audit.
temp_saved_file <- NULL
group_levels <- c("Headwater", "Downstream")
process_design <- tribble(
  ~process, ~code, ~label,
  "Heterogeneous.Selection", "HeS", "Heterogeneous selection",
  "Homogeneous.Selection", "HoS", "Homogeneous selection",
  "Dispersal.Limitation", "DL", "Dispersal limitation",
  "Homogenizing.Dispersal", "HD", "Homogenizing dispersal",
  "Drift.and.Others", "DR", "Drift and other processes"
)
process_labels <- setNames(process_design$label, process_design$process)
# Text sizes, panel sizes, and the exporter come from figure_style.R.
plot_theme <- figure_theme

# 2. Read the reviewed fixed-10K cohort and prune the master tree to it ---------
preparation_start <- proc.time()[["elapsed"]]
input_paths <- c(counts_file, taxonomy_file, tree_file)
input_checksums <- data.frame(
  input = sub(paste0(here(), "/"), "", input_paths, fixed = TRUE),
  md5 = unname(tools::md5sum(input_paths))
)
metadata <- read_csv(file.path(data_dir, "sample_metadata.csv"),
  col_types = cols(site_code = col_character()))
counts_table <- read_csv(input_paths[1], show_col_types = FALSE)
taxonomy <- read_csv(taxonomy_file, show_col_types = FALSE)
# Samples are rows of the community matrix in metadata order.
stopifnot(identical(names(counts_table)[-1], metadata$sample_id))
community <- t(as.matrix(counts_table[, -1]))
colnames(community) <- counts_table$asv_id
storage.mode(community) <- "integer"
rm(counts_table)

# Missing soil GPS and identity flags stay in the manifest; soils are a
# regional pool. keep.tip() would silently drop an ASV missing from the tree.
tree <- read.tree(tree_file)
stopifnot(all(colnames(community) %in% tree$tip.label))
# iCAMP cuts the tree into bins at (largest tip distance - ds) / 2 from the root,
# which matches the ds limit only when the root is the midpoint.
tree <- midpoint(keep.tip(tree, colnames(community)))
tree$node.label <- NULL
message("Read ", nrow(community), " samples and ", ncol(community),
  " ASVs in ", round(proc.time()[["elapsed"]] - preparation_start, 2),
  " seconds. Full distance matrix: ", round(8 * Ntip(tree)^2 / 1024^3, 2),
  " GiB before temporary copies.")

# Record the analytical identity before any expensive work. A completed run
# is reused only if this identity matches its manifest. Completed runs may be
# plotted with newer local packages; unfinished runs require matching versions.
# The null model uses only the sample IDs from the sample table, and those are
# listed under samples, so its other columns (such as network group) can change.
analysis_identity <- list(
  inputs = input_checksums,
  samples = rownames(community),
  asvs = colnames(community),
  tree_tips = tree$tip.label,
  randomizations = rand_time,
  seed = random_seed,
  phylo_metric = "bMPD",
  sig_index = "Confidence",
  phylo_rand_scale = "within.bin",
  taxa_rand_scale = "across.all",
  taxo_metric = "bray",
  bin_size = 24L,
  ds = 0.2,
  rooting = "midpoint after pruning",
  pool_weighting = "mean relative abundance across all 76 samples",
  icamp_version = required_icamp_version
)
inference_packages <- c("ape", "phangorn", "iCAMP", "castor", "bigmemory",
  "vegan", "parallel")
package_versions <- character(length(inference_packages))
names(package_versions) <- inference_packages
for (package in inference_packages) {
  package_versions[package] <- as.character(packageVersion(package))
}
inference_versions <- c(R = as.character(getRversion()), package_versions)
result_file <- file.path(output_dir, "icamp_result.rds")
manifest_file <- file.path(output_dir, "run_manifest.rds")
if (file.exists(manifest_file)) {
  saved_manifest <- readRDS(manifest_file)
  # The December 2026 manifest also holds a checksum of the whole sample table.
  saved_analysis <- saved_manifest$analysis
  saved_analysis$inputs <- filter(saved_analysis$inputs, input %in% input_checksums$input)
  stopifnot(identical(saved_analysis, analysis_identity))
  if (!file.exists(result_file)) {
    stopifnot(identical(saved_manifest$versions, inference_versions))
  }
} else if (dir.exists(output_dir) &&
    length(list.files(output_dir, all.files = FALSE))) {
  stop("Unidentified outputs exist. Preserve them and choose a fresh output directory.")
}

# 3. Run a fresh pooled null model only when no completed result exists -----------
if (!file.exists(result_file)) {
  stopifnot(as.character(packageVersion("iCAMP")) == required_icamp_version,
    is.finite(nworker), nworker >= 1L)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(pd_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir)
  pd_dir <- normalizePath(pd_dir)
  if (!file.exists(manifest_file)) {
    saveRDS(list(analysis = analysis_identity, versions = inference_versions), manifest_file)
  }
  write_csv(input_checksums, file.path(output_dir, "input_checksums.csv"))
  write_csv(metadata, file.path(output_dir, "pooled_samples.csv"), na = "")
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "inference_session_info.txt"))
  distance_inputs <- data.frame(
    input = c("asv_counts_10k.csv", basename(tree_file)),
    md5 = unname(tools::md5sum(c(counts_file, tree_file))),
    method = "castor branch-length tip distances; midpoint after pruning v1",
    versions = paste(inference_versions[c("ape", "phangorn", "castor", "bigmemory")], collapse = ";")
  )
  completion_file <- file.path(pd_dir, "distance_complete.csv")
  descriptor_file <- file.path(pd_dir, "pd.desc")
  taxon_file <- file.path(pd_dir, "pd.taxon.name.csv")
  distance_start <- Sys.time()

  if (file.exists(completion_file)) {
    saved_inputs <- read.csv(completion_file, stringsAsFactors = FALSE)
    saved_tips <- read.csv(taxon_file, stringsAsFactors = FALSE)$taxon
    if (!identical(saved_inputs, distance_inputs) ||
        !identical(saved_tips, tree$tip.label)) {
      stop("Distance inputs or tip order changed. Use a new distance directory.")
    }
    pd <- attach.big.matrix(descriptor_file)
    message("Reusing completed tip distances; checking the saved matrix.")
  } else {
    if (file.exists(descriptor_file) || file.exists(file.path(pd_dir, "pd.bin"))) {
      stop("An incomplete distance matrix exists in: ", pd_dir,
           ". Preserve it and choose a fresh directory; do not reuse it.")
    }
    message("Calculating branch-length distances for ", Ntip(tree), " ASVs.")
    distances <- get_all_pairwise_distances(
      tree, only_clades = seq_len(Ntip(tree)), as_edge_counts = FALSE
    )
    stopifnot(identical(dim(distances), c(Ntip(tree), Ntip(tree))))
    pd <- filebacked.big.matrix(
      nrow = Ntip(tree), ncol = Ntip(tree), type = "double",
      backingpath = pd_dir, backingfile = "pd.bin", descriptorfile = "pd.desc"
    )
    for (first in seq(1, Ntip(tree), by = distance_block_size)) {
      columns <- first:min(first + distance_block_size - 1, Ntip(tree))
      pd[, columns] <- distances[, columns, drop = FALSE]
    }
    flush(pd)
    write.csv(data.frame(taxon = tree$tip.label), taxon_file, row.names = TRUE)
    rm(distances)
    gc()
  }

  # Check the entire saved matrix in small blocks, not another full-size copy.
  stopifnot(all(dim(pd) == c(Ntip(tree), Ntip(tree))))
  for (first in seq(1, Ntip(tree), by = distance_block_size)) {
    columns <- first:min(first + distance_block_size - 1, Ntip(tree))
    block <- pd[, columns, drop = FALSE]
    stopifnot(all(is.finite(block)), all(block >= 0))
    stopifnot(max(abs(block - t(pd[columns, , drop = FALSE]))) < distance_tolerance)
    stopifnot(all(block[cbind(columns, seq_along(columns))] == 0))
  }
  # Independently compare 64 spread-out tips with ape after pruning.
  check_indices <- unique(round(seq(1, Ntip(tree), length.out = min(64, Ntip(tree)))))
  check_tips <- tree$tip.label[check_indices]
  reference <- cophenetic.phylo(keep.tip(tree, check_tips))[check_tips, check_tips]
  max_error <- max(abs(pd[check_indices, check_indices] - reference))
  stopifnot(max_error < distance_tolerance)
  write.csv(
    data.frame(asvs = Ntip(tree), reused = file.exists(completion_file),
               elapsed_seconds = as.numeric(difftime(Sys.time(), distance_start, units = "secs")),
               max_ape_error = max_error, castor_version = as.character(packageVersion("castor"))),
    file.path(output_dir, "distance_checks.csv"), row.names = FALSE
  )
  # This record is written LAST: the descriptor alone never means completion.
  write.csv(distance_inputs, completion_file, row.names = FALSE)
  rm(pd, block, reference)
  gc()

  write.csv(
    data.frame(
      setting = c(
        "samples", "asvs", "reads_per_sample", "randomizations", "random_seed",
        "workers", "phylogenetic_metric", "significance_index",
        "phylogenetic_randomization", "taxonomic_randomization",
        "minimum_bin_size", "phylogenetic_signal_distance", "rooting", "pool_weighting", "iCAMP_version"
      ),
      value = c(
        nrow(community), ncol(community), 10000, rand_time, random_seed,
        nworker, "bMPD", "Confidence", "within.bin", "across.all",
        24, 0.2, "midpoint root after pruning to reviewed-cohort ASVs",
        "sample-weighted mean relative abundance across 76 samples", required_icamp_version
      )
    ),
    file.path(output_dir, "icamp_settings.csv"),
    row.names = FALSE
  )

  set.seed(random_seed)
  icamp_result <- icamp.big(
    comm = community,
    tree = tree,
    pd.desc = "pd.desc",
    pd.spname = tree$tip.label,
    pd.wd = pd_dir,
    rand = rand_time,
    prefix = "hja2016_reviewed_pool",
    ds = 0.2,
    phylo.rand.scale = "within.bin",
    taxa.rand.scale = "across.all",
    taxo.metric = "bray",
    phylo.metric = "bMPD",
    sig.index = "Confidence",
    bin.size.limit = 24,
    nworker = nworker,
    memory.G = memory_gb,
    rtree.save = FALSE,
    detail.save = TRUE,
    qp.save = FALSE,
    detail.null = FALSE,
    ignore.zero = TRUE,
    output.wd = output_dir,
    unit.sum = rowSums(community),
    # Make the default regional weighting explicit; habitats are not given equal mass.
    meta.ab = colMeans(community / rowSums(community)),
    temp.save = TRUE,
    temp.saved.file = temp_saved_file
  )
  saveRDS(icamp_result, file.path(output_dir, "icamp_result.rds"))

}

# 4. Export the completed pooled assignments ------------------------------------
icamp_result <- readRDS(result_file)
pairwise <- as_tibble(icamp_result$CbMPDiCBraya)
icamp_summary <- icamp.bins(icamp_result$detail, silent = TRUE)
write.csv(icamp_result$CbMPDiCBraya,
  file.path(output_dir, "pairwise_process_importance.csv"), row.names = FALSE)
write.csv(icamp_summary$Pt,
  file.path(output_dir, "overall_process_importance.csv"), row.names = FALSE)
write.csv(icamp_summary$Ptk,
  file.path(output_dir, "process_importance_by_bin.csv"), row.names = FALSE)
write.csv(icamp_summary$Binwt,
  file.path(output_dir, "bin_relative_abundance.csv"), row.names = FALSE)

# The phylogenetic bin of every ASV, with its taxonomy.
species_bins <- icamp_result$detail$taxabin$sp.bin
taxa_bins <- data.frame(
  asv_id = rownames(species_bins),
  species_bins,
  row.names = NULL,
  check.names = FALSE
)
taxonomy <- taxonomy[match(taxa_bins$asv_id, taxonomy$asv_id), ]
taxa_bins <- cbind(taxa_bins, taxonomy[setdiff(names(taxonomy), "asv_id")])
write.csv(taxa_bins, file.path(output_dir, "asv_bin_taxonomy.csv"),
  row.names = FALSE, na = "")

# 5. Sediment and porewater on the 18 sites with both ---------------------------
# Comparing the habitats on the same sites and the same pairs of sites keeps
# site coverage from differing between them. Only pairs within a network group
# are compared.
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
habitat_design <- tribble(
  ~habitat, ~label,
  "sediment", "Sediment",
  "hyporheic", "Porewater"
)
sediment_sites <- metadata$site_code[metadata$habitat == "sediment"]
porewater_sites <- metadata$site_code[metadata$habitat == "hyporheic"]
shared_sites <- intersect(sediment_sites, porewater_sites)
matched_samples <- filter(metadata, habitat %in% habitat_design$habitat,
  site_code %in% shared_sites)
write_csv(
  select(matched_samples, sample_id, site_code, habitat, network_group,
    site_segment_number, site_stream_order),
  file.path(output_dir, "matched_stream_samples.csv")
)

# Within-group pairs of the shared sites, in each habitat.
matched_rows <- vector("list", nrow(habitat_design))
for (h in seq_len(nrow(habitat_design))) {
  site <- filter(matched_samples, habitat == habitat_design$habitat[h])
  pairs <- filter(pairwise,
    sample1 %in% site$sample_id, sample2 %in% site$sample_id)
  first <- match(pairs$sample1, site$sample_id)
  second <- match(pairs$sample2, site$sample_id)
  matched_rows[[h]] <- pairs %>%
    mutate(
      site_low = pmin(site$site_code[first], site$site_code[second]),
      site_high = pmax(site$site_code[first], site$site_code[second]),
      group1 = site$network_group[first],
      group2 = site$network_group[second],
      habitat = habitat_design$label[h]
    ) %>%
    filter(group1 == group2) %>%
    pivot_longer(all_of(process_design$process), names_to = "process",
      values_to = "importance") %>%
    select(site_low, site_high, network_group = group1, habitat, process,
      importance)
}
matched_pairs <- bind_rows(matched_rows) %>%
  pivot_wider(names_from = habitat, values_from = importance) %>%
  mutate(porewater_minus_sediment = Porewater - Sediment)
# The x-axis labels below state 11 and 7 sites (55 and 21 pairs); a pair missing
# from one habitat would leave an NA in the contrast.
stopifnot(length(shared_sites) == 18L,
  nrow(matched_pairs) == (55 + 21) * nrow(process_design),
  !anyNA(matched_pairs))
write_csv(matched_pairs,
  file.path(output_dir, "matched_within_group_pair_contrasts.csv"))

matched_summary <- matched_pairs %>%
  group_by(network_group, process) %>%
  summarize(
    pairs = n(),
    sediment_mean = mean(Sediment),
    porewater_mean = mean(Porewater),
    mean_difference = mean(porewater_minus_sediment),
    .groups = "drop"
  )
write_csv(matched_summary,
  file.path(output_dir, "matched_within_group_summary.csv"))
matched_plot_data <- matched_summary %>%
  pivot_longer(c(sediment_mean, porewater_mean), names_to = "habitat",
    values_to = "importance") %>%
  mutate(
    network_group = factor(network_group, levels = group_levels),
    habitat = if_else(habitat == "sediment_mean", "Sediment", "Porewater")
  )

# Habitat colors and markers match Figures 1 and 2.
matched_group_labels <- c(Headwater = "Headwater\n11 sites\n55 pairs",
  Downstream = "Downstream\n7 sites\n21 pairs")
matched_panels <- vector("list", nrow(process_design))
for (i in seq_len(nrow(process_design))) {
  panel <- filter(matched_plot_data, process == process_design$process[i])
  matched_plot <- ggplot(panel,
    aes(network_group, 100 * importance, color = habitat, group = habitat)) +
    geom_line(linewidth = 0.6) +
    geom_point(aes(shape = habitat), size = 1.5 * figure_point_size) +
    scale_color_manual(values = c(Sediment = "#009E73", Porewater = "#0072B2"),
      name = NULL) +
    scale_shape_manual(values = c(Sediment = 16, Porewater = 15), name = NULL) +
    scale_x_discrete(labels = matched_group_labels) +
    scale_y_continuous(limits = c(0, NA),
      expand = expansion(mult = c(0.03, 0.06))) +
    facet_wrap(~process, labeller = as_labeller(process_labels)) +
    labs(x = NULL, y = "Mean within-group\npairwise importance (%)") +
    plot_theme +
    fixed_panels()
  matched_panels[[i]] <- matched_plot
}
matched_set <- wrap_plots(matched_panels, ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
save_figure(matched_set,
  file.path(figures_dir, "2016_reviewed_pool_icamp_matched_habitats.pdf"))

# 6. Record the plotting environment ----------------------------------------------
writeLines(capture.output(sessionInfo()),
  file.path(output_dir, "figure_session_info.txt"))
message("iCAMP tables and figure complete: ", output_dir)
