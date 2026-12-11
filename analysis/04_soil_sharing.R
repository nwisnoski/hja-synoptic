# Figures 3 to 5: taxa that sediment and porewater share with soil.
# Figure 3 adapts the first-detection inventory of Ruiz-Gonzalez et al. (2015),
# doi:10.1111/ele.12499, to parallel aquatic compartments; earliest detection is
# not a demonstrated source. Figure 4 asks where the soil-core share of sediment
# reads is high and whether porewater carries the same share; Figure 5 asks
# which taxa the soil-core ASVs are. ASVs found in at least five of the 15 soils are soil-core,
# defined from the soil samples alone. Run 02_habitat_diversity.R first.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(vegan)
library(permute)
library(igraph)
library(spdep)
library(ggplot2)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
data_dir <- here("data", "derived", "soil_porewater_sediment_2016")
habitat_results_dir <- here("results", "diversity_2016", "soil_porewater_sediment")
detection_results_dir <- here("results", "diversity_2016", "first_detection_flowpaths")
soil_core_results_dir <- here("results", "diversity_2016", "soil_affinity")
detection_figures_dir <- here("figures", "supplement", "first_detection")
soil_core_figures_dir <- here("figures", "supplement", "soil_affinity")
manuscript_dir <- here("figures", "manuscript")

target_depth <- 10000L

# An ASV is soil-core if it occurs in at least soil_core_min of the 15 soils.
# The class uses soil samples only, so the stream data it is tested on play no
# part in defining it. In Figure 3 the remaining soil ASVs, found in fewer
# soils, are the part of the soil share that grows with the number of soils
# sampled.
soil_core_min <- 5L

# First-detection inventory (Figure 3). The balanced sensitivity draws three
# samples from each habitat and network-group cell, 1000 times.
balanced_draws <- 1000
balanced_samples_per_cell <- 3
detection_seed <- 20261005
network_groups <- c("Headwater", "Intermediate", "Mainstem")
category_labels <- c("Soil", "Sediment", "Hyporheic", "Sediment + Hyporheic")
display_levels <- c("Soil core", "Soil non-core", "Sediment", "Hyporheic",
  "Sediment + Hyporheic")
display_labels <- c(
  "Soil core" = "Soil: core (5+ sites)",
  "Soil non-core" = "Soil: non-core (<5 sites)",
  "Sediment" = "Sediment",
  "Hyporheic" = "Porewater",
  "Sediment + Hyporheic" = "Sediment + Porewater"
)
display_colors <- c(
  "Soil core" = "#D55E00",
  "Soil non-core" = "#E69F00",
  "Sediment" = "#009E73",
  "Hyporheic" = "#0072B2",
  "Sediment + Hyporheic" = "#CC79A7"
)

# Same-site resemblance at coarser taxonomic ranks (supplement).
rank_seed <- 20261010L
rank_permutations <- 9999L
taxonomic_lineage <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
rank_levels <- c("ASV", "Genus", "Family", "Order", "Class", "Phylum")
rank_scopes <- c("All reads", "Genus-classified ASVs")
unresolved_labels <- "^(uncultured|unclassified|unknown|unidentified|metagenome|Ambiguous_taxa)$"
rank_nulls <- tibble(
  null = c("All paired sites", "Within stream order"),
  seed = rank_seed + 1:2
)
comparison_labels <- c(same_site = "Same site", other_site_mean = "Other sites (mean)")

# Soil-core share across the network (Figures 4 and 5).
n_permutations <- 9999L
soil_core_seed <- 20261116L
significance_threshold <- 0.05
# The major fork of the network: segment 134 drains the north branch and
# segment 39 the upper Lookout branch; they meet 7.7 km from the outlet.
north_segment <- 134
lookout_segment <- 39
distance_tolerance_m <- 1
# Number of soil-core lineages shown in Figure 5: the most abundant in
# soil, so the figure shows the lineages that dominate soils rather than taxa
# that are rare in soil and common elsewhere.
n_ranked_lineages <- 25L

# Plot details. Habitat colors and shapes match Figure 1. Text sizes, panel
# sizes, and the exporter come from figure_style.R. The theme is also set as
# the default, which patchwork uses for the outer margin of Figure 4.
habitats <- c("sediment", "hyporheic")
habitat_labels <- c(soil = "Soil", sediment = "Sediment", hyporheic = "Porewater")
habitat_colors <- c(soil = "#D55E00", sediment = "#009E73", hyporheic = "#0072B2")
habitat_shapes <- c(soil = 17, sediment = 16, hyporheic = 15)
point_alpha <- 0.5
map_point_size <- 1.5 * figure_point_size
# Height of one lineage row in Figure 5, in inches.
lineage_row_height <- 0.16
plot_theme <- figure_theme
theme_set(plot_theme)

# 2. Read the cohort ------------------------------------------------------------
for (directory in c(manuscript_dir, detection_figures_dir, soil_core_figures_dir,
    detection_results_dir, soil_core_results_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
counts_path <- here("data", "derived", "microbial_diversity_2016", "asv_counts_10k.csv")
metadata_path <- file.path(data_dir, "sample_metadata.csv")
pair_audit_path <- file.path(data_dir, "sediment_porewater_pair_audit.csv")
sharing_path <- file.path(habitat_results_dir, "soil_sharing_by_sample.csv")
taxonomy_path <- here("results", "dada2_2016", "asv_taxonomy.csv")
centerline_path <- here("data", "StreamCenterline.csv")
screened_taxonomy_path <- here("data", "derived", "microbial_diversity_2016",
  "asv_metadata_screened.csv")

# ASVs are rows and samples are columns.
count_table <- read_csv(counts_path, show_col_types = FALSE)
counts <- as.matrix(count_table[, -1])
rownames(counts) <- count_table$asv_id
presence <- counts > 0
metadata <- read_csv(metadata_path, col_types = cols(site_code = col_character()),
  show_col_types = FALSE)
# Put the metadata rows in the order of the count columns.
metadata <- metadata[match(colnames(counts), metadata$sample_id), ]
stopifnot(identical(metadata$sample_id, colnames(counts)))

# Each sample belongs to one cell of habitat and network group; soils form a
# single cell.
metadata <- metadata %>%
  mutate(
    network_group = case_when(
      habitat == "soil" ~ "Soil",
      site_stream_order %in% 1:2 ~ "Headwater",
      site_stream_order %in% 3:4 ~ "Intermediate",
      site_stream_order == 5 ~ "Mainstem"
    ),
    cell = paste(habitat, network_group, sep = "_")
  )
cell_indices <- split(seq_len(nrow(metadata)), metadata$cell)
# sample(x, 3) silently draws from 1:x when x is a single number, so every
# cell must hold at least three samples.
stopifnot(min(lengths(cell_indices)) >= balanced_samples_per_cell)

# The 18 paired sites. Sections 5 and 6 use them sorted by site; section 9
# uses the file order, which sets the sign-flip draws of its paired test.
pairs_file_order <- read_csv(pair_audit_path, col_types = cols(site_code = col_character()),
  show_col_types = FALSE) %>%
  filter(paired_manuscript)
pairs <- arrange(pairs_file_order, site_code)

# 3. First-detection inventory, with all samples and with balanced draws -------
# Soils come first: an ASV detected in any soil is assigned to soil. Each
# remaining ASV is assigned to the earliest network group (headwater,
# intermediate, mainstem) in which it is detected, and within that group to
# sediment, porewater, or both. Sediment and porewater are parallel pools with
# no assumed flow order between them.
# Draw 0 uses every sample. Draws 1 to 1000 keep three samples from each of the
# seven habitat-group cells (21 libraries), rebuild the inventory, and describe
# the selected stream samples. This is a sampling sensitivity, not a confidence
# interval; equal sample counts do not establish equal detection completeness.
draw_summary_rows <- list()
selection_rows <- list()
draw_diagnostics <- list()
for (draw_id in 0:balanced_draws) {
  draw_start <- proc.time()[["elapsed"]]
  if (draw_id == 0) {
    selected <- seq_len(nrow(metadata))
    seed <- NA_integer_
  } else {
    seed <- detection_seed + draw_id
    set.seed(seed)
    selected <- integer(0)
    for (cell in names(cell_indices)) {
      selected <- c(selected, sample(cell_indices[[cell]], balanced_samples_per_cell))
    }
    selected <- sort(selected)
    selection_rows[[draw_id]] <- metadata[selected, ] %>%
      mutate(source_pool = recode(habitat,
        soil = "Soil", sediment = "Sediment", hyporheic = "Hyporheic")) %>%
      select(sample_id, habitat, source_pool, network_group, cell) %>%
      mutate(draw_id = draw_id, seed = seed, .before = 1)
  }
  selected_habitat <- metadata$habitat[selected]
  selected_group <- metadata$network_group[selected]

  # Assign each ASV a first-detection pool and the network group where it
  # first appears. ASVs absent from every selected sample stay NA.
  first_pool <- rep(NA_character_, nrow(counts))
  first_group <- rep(NA_character_, nrow(counts))
  soil_columns <- selected[selected_habitat == "soil"]
  in_soil <- rowSums(presence[, soil_columns, drop = FALSE]) > 0
  first_pool[in_soil] <- "Soil"
  first_group[in_soil] <- "Soil"
  for (group in network_groups) {
    sediment_columns <- selected[selected_habitat == "sediment" & selected_group == group]
    porewater_columns <- selected[selected_habitat == "hyporheic" & selected_group == group]
    in_sediment <- rowSums(presence[, sediment_columns, drop = FALSE]) > 0
    in_porewater <- rowSums(presence[, porewater_columns, drop = FALSE]) > 0
    new_asv <- is.na(first_pool) & (in_sediment | in_porewater)
    first_pool[new_asv & in_sediment & in_porewater] <- "Sediment + Hyporheic"
    first_pool[new_asv & in_sediment & !in_porewater] <- "Sediment"
    first_pool[new_asv & !in_sediment & in_porewater] <- "Hyporheic"
    first_group[new_asv] <- group
  }

  # Share of each stream sample's ASVs (richness) and reads in each pool.
  aquatic_columns <- selected[selected_habitat != "soil"]
  observed_asvs <- colSums(presence[, aquatic_columns, drop = FALSE])
  profile_rows <- list()
  for (category in category_labels) {
    in_category <- first_pool %in% category
    asvs_detected <- colSums(presence[in_category, aquatic_columns, drop = FALSE])
    reads <- colSums(counts[in_category, aquatic_columns, drop = FALSE])
    profile_rows[[category]] <- metadata[aquatic_columns, ] %>%
      select(sample_id, site_code, habitat, network_group, cell) %>%
      mutate(
        category = category,
        asvs_detected = asvs_detected,
        observed_asvs = observed_asvs,
        richness_percent = 100 * asvs_detected / observed_asvs,
        reads = reads,
        read_percent = 100 * reads / target_depth
      )
  }
  profiles <- bind_rows(profile_rows)

  draw_summary_rows[[draw_id + 1]] <- profiles %>%
    group_by(habitat, network_group, category) %>%
    summarize(
      samples = n(),
      richness_percent = mean(richness_percent),
      read_percent = mean(read_percent),
      .groups = "drop"
    ) %>%
    mutate(draw_id = draw_id, .before = 1)

  # The full inventory also saves each sample's profile, each ASV's
  # assignment, and the share of richness added at each network group.
  if (draw_id == 0) {
    write_csv(profiles, file.path(detection_results_dir, "sample_first_detection_profiles.csv"))
    assignments <- tibble(
      asv_id = rownames(counts),
      first_detection_pool = first_pool,
      earliest_network_group = first_group
    )
    write_csv(assignments, file.path(detection_results_dir, "asv_first_detection_assignments.csv"))
    stage_rows <- list()
    for (stage in c("Soil", network_groups)) {
      in_stage <- first_group %in% stage
      stage_rows[[stage]] <- metadata[aquatic_columns, ] %>%
        select(sample_id, habitat, network_group) %>%
        mutate(
          first_network_group = stage,
          richness_percent = 100 * colSums(presence[in_stage, aquatic_columns, drop = FALSE]) /
            observed_asvs
        )
    }
    write_csv(bind_rows(stage_rows),
      file.path(detection_results_dir, "sample_first_stage_profiles.csv"))
  }
  draw_diagnostics[[draw_id + 1]] <- tibble(
    draw_id = draw_id,
    seed = seed,
    samples = length(selected),
    assigned_asvs = sum(!is.na(first_pool)),
    seconds = proc.time()[["elapsed"]] - draw_start,
    diagnostic = ""
  )
}
summaries <- bind_rows(draw_summary_rows)
full_summary <- filter(summaries, draw_id == 0)
balanced_summary <- summaries %>%
  filter(draw_id > 0) %>%
  group_by(habitat, network_group, category) %>%
  summarize(
    draws = n(),
    mean_richness_percent = mean(richness_percent),
    richness_p025 = quantile(richness_percent, 0.025),
    richness_p975 = quantile(richness_percent, 0.975),
    mean_read_percent = mean(read_percent),
    read_p025 = quantile(read_percent, 0.025),
    read_p975 = quantile(read_percent, 0.975),
    .groups = "drop"
  )
write_csv(full_summary, file.path(detection_results_dir, "full_inventory_network_summary.csv"))
write_csv(balanced_summary, file.path(detection_results_dir, "balanced_inventory_summary.csv"))
write_csv(filter(summaries, draw_id > 0),
  file.path(detection_results_dir, "balanced_inventory_draws.csv"))
write_csv(bind_rows(selection_rows),
  file.path(detection_results_dir, "balanced_sample_selections.csv"))
write_csv(bind_rows(draw_diagnostics),
  file.path(detection_results_dir, "inventory_diagnostics.csv"))

# 4. Soil-core ASVs, and the soil first detections split by them --------------
soil_ids <- metadata$sample_id[metadata$habitat == "soil"]
soil_samples_detected <- rowSums(counts[, soil_ids] > 0)
in_core <- soil_samples_detected >= soil_core_min

sediment <- filter(metadata, habitat == "sediment")
sediment_counts <- counts[, sediment$sample_id]
sediment_prevalence <- rowSums(sediment_counts > 0)
# Mean abundance of each soil-core ASV in soil and in sediment separates ASVs
# that are more abundant in soil from those more abundant in sediment. Every
# soil-core ASV counts toward the shares, including the few never detected in
# sediment, so the habitats are compared on the same set.
core_soil_mean <- rowMeans(counts[in_core, soil_ids])
core_sediment_mean <- rowMeans(sediment_counts[in_core, ])
more_in_sediment <- core_sediment_mean > core_soil_mean
class_summary <- tibble(
  soil_core_asvs = sum(in_core),
  soil_core_asvs_more_abundant_in_soil = sum(!more_in_sediment),
  soil_core_asvs_more_abundant_in_sediment = sum(more_in_sediment),
  soil_core_sediment_reads_from_sediment_favoring =
    sum(core_sediment_mean[more_in_sediment]) / sum(core_sediment_mean),
  soil_core_asvs_in_sediment = sum(in_core & sediment_prevalence > 0),
  sediment_asvs = sum(sediment_prevalence > 0),
  soil_core_sediment_read_share = sum(sediment_counts[in_core, ]) / sum(sediment_counts),
  median_sediment_prevalence = median(sediment_prevalence[in_core & sediment_prevalence > 0])
)
write_csv(class_summary, file.path(soil_core_results_dir, "class_summary.csv"))

# Figure 3 splits the soil first detections of the full inventory into
# soil-core and non-core ASVs. Balanced draws keep only three soils, too few
# for the same prevalence rule, so they remain a sensitivity of the total.
soil_first <- assignments$first_detection_pool == "Soil"
aquatic_samples <- metadata$habitat != "soil"
aquatic_asvs <- colSums(presence[, aquatic_samples, drop = FALSE])
soil_parts <- list("Soil core" = in_core, "Soil non-core" = soil_first & !in_core)
split_rows <- list()
for (part in names(soil_parts)) {
  rows <- soil_parts[[part]]
  split_rows[[part]] <- metadata[aquatic_samples, ] %>%
    select(sample_id, habitat, network_group) %>%
    mutate(
      category = part,
      richness_percent = 100 * colSums(presence[rows, aquatic_samples, drop = FALSE]) /
        aquatic_asvs,
      read_percent = 100 * colSums(counts[rows, aquatic_samples, drop = FALSE]) / target_depth
    )
}
soil_split <- bind_rows(split_rows) %>%
  group_by(habitat, network_group, category) %>%
  summarize(
    samples = n(),
    richness_percent = mean(richness_percent),
    read_percent = mean(read_percent),
    .groups = "drop"
  )
write_csv(soil_split, file.path(detection_results_dir, "full_inventory_soil_core_split.csv"))

# 5. Same-site resemblance at coarser taxonomic ranks ---------------------------
# ASVs are merged into taxa at each rank and the Hellinger distance between
# each paired sediment and porewater profile is recomputed.
sample_row <- function(ids) match(ids, metadata$sample_id)
paired_counts <- counts[, c(pairs$sediment_id, pairs$porewater_id), drop = FALSE]
paired_counts <- paired_counts[rowSums(paired_counts) > 0, , drop = FALSE]

# Placeholder names (uncultured, metagenome, ...) count as unresolved.
# Taxonomy rows are put in the order of the count rows.
taxonomy <- read_csv(taxonomy_path, show_col_types = FALSE)
taxonomy <- taxonomy[match(rownames(paired_counts), taxonomy$asv_id), ]
stopifnot(identical(taxonomy$asv_id, rownames(paired_counts)))
for (rank in taxonomic_lineage) {
  names_at_rank <- trimws(taxonomy[[rank]])
  unresolved <- is.na(names_at_rank) | names_at_rank == "" |
    grepl(unresolved_labels, names_at_rank, ignore.case = TRUE)
  names_at_rank[unresolved] <- NA_character_
  taxonomy[[rank]] <- names_at_rank
}

# The same porewater reassignments are reused at every rank and in both scopes:
# free, or only among sites of the same stream order.
orders <- metadata$site_stream_order[sample_row(pairs$porewater_id)]
rank_shuffles <- list()
for (i in seq_len(nrow(rank_nulls))) {
  set.seed(rank_nulls$seed[i])
  if (rank_nulls$null[i] == "Within stream order") {
    control <- how(blocks = factor(orders))
  } else {
    control <- how()
  }
  rank_shuffles[[rank_nulls$null[i]]] <- shuffleSet(nrow(pairs), nset = rank_permutations,
    control = control)
}

# Two scopes: all reads, and only ASVs classified to genus, renormalized within
# each sample. The second fixes one set of ASVs across all ranks, so the
# comparison is not confounded by rank-dependent filtering.
genus_classified <- complete.cases(taxonomy[, taxonomic_lineage])
n_pairs <- nrow(pairs)
rank_sample_rows <- list()
rank_test_rows <- list()
coverage_rows <- list()
for (scope in rank_scopes) {
  if (scope == "All reads") {
    retained <- rep(TRUE, nrow(paired_counts))
  } else {
    retained <- genus_classified
  }
  current_counts <- paired_counts[retained, , drop = FALSE]
  current_taxonomy <- taxonomy[retained, ]
  # A sample with no genus-classified reads would give NaN distances.
  stopifnot(all(colSums(current_counts) > 0))

  for (rank in rank_levels) {
    # Merge ASVs that share a complete lineage down to this rank. An ASV whose
    # lineage is incomplete stays on its own, so its reads are kept without
    # creating a shared "unclassified" taxon.
    if (rank == "ASV") {
      assigned <- rep(TRUE, nrow(current_counts))
      aggregated <- current_counts
    } else {
      lineage_ranks <- taxonomic_lineage[seq_len(match(rank, taxonomic_lineage))]
      assigned <- complete.cases(current_taxonomy[, lineage_ranks])
      keys <- apply(current_taxonomy[, lineage_ranks], 1, paste, collapse = "|")
      keys[!assigned] <- paste0("unresolved_ASV|", current_taxonomy$asv_id[!assigned])
      aggregated <- rowsum(current_counts, keys, reorder = FALSE)
    }
    # Merging taxa cannot increase Hellinger distance, so the decline with
    # coarser ranks is expected and does not by itself show convergence.
    distance <- as.matrix(dist(decostand(t(aggregated), method = "hellinger")))

    # Same-site distances against reassigned porewater profiles.
    cross <- distance[pairs$sediment_id, pairs$porewater_id, drop = FALSE]
    same_site <- diag(cross)
    observed <- mean(same_site)
    rank_sample_rows[[length(rank_sample_rows) + 1]] <- pairs %>%
      select(site_code, sediment_id, porewater_id) %>%
      mutate(
        scope = scope,
        rank = rank,
        metric = "Hellinger",
        same_site = same_site,
        other_site_mean = (colSums(cross) - same_site) / (n_pairs - 1)
      )
    for (i in seq_len(nrow(rank_nulls))) {
      shuffles <- rank_shuffles[[rank_nulls$null[i]]]
      null_values <- numeric(nrow(shuffles))
      for (j in seq_len(nrow(shuffles))) {
        null_values[j] <- mean(diag(cross[, shuffles[j, ]]))
      }
      rank_test_rows[[length(rank_test_rows) + 1]] <- tibble(
        scope = scope,
        rank = rank,
        metric = "Hellinger",
        null = rank_nulls$null[i],
        pairs = n_pairs,
        observed_mean = observed,
        observed_median = median(same_site),
        offsite_mean = mean(cross[row(cross) != col(cross)]),
        random_assignment_mean = mean(null_values),
        null_p025 = unname(quantile(null_values, 0.025)),
        null_p975 = unname(quantile(null_values, 0.975)),
        p = (1 + sum(null_values <= observed)) / (1 + length(null_values)),
        permutations = length(null_values),
        seed = rank_nulls$seed[i],
        alternative = "Lower same-site distance"
      )
    }
    # Share of each sample's reads classified at this rank.
    if (scope == "All reads") {
      classified_reads <- colSums(current_counts[assigned, , drop = FALSE])
      total_reads <- colSums(current_counts)
      coverage_rows[[length(coverage_rows) + 1]] <-
        metadata[sample_row(colnames(paired_counts)), ] %>%
        select(sample_id, site_code, habitat) %>%
        mutate(
          rank = rank,
          classified_reads = classified_reads,
          total_reads = total_reads,
          classified_read_percent = 100 * classified_reads / total_reads
        )
    }
  }
}
rank_samples <- bind_rows(rank_sample_rows)
rank_tests <- bind_rows(rank_test_rows) %>%
  group_by(scope, null) %>%
  mutate(p_bh_family6 = p.adjust(p, "BH")) %>%
  ungroup()
write_csv(rank_samples, file.path(detection_results_dir, "taxonomic_rank_sample_comparisons.csv"))
write_csv(rank_tests, file.path(detection_results_dir, "taxonomic_rank_tests.csv"))
write_csv(bind_rows(coverage_rows),
  file.path(detection_results_dir, "taxonomic_rank_coverage.csv"))

# 6. Figure 3 and supplementary panels -----------------------------------------
# Stacked shares of stream richness or reads by first-detection pool, with the
# soil pool split into soil-core and non-core ASVs.
plot_data <- full_summary %>%
  filter(category != "Soil") %>%
  select(habitat, network_group, category, samples, richness_percent, read_percent) %>%
  bind_rows(soil_split) %>%
  mutate(
    category = factor(category, levels = display_levels),
    habitat = factor(habitat, levels = habitats),
    network_group = factor(network_group, levels = network_groups)
  )
sample_sizes <- distinct(plot_data, habitat, network_group, samples)
inventory_y_labels <- c(richness_percent = "ASV richness (%)", read_percent = "ASV reads (%)")
plots <- list()
for (metric in names(inventory_y_labels)) {
  plots[[metric]] <- ggplot(plot_data, aes(network_group, .data[[metric]], fill = category)) +
    geom_col(width = 0.72, position = position_stack(reverse = TRUE)) +
    geom_text(data = sample_sizes, aes(network_group, 106, label = paste0("n = ", samples)),
      inherit.aes = FALSE, size = figure_label_size) +
    facet_wrap(~habitat, nrow = 1, labeller = as_labeller(habitat_labels)) +
    scale_fill_manual(values = display_colors, labels = display_labels, drop = FALSE,
      name = "First detection pool", guide = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 114),
      expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(labels = c("Headwater\n(order 1-2)", "Intermediate\n(order 3-4)",
      "Mainstem\n(order 5)")) +
    labs(x = NULL, y = inventory_y_labels[[metric]]) +
    fixed_panels(n_col = 2)
  save_figure(plots[[metric]],
    file.path(detection_figures_dir, paste0("2016_first_detection_", metric, ".pdf")))
}

# Paired soil sharing (supplement), from script 02's table; its paired test is
# also in script 02.
sharing <- read_csv(sharing_path, col_types = cols(site_code = col_character()))
paired_sharing <- pairs %>%
  transmute(
    site_code,
    sediment = sharing$soil_read_percent[match(sediment_id, sharing$sample_id)],
    hyporheic = sharing$soil_read_percent[match(porewater_id, sharing$sample_id)]
  )
paired_sharing <- paired_sharing %>%
  pivot_longer(c(sediment, hyporheic), names_to = "habitat", values_to = "read_percent") %>%
  mutate(habitat = factor(habitat, levels = habitats))
plots$paired_soil_sharing <- ggplot(paired_sharing,
    aes(habitat, read_percent, group = site_code)) +
  geom_line(color = "gray70", linewidth = 0.4) +
  geom_point(aes(color = habitat), size = figure_point_size, alpha = point_alpha) +
  scale_color_manual(values = habitat_colors[habitats]) +
  scale_x_discrete(labels = habitat_labels) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Reads shared with\nsoil inventory (%)") +
  plot_theme +
  theme(legend.position = "none") +
  fixed_panels()

# Same-site distance by taxonomic rank (supplement): one gray line per site,
# black lines for the mean. The main panel shows all reads and the same-site
# mean only, because the two mean curves nearly overlap; the sensitivity panel
# shows both scopes and both means.
rank_plot_data <- rank_samples %>%
  pivot_longer(c(same_site, other_site_mean), names_to = "comparison", values_to = "distance") %>%
  mutate(
    rank = factor(rank, levels = rank_levels),
    scope = factor(scope, levels = rank_scopes),
    comparison = factor(comparison, levels = names(comparison_labels))
  )
rank_means <- rank_plot_data %>%
  group_by(scope, rank, comparison) %>%
  summarize(distance = mean(distance), .groups = "drop")
for (view in c("taxonomic_resolution", "taxonomic_resolution_sensitivity")) {
  profiles <- filter(rank_plot_data, comparison == "same_site")
  means <- rank_means
  if (view == "taxonomic_resolution") {
    profiles <- filter(profiles, scope == "All reads")
    means <- filter(means, scope == "All reads", comparison == "same_site")
  }
  p <- ggplot(profiles, aes(rank, distance, group = site_code)) +
    geom_line(color = "gray80", linewidth = 0.35) +
    geom_line(data = means, aes(group = comparison, linetype = comparison),
      color = "black", linewidth = 0.8) +
    scale_linetype_manual(values = c(same_site = "solid", other_site_mean = "dashed"),
      labels = comparison_labels, name = NULL) +
    scale_y_continuous(limits = c(0, sqrt(2)), breaks = c(0, 0.4, 0.8, 1.2)) +
    labs(x = "Taxonomic resolution", y = "Sediment-porewater\nHellinger distance") +
    plot_theme +
    theme(legend.key.width = grid::unit(1.2, "lines"))
  if (view == "taxonomic_resolution") {
    p <- p +
      theme(legend.position = "none") +
      fixed_panels(figure_large_panel_width, figure_large_panel_height)
  } else {
    p <- p +
      facet_wrap(~scope, nrow = 1) +
      fixed_panels(figure_large_panel_width, figure_large_panel_height, n_col = 2)
  }
  plots[[view]] <- p
}
for (panel in c("paired_soil_sharing", "taxonomic_resolution",
    "taxonomic_resolution_sensitivity")) {
  save_figure(plots[[panel]], file.path(detection_figures_dir, paste0("2016_", panel, ".pdf")))
}

# Figure 3 shows read shares; richness shares are a supplementary panel.
figure_3 <- plots$read_percent +
  guides(fill = guide_legend(ncol = 1, title.position = "top")) +
  theme(legend.position = "right", legend.justification = "left")
save_figure(figure_3, file.path(manuscript_dir, "fig3_first_detection.pdf"))

# 7. Place every stream sample on the network and assign its branch ------------
# The stream graph is built as in 03_molecular_gradients.R: consecutive
# centerline points within a segment are joined by their change in outlet
# distance, and segments join at shared confluence points.
geometry <- read_csv(centerline_path, skip = 1,
  col_names = c("x", "y", "elevation", "outlet_distance", "upstream_area", "order", "segment"),
  col_types = cols(.default = col_double()))
geometry$node <- seq_len(nrow(geometry))
n_points <- nrow(geometry)
same_segment <- geometry$segment[-1] == geometry$segment[-n_points]
channel_edges <- tibble(
  from = geometry$node[-n_points][same_segment],
  to = geometry$node[-1][same_segment]
)
channel_edges$weight <- abs(geometry$outlet_distance[channel_edges$from] -
  geometry$outlet_distance[channel_edges$to])
shared_points <- split(geometry$node, paste(geometry$x, geometry$y))
shared_points <- shared_points[lengths(shared_points) > 1]
confluence_rows <- list()
for (i in seq_along(shared_points)) {
  nodes <- shared_points[[i]]
  confluence_rows[[i]] <- tibble(from = nodes[1], to = nodes[-1], weight = 0)
}
stream_graph <- graph_from_data_frame(bind_rows(channel_edges, bind_rows(confluence_rows)),
  directed = FALSE, vertices = tibble(name = geometry$node))
edge_lengths <- E(stream_graph)$weight

# Each sample is placed at the nearest centerline point of its own segment.
receiving <- filter(metadata, habitat != "soil")
receiving$centerline_node <- NA_integer_
receiving$centerline_match_error_m <- NA_real_
for (i in seq_len(nrow(receiving))) {
  candidates <- which(geometry$segment == receiving$site_segment_number[i])
  offset <- sqrt((geometry$x[candidates] - receiving$site_utm_x_m[i])^2 +
    (geometry$y[candidates] - receiving$site_utm_y_m[i])^2)
  receiving$centerline_node[i] <- candidates[which.min(offset)]
  receiving$centerline_match_error_m[i] <- min(offset)
}
stopifnot(all(receiving$centerline_match_error_m < 1))
receiving$outlet_distance_m <- geometry$outlet_distance[receiving$centerline_node]

# A sample lies on a branch when water from it passes a point just above the
# fork on that branch: its channel distance to that point equals the
# difference of their outlet distances. The anchor point is the third-lowest
# point of the branch's lowest segment, so it lies above the confluence.
upstream_of <- function(segment_number) {
  points <- which(geometry$segment == segment_number)
  anchor <- points[order(geometry$outlet_distance[points])[3]]
  channel <- as.numeric(distances(stream_graph, v = receiving$centerline_node, to = anchor,
    weights = edge_lengths))
  difference <- receiving$outlet_distance_m - geometry$outlet_distance[anchor]
  difference >= 0 & abs(channel - difference) < distance_tolerance_m
}
on_north <- upstream_of(north_segment)
on_lookout <- upstream_of(lookout_segment)
receiving$branch <- case_when(
  on_north ~ "North branch",
  on_lookout ~ "Lookout branch",
  TRUE ~ "Below the fork"
)

# 8. Soil-core share of each stream sample's reads -----------------------------
receiving$soil_core_share <- colSums(counts[in_core, receiving$sample_id]) / target_depth
sample_shares <- receiving %>%
  select(sample_id, site_code, habitat, branch, site_stream_order, site_drainage_area_ha,
    site_utm_x_m, site_utm_y_m, outlet_distance_m, soil_core_share)
write_csv(sample_shares, file.path(soil_core_results_dir, "sample_shares.csv"))

# 9. Where is the soil-core share high? ----------------------------------------
sediment_sites <- filter(sample_shares, habitat == "sediment")
porewater_sites <- filter(sample_shares, habitat == "hyporheic")
paired <- pairs_file_order %>%
  transmute(
    site_code,
    sediment = sample_shares$soil_core_share[match(sediment_id, sample_shares$sample_id)],
    porewater = sample_shares$soil_core_share[match(porewater_id, sample_shares$sample_id)]
  )

# Paired difference: sediment minus porewater at the same site, tested by
# exchanging the two habitats within sites (random sign flips).
paired_difference <- paired$sediment - paired$porewater
observed_difference <- mean(paired_difference)
set.seed(soil_core_seed + 1L)
sign_null <- numeric(n_permutations)
for (i in seq_len(n_permutations)) {
  signs <- sample(c(-1, 1), nrow(paired), replace = TRUE)
  sign_null[i] <- mean(paired_difference * signs)
}
sign_p <- (1 + sum(abs(sign_null) >= abs(observed_difference))) / (n_permutations + 1)

# Spatial autocorrelation along the network: Moran's I with inverse
# watercourse distance weights among the 34 sediment sites. Distances below
# 50 m are set to 50 m.
sediment_nodes <- receiving$centerline_node[match(sediment_sites$sample_id, receiving$sample_id)]
watercourse_m <- distances(stream_graph, v = sediment_nodes, to = sediment_nodes,
  weights = edge_lengths)
inverse_distance <- 1 / pmax(watercourse_m / 1000, 0.05)
diag(inverse_distance) <- 0
set.seed(soil_core_seed + 2L)
moran <- moran.mc(sediment_sites$soil_core_share, mat2listw(inverse_distance, style = "W"),
  nsim = n_permutations)

spearman_row <- function(test, x, y) {
  fit <- cor.test(x, y, method = "spearman", exact = FALSE)
  tibble(test = test, n = length(x), estimate = unname(fit$estimate), p_value = fit$p.value)
}
branch_fit <- kruskal.test(soil_core_share ~ branch, data = sediment_sites)
site_tests <- bind_rows(
  tibble(test = "Soil-core share in sediment minus porewater at paired sites",
    n = nrow(paired), estimate = observed_difference, p_value = sign_p),
  spearman_row("Soil-core share in sediment vs porewater at paired sites",
    paired$sediment, paired$porewater),
  tibble(test = "Moran's I of sediment soil-core share (inverse watercourse distance)",
    n = nrow(sediment_sites), estimate = unname(moran$statistic), p_value = moran$p.value),
  spearman_row("Sediment soil-core share vs drainage area",
    sediment_sites$soil_core_share, sediment_sites$site_drainage_area_ha),
  spearman_row("Porewater soil-core share vs drainage area",
    porewater_sites$soil_core_share, porewater_sites$site_drainage_area_ha),
  tibble(test = "Sediment soil-core share among branches (Kruskal-Wallis chi-squared)",
    n = nrow(sediment_sites), estimate = unname(branch_fit$statistic),
    p_value = branch_fit$p.value)
)
site_tests$p_bh <- p.adjust(site_tests$p_value, method = "BH")
write_csv(site_tests, file.path(soil_core_results_dir, "site_tests.csv"))

# 10. Rank the soil-core lineages by their abundance in soil -------------------
# ASVs are grouped by family; an ASV without a family is grouped under its
# lowest assigned rank as "Unclassified <rank>". SILVA's placeholder families
# are named by their order. Abundances are mean percentages of each habitat's
# reads, summed over the lineage's soil-core ASVs.
placeholder_families <- c("Unknown Family", "Incertae Sedis")
screened_taxonomy <- read_csv(screened_taxonomy_path, show_col_types = FALSE) %>%
  select(-sequence)
# Every soil-core ASV needs a taxonomy row, or it would become "Unclassified NA".
stopifnot(all(rownames(counts)[in_core] %in% screened_taxonomy$asv_id))
core_rows <- match(rownames(counts)[in_core], screened_taxonomy$asv_id)
core_taxonomy <- screened_taxonomy[core_rows, ] %>%
  mutate(lineage = case_when(
    Family %in% placeholder_families ~ Order,
    !is.na(Family) ~ Family,
    !is.na(Order) ~ paste("Unclassified", Order),
    !is.na(Class) ~ paste("Unclassified", Class),
    TRUE ~ paste("Unclassified", Phylum)
  ))
core_counts <- counts[core_taxonomy$asv_id, ]
core_taxonomy$soil_percent <- 100 * rowMeans(core_counts[, metadata$habitat == "soil"]) /
  target_depth
core_taxonomy$sediment_percent <- 100 * rowMeans(core_counts[, metadata$habitat == "sediment"]) /
  target_depth
core_taxonomy$hyporheic_percent <- 100 * rowMeans(core_counts[, metadata$habitat == "hyporheic"]) /
  target_depth
core_lineages <- core_taxonomy %>%
  group_by(lineage, Phylum) %>%
  summarize(
    soil_core_asvs = n(),
    soil_percent = sum(soil_percent),
    sediment_percent = sum(sediment_percent),
    porewater_percent = sum(hyporheic_percent),
    .groups = "drop"
  ) %>%
  arrange(desc(soil_percent)) %>%
  mutate(
    soil_rank = row_number(),
    shown = soil_rank <= n_ranked_lineages,
    soil_to_sediment = soil_percent / sediment_percent,
    share_of_soil_core_soil_reads = soil_percent / sum(soil_percent)
  )
write_csv(core_lineages, file.path(soil_core_results_dir, "soil_core_lineages.csv"))

# 11. Figure 4 ------------------------------------------------------------------
# A: map of the soil-core share of sediment reads, labeled in the empty top-left
# corner, with the color bar to the right. The color scale runs to 50%, above
# every observed value.
map_lines <- geometry %>%
  group_by(segment) %>%
  filter(row_number() %% 10 == 1 | row_number() == n()) %>%
  ungroup()
map_extent_x <- c(map_lines$x, sediment_sites$site_utm_x_m)
map_extent_y <- c(map_lines$y, sediment_sites$site_utm_y_m)
map_panel_height <- figure_map_width * diff(range(map_extent_y)) / diff(range(map_extent_x))
# A share above the color limit would be drawn gray, without a warning.
share_limits <- c(0, 50)
stopifnot(100 * max(sample_shares$soil_core_share) <= share_limits[2])
panels <- list()
panels$map <- ggplot(map_lines, aes(x, y, group = segment)) +
  geom_path(color = "#C0C0C0", linewidth = 0.35) +
  geom_point(data = arrange(sediment_sites, soil_core_share),
    aes(site_utm_x_m, site_utm_y_m, fill = 100 * soil_core_share),
    inherit.aes = FALSE, shape = 21, size = map_point_size, color = "black", stroke = 0.4) +
  annotate("text", x = min(map_extent_x), y = max(map_extent_y),
    label = paste0("Soil-core ASVs (n = ", format(sum(in_core), big.mark = ","), ")\nin sediment"),
    hjust = 0, vjust = 1, size = figure_label_size) +
  scale_fill_viridis_c(option = "D", limits = share_limits, breaks = seq(0, 50, by = 10),
    name = "Reads (%)") +
  guides(fill = guide_colorbar(barwidth = grid::unit(0.25, "cm"),
    barheight = grid::unit(3, "cm"))) +
  coord_equal() +
  utm_km_scales +
  plot_theme +
  theme(legend.position = "right") +
  fixed_equal_panels(map_extent_x, map_extent_y)

# B: soil-core share against drainage area in both habitats, with paired
# sites joined. No line is drawn because neither drainage-area correlation
# passes the threshold; stop if that changes, so the panel can be revised.
# The habitats are labeled in their colors in the empty corners above and below
# the two point clouds, in place of a legend.
drainage_tests <- filter(site_tests, grepl("vs drainage area", test))
stopifnot(all(drainage_tests$p_bh > significance_threshold))
pair_segments <- pairs_file_order %>%
  transmute(
    site_drainage_area_ha =
      sample_shares$site_drainage_area_ha[match(sediment_id, sample_shares$sample_id)],
    sediment = 100 * paired$sediment,
    porewater = 100 * paired$porewater
  )
drainage_panel_height <- 2.0
drainage_labels <- tibble(
  habitat = factor(c("sediment", "hyporheic"), levels = names(habitat_labels)),
  x = 6,
  y = c(48, 2),
  label = habitat_labels[c("sediment", "hyporheic")]
)
drainage_data <- mutate(sample_shares, habitat = factor(habitat, levels = names(habitat_labels)))
panels$drainage <- ggplot(drainage_data,
    aes(site_drainage_area_ha, 100 * soil_core_share, color = habitat, shape = habitat)) +
  geom_segment(data = pair_segments,
    aes(x = site_drainage_area_ha, xend = site_drainage_area_ha, y = porewater, yend = sediment),
    inherit.aes = FALSE, color = "#BBBBBB", linewidth = 0.3) +
  geom_point(size = figure_point_size, alpha = 0.85) +
  geom_text(data = drainage_labels, aes(x, y, label = label, color = habitat),
    inherit.aes = FALSE, hjust = 0, size = figure_label_size) +
  scale_x_log10(limits = c(5, 10^4), breaks = 10^(1:4), labels = scales::label_log()) +
  scale_y_continuous(limits = share_limits) +
  scale_color_manual(values = habitat_colors, labels = habitat_labels, name = NULL) +
  scale_shape_manual(values = habitat_shapes, labels = habitat_labels, name = NULL) +
  labs(x = "Drainage area (ha)", y = "Soil-core reads (%)") +
  plot_theme +
  theme(legend.position = "none") +
  fixed_panels(figure_map_width, drainage_panel_height)

save_figure(panels$map, file.path(soil_core_figures_dir, "2016_sediment_soil_core_map.pdf"))
save_figure(panels$drainage,
  file.path(soil_core_figures_dir, "2016_sediment_soil_core_drainage.pdf"))
figure_4 <- wrap_plots(panels[c("map", "drainage")], design = "A\nB") +
  plot_annotation(tag_levels = "A")
save_figure(figure_4, file.path(manuscript_dir, "fig4_soil_affinity.pdf"))

# 12. Figure 5 ------------------------------------------------------------------
# The soil-core lineages most abundant in soil, with their abundance in
# sediment and porewater. Rows run from soil-dominant lineages at the top to
# lineages more abundant in sediment at the bottom, ordered by the ratio of
# soil to sediment abundance; the dashed line marks where the two are equal.
# The axis is logarithmic, so a lineage absent from a habitat is not drawn
# there. Every other row is shaded so each lineage can be followed
# across the panel (on the log axis, xmin = 0 maps to the left edge).
shown_lineages <- core_lineages %>%
  filter(shown) %>%
  arrange(soil_to_sediment)
ranked <- shown_lineages %>%
  mutate(lineage = factor(lineage, levels = lineage)) %>%
  pivot_longer(c(soil_percent, sediment_percent, porewater_percent),
    names_to = "habitat", values_to = "percent") %>%
  mutate(habitat = recode(habitat, soil_percent = "soil", sediment_percent = "sediment",
    porewater_percent = "hyporheic")) %>%
  mutate(habitat = factor(habitat, levels = names(habitat_labels))) %>%
  filter(percent > 0)
equal_abundance_row <- sum(shown_lineages$soil_to_sediment < 1) + 0.5
row_bands <- tibble(row = seq(1, n_ranked_lineages, by = 2))
figure_5 <- ggplot(ranked, aes(percent, lineage)) +
  geom_rect(data = row_bands, aes(xmin = 0, xmax = Inf, ymin = row - 0.5, ymax = row + 0.5),
    inherit.aes = FALSE, fill = "#EFEFEF") +
  geom_hline(yintercept = equal_abundance_row, linetype = "dashed", color = "#666666",
    linewidth = 0.3) +
  geom_line(aes(group = lineage), color = "#BBBBBB", linewidth = 0.3) +
  geom_point(aes(color = habitat, shape = habitat), size = figure_point_size) +
  scale_x_log10(labels = scales::label_log()) +
  scale_color_manual(values = habitat_colors, labels = habitat_labels, name = NULL) +
  scale_shape_manual(values = habitat_shapes, labels = habitat_labels, name = NULL) +
  labs(x = "Mean reads from soil-core ASVs (%)", y = NULL) +
  plot_theme +
  fixed_panels(figure_large_panel_width, lineage_row_height * n_ranked_lineages)
save_figure(figure_5, file.path(manuscript_dir, "fig5_soil_core_lineages.pdf"))

# 13. Record the settings --------------------------------------------------------
settings <- tibble(
  soil_core_min,
  n_permutations,
  base_seed = soil_core_seed,
  north_segment,
  lookout_segment,
  n_ranked_lineages,
  sediment_sites = nrow(sediment_sites),
  porewater_sites = nrow(porewater_sites),
  paired_sites = nrow(paired)
)
write_csv(settings, file.path(soil_core_results_dir, "settings.csv"))
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(detection_results_dir, "session_info.txt"))
writeLines(session, file.path(soil_core_results_dir, "session_info.txt"))
print(filter(full_summary, category == "Soil"))
print(filter(balanced_summary, category == "Soil"))
message("Saved soil-sharing tables and Figures 3 to 5.")
