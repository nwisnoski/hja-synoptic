# Figure 3: where each sediment and porewater ASV is first detected, starting
# from soils and moving down the network. The inventory adapts Ruiz-Gonzalez et
# al. (2015), doi:10.1111/ele.12499, to parallel aquatic compartments; earliest
# detection is not a demonstrated source. Supplementary panels compare sediment
# and porewater at the same sites. Run 08_fig1_habitats.R first.
library(here)
library(readr)
library(dplyr)
library(tidyr)
library(vegan)
library(permute)
library(ggplot2)
library(patchwork)
source(here("analysis", "figure_style.R"))

# 1. Settings ------------------------------------------------------------------
data_dir <- here("data", "derived", "soil_porewater_sediment_2016")
habitat_results_dir <- here("results", "diversity_2016", "soil_porewater_sediment")
detection_results_dir <- here("results", "diversity_2016", "first_detection_flowpaths")
detection_figures_dir <- here("figures", "supplement", "first_detection")
manuscript_dir <- here("figures", "manuscript")

target_depth <- 10000L

# First-detection inventory (Figure 3). The balanced sensitivity draws three
# samples from each habitat and network-group cell, 1000 times.
balanced_draws <- 1000
balanced_samples_per_cell <- 3
detection_seed <- 20261005
network_groups <- c("Headwater", "Downstream")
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

# Plot details. Habitat colors match Figure 1. Text sizes, panel sizes, and the
# exporter come from figure_style.R, and the theme is set as the default.
habitats <- c("sediment", "hyporheic")
habitat_labels <- c(soil = "Soil", sediment = "Sediment", hyporheic = "Porewater")
habitat_colors <- c(soil = "#D55E00", sediment = "#009E73", hyporheic = "#0072B2")
point_alpha <- 0.5
plot_theme <- figure_theme
theme_set(plot_theme)

# 2. Read the cohort ------------------------------------------------------------
for (directory in c(manuscript_dir, detection_figures_dir, detection_results_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
counts_path <- here("data", "derived", "microbial_diversity_2016", "asv_counts_10k.csv")
metadata_path <- file.path(data_dir, "sample_metadata.csv")
pair_audit_path <- file.path(data_dir, "sediment_porewater_pair_audit.csv")
soil_asvs_path <- file.path(data_dir, "soil_asvs.csv")
sharing_path <- file.path(habitat_results_dir, "soil_sharing_by_sample.csv")
taxonomy_path <- here("results", "dada2_2016", "asv_taxonomy.csv")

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

# Soil-core ASVs occur in at least five of the 15 soils (04_microbial_tables.R).
soil_asvs <- read_csv(soil_asvs_path, show_col_types = FALSE)
in_core <- rownames(counts) %in% soil_asvs$asv_id[soil_asvs$soil_core]

# Each sample belongs to one cell of habitat and network group; soils form a
# single cell.
metadata <- metadata %>%
  mutate(
    network_group = if_else(habitat == "soil", "Soil", network_group),
    cell = paste(habitat, network_group, sep = "_")
  )
cell_indices <- split(seq_len(nrow(metadata)), metadata$cell)
# sample(x, 3) silently draws from 1:x when x is a single number, so every
# cell must hold at least three samples.
stopifnot(min(lengths(cell_indices)) >= balanced_samples_per_cell)

# The 18 paired sites, sorted by site.
pairs <- read_csv(pair_audit_path, col_types = cols(site_code = col_character()),
  show_col_types = FALSE) %>%
  filter(paired_manuscript) %>%
  arrange(site_code)

# 3. First-detection inventory, with all samples and with balanced draws -------
# Soils come first: an ASV detected in any soil is assigned to soil. Each
# remaining ASV is assigned to the earliest network group (headwater, then
# downstream) in which it is detected, and within that group to
# sediment, porewater, or both. Sediment and porewater are parallel pools with
# no assumed flow order between them.
# Draw 0 uses every sample. Draws 1 to 1000 keep three samples from each of the
# five habitat-group cells (15 libraries), rebuild the inventory, and describe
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

# 4. Split the soil first detections into soil-core and non-core ASVs -----------
# Non-core ASVs occur in fewer soils; they are the part of the soil share that
# grows with the number of soils sampled. Balanced draws keep only three soils, too few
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
    scale_x_discrete(labels = c(Headwater = "Headwater\n(order 1-2)",
      Downstream = "Downstream\n(order 3-5)")) +
    labs(x = NULL, y = inventory_y_labels[[metric]]) +
    fixed_panels(n_col = 2)
  save_figure(plots[[metric]],
    file.path(detection_figures_dir, paste0("2016_first_detection_", metric, ".pdf")))
}

# Paired soil sharing (supplement), from the table of 08_fig1_habitats.R, which
# also holds its paired test.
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

# 7. Record the session ----------------------------------------------------------
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(detection_results_dir, "session_info.txt"))
print(filter(full_summary, category == "Soil"))
print(filter(balanced_summary, category == "Soil"))
message("Figure 3 complete.")
