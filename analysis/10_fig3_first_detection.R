# Figure 3: where each sediment and porewater ASV is first detected, starting
# from soils and moving down the network. The inventory adapts Ruiz-Gonzalez et
# al. (2015), doi:10.1111/ele.12499, to parallel aquatic compartments; earliest
# detection is not a demonstrated source. A supplementary panel compares soil
# sharing between sediment and porewater at the same sites. Run 08_fig1_habitats.R first.
library(here)
library(readr)
library(dplyr)
library(tidyr)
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

# 5. Figure 3 and supplementary panels -----------------------------------------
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

save_figure(plots$paired_soil_sharing,
  file.path(detection_figures_dir, "2016_paired_soil_sharing.pdf"))

# Figure 3 shows read shares; richness shares are a supplementary panel.
figure_3 <- plots$read_percent +
  guides(fill = guide_legend(ncol = 1, title.position = "top")) +
  theme(legend.position = "right", legend.justification = "left")
save_figure(figure_3, file.path(manuscript_dir, "fig3_first_detection.pdf"))

# 6. Record the session ----------------------------------------------------------
session <- trimws(capture.output(sessionInfo()), which = "right")
writeLines(session, file.path(detection_results_dir, "session_info.txt"))
print(filter(full_summary, category == "Soil"))
print(filter(balanced_summary, category == "Soil"))
message("Figure 3 complete.")
