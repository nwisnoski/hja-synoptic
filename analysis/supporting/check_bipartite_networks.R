# Independent numerical and reproducibility checks for the bipartite analysis.
# Run after 05_bipartite_networks.R; each section stops if its check fails.
library(here)
library(readr)
library(dplyr)
library(igraph)
source(here("analysis", "supporting", "bipartite_helpers.R"))

# 1. Settings and analytical examples -------------------------------------------
results_dir <- here("results", "fticr_2016", "bipartite_networks")
pilot_dir <- here("results", "fticr_2016", "bipartite_network_pilot")
tolerance <- 1e-10
toy_starts <- c(0L, 0L, 2L, 3L)

# Two separate 2 x 2 blocks have modularity 0.5; a complete web has 0; an
# empty web has no modules.
blocks <- matrix(c(1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 1, 1), 4, 4)
set.seed(1)
toy <- bipartite_modules(blocks, toy_starts, 100L, tolerance)
stopifnot(abs(toy$modularity - 0.5) < tolerance, toy$converged)
complete <- bipartite_modules(matrix(1L, 3, 4), toy_starts, 100L, tolerance)
stopifnot(abs(complete$modularity) < tolerance)
empty <- bipartite_modules(matrix(0L, 3, 4), toy_starts, 100L, tolerance)
stopifnot(is.na(empty$modularity), all(is.na(empty$row)),
  all(is.na(empty$column)))

# 2. Compare Pearson correlation with the analytical binary phi formula ----------
x_table <- read_csv(file.path(results_dir, "asv_pattern_incidence.csv"),
  col_types = cols(site_code = col_character()))
y_table <- read_csv(file.path(results_dir, "molecular_pattern_incidence.csv"),
  col_types = cols(site_code = col_character()))
stopifnot(identical(x_table$site_code, y_table$site_code))
x <- as.matrix(x_table[, -1])
y <- as.matrix(y_table[, -1])
n_sites <- nrow(x)
px <- colSums(x)
py <- colSums(y)
phi <- (n_sites * crossprod(x, y) - outer(px, py)) /
  sqrt(outer(px * (n_sites - px), py * (n_sites - py)))
phi_error <- max(abs(phi - cor(x, y)))
stopifnot(phi_error < tolerance)

settings <- read_csv(file.path(results_dir, "settings.csv"),
  show_col_types = FALSE)
observed <- read_csv(file.path(results_dir, "observed_network.csv"),
  show_col_types = FALSE)
stopifnot(observed$positive_edges == sum(phi >= settings$edge_threshold),
  observed$negative_edges == sum(phi <= -settings$edge_threshold))

# 3. Recalculate the module objective and check both coordinate steps -----------
memberships <- read_csv(file.path(results_dir, "pattern_membership.csv"),
  show_col_types = FALSE)
row_labels <- memberships$module[memberships$node_type == "ASV"]
column_labels <- memberships$module[memberships$node_type == "Molecular"]
web <- 1L * (phi >= settings$edge_threshold)
edges <- sum(web)
modules <- sort(unique(na.omit(c(row_labels, column_labels))))
manual_q <- 0
for (module_id in modules) {
  rows <- which(row_labels == module_id)
  columns <- which(column_labels == module_id)
  within_edges <- sum(web[rows, columns, drop = FALSE])
  row_degree <- sum(rowSums(web)[rows])
  column_degree <- sum(colSums(web)[columns])
  manual_q <- manual_q + within_edges / edges -
    row_degree * column_degree / edges^2
}
stopifnot(abs(manual_q - observed$modularity) < tolerance)

# At a converged fit, moving any single node cannot raise modularity.
active_rows <- which(rowSums(web) > 0)
active_columns <- which(colSums(web) > 0)
active <- web[active_rows, active_columns, drop = FALSE]
b <- active - outer(rowSums(active), colSums(active)) / edges
row_scores <- t(rowsum(t(b), column_labels[active_columns]))
column_scores <- t(rowsum(b, row_labels[active_rows]))
row_gain <- sum(apply(row_scores, 1, max)) / edges - manual_q
column_gain <- sum(apply(column_scores, 1, max)) / edges - manual_q
stopifnot(abs(row_gain) < tolerance, abs(column_gain) < tolerance)

# 4. Check all nulls, and that the pilot reproduces at the same per-run seeds ---
nulls <- read_csv(file.path(results_dir, "null_runs.csv"),
  show_col_types = FALSE)
margin_schemes <- c("graph_fixed_degrees", "molecular_fixed_margins")
stopifnot(nrow(nulls) == 4L * settings$n_null, all(nulls$successful),
  all(nulls$margins_preserved[nulls$scheme %in% margin_schemes]))
pilot_available <- file.exists(file.path(pilot_dir, "null_runs.csv"))
reproduced_pilot_runs <- 0L
if (pilot_available) {
  pilot <- read_csv(file.path(pilot_dir, "null_runs.csv"),
    show_col_types = FALSE)
  comparison <- inner_join(pilot, nulls,
    by = c("scheme", "run", "seed", "module_seed"),
    suffix = c("_pilot", "_full"))
  stopifnot(nrow(comparison) == nrow(pilot))
  columns <- c("positive_edges", "negative_edges", "active_asv_patterns",
    "active_molecular_patterns", "modularity", "modules", "converged",
    "changed_fraction")
  for (column in columns) {
    pilot_values <- comparison[[paste0(column, "_pilot")]]
    full_values <- comparison[[paste0(column, "_full")]]
    stopifnot(isTRUE(all.equal(pilot_values, full_values,
      tolerance = tolerance)))
  }
  reproduced_pilot_runs <- nrow(comparison)
}

validation <- tibble(
  toy_block_modularity = toy$modularity,
  maximum_phi_error = phi_error,
  objective_error = abs(manual_q - observed$modularity),
  row_update_gain = row_gain,
  column_update_gain = column_gain,
  checked_null_runs = nrow(nulls),
  pilot_available,
  reproduced_pilot_runs,
  passed = TRUE
)
write_csv(validation, file.path(results_dir, "numerical_validation.csv"))
message("All bipartite numerical and reproducibility checks passed.")
