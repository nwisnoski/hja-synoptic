# Weighted UniFrac distances between the 2016 microbial communities, the one
# dissimilarity used for microbe-only comparisons. 08_fig1_habitats.R ordinates
# and tests them.
# Use the completed master tree; this script does not rebuild the phylogeny.

library(ape)
library(phangorn)
library(phyloseq)
library(here)

# 1. Settings.
data_dir <- here("data", "derived", "microbial_diversity_2016")
tree_file <- here("results", "phylogeny_2016", "asv_tree_screened_fasttree.nwk")
results_dir <- here("results", "diversity_2016", "tables")
rarefaction_depth <- 10000L

# 2. Read and align the fixed-depth counts and sample metadata.
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

metadata <- read.csv(
  file.path(data_dir, "sample_metadata.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
counts_table <- read.csv(
  file.path(data_dir, "asv_counts_10k.csv"),
  check.names = FALSE
)
rownames(counts_table) <- counts_table$asv_id
counts_table$asv_id <- NULL
counts <- t(as.matrix(counts_table))
storage.mode(counts) <- "integer"

metadata <- metadata[match(rownames(counts), metadata$sample_id), ]
if (anyNA(metadata$sample_id) || !all(rowSums(counts) == rarefaction_depth)) {
  stop("The 10K count table and sample metadata are not aligned.")
}

# 3. Prune and midpoint-root the completed tree in memory.
# FastTree estimates an unrooted tree, whereas UniFrac requires a root. Prune
# to the ASVs in the 10K table and apply a midpoint root in memory. The full
# tree on disk remains unchanged and is retained for later iCAMP analyses.
tree <- read.tree(tree_file)
if (!all(colnames(counts) %in% tree$tip.label)) {
  stop("Some ASVs in the 10K table are absent from the phylogeny.")
}
tree <- keep.tip(tree, colnames(counts))
tree <- midpoint(tree)

# 4. Calculate normalized weighted UniFrac.
physeq <- phyloseq(
  otu_table(counts, taxa_are_rows = FALSE),
  phy_tree(tree)
)
weighted_unifrac <- UniFrac(physeq, weighted = TRUE, normalized = TRUE)
weighted_matrix <- as.matrix(weighted_unifrac)
write.csv(
  data.frame(sample_id = rownames(weighted_matrix), weighted_matrix,
             check.names = FALSE),
  file.path(results_dir, "unifrac_weighted_10k.csv"),
  row.names = FALSE
)

message("Weighted UniFrac distances complete.")
