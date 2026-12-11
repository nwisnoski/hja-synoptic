# UniFrac analysis of the 2016 microbial communities.
# Use the completed master tree; this script does not rebuild the phylogeny.

library(ape)
library(phyloseq)
library(here)
library(vegan)

# 1. Settings for the preserved source distance matrices.
data_dir <- here("data", "derived", "microbial_diversity_2016")
tree_file <- here("results", "phylogeny_2016", "asv_tree_screened_fasttree.nwk")
catalog_file <- file.path(data_dir, "asv_metadata_screened.csv")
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

# 3. Prune the completed tree and root it on the Archaea in memory.
# FastTree estimates an unrooted tree, whereas UniFrac requires a root. Rooting
# between Archaea and Bacteria does not depend on rare divergent ASVs, which
# attract a midpoint root. root() stops if the Archaea do not form one clade.
# The full tree on disk remains unchanged and is retained for iCAMP.
tree <- read.tree(tree_file)
if (!all(colnames(counts) %in% tree$tip.label)) {
  stop("Some ASVs in the 10K table are absent from the phylogeny.")
}
tree <- keep.tip(tree, colnames(counts))
catalog <- read.csv(catalog_file, stringsAsFactors = FALSE)
archaea <- intersect(catalog$asv_id[catalog$Kingdom == "Archaea"], tree$tip.label)
tree <- root(tree, outgroup = archaea, resolve.root = TRUE)

# 4. Calculate weighted and unweighted UniFrac.
physeq <- phyloseq(
  otu_table(counts, taxa_are_rows = FALSE),
  phy_tree(tree)
)
unweighted_unifrac <- UniFrac(physeq, weighted = FALSE)
weighted_unifrac <- UniFrac(physeq, weighted = TRUE, normalized = TRUE)

unweighted_matrix <- as.matrix(unweighted_unifrac)
weighted_matrix <- as.matrix(weighted_unifrac)
write.csv(
  data.frame(sample_id = rownames(unweighted_matrix), unweighted_matrix,
             check.names = FALSE),
  file.path(results_dir, "unifrac_unweighted_10k.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(sample_id = rownames(weighted_matrix), weighted_matrix,
             check.names = FALSE),
  file.path(results_dir, "unifrac_weighted_10k.csv"),
  row.names = FALSE
)

# 5. Ordinate distances with a Lingoes correction.
# UniFrac is not necessarily Euclidean, so use a Lingoes correction for PCoA.
unweighted_pcoa <- wcmdscale(
  unweighted_unifrac, k = 2, eig = TRUE, add = "lingoes"
)
weighted_pcoa <- wcmdscale(
  weighted_unifrac, k = 2, eig = TRUE, add = "lingoes"
)
unweighted_variance <- unweighted_pcoa$eig[1:2] /
  sum(unweighted_pcoa$eig[unweighted_pcoa$eig > 0])
weighted_variance <- weighted_pcoa$eig[1:2] /
  sum(weighted_pcoa$eig[weighted_pcoa$eig > 0])

unweighted_scores <- data.frame(
  sample_id = rownames(unweighted_pcoa$points),
  distance = "Unweighted UniFrac",
  pcoa1 = unweighted_pcoa$points[, 1],
  pcoa2 = unweighted_pcoa$points[, 2]
)
weighted_scores <- data.frame(
  sample_id = rownames(weighted_pcoa$points),
  distance = "Weighted UniFrac",
  pcoa1 = weighted_pcoa$points[, 1],
  pcoa2 = weighted_pcoa$points[, 2]
)
unifrac_scores <- rbind(unweighted_scores, weighted_scores)
unifrac_scores$site_code <- metadata$site_code[
  match(unifrac_scores$sample_id, metadata$sample_id)
]
unifrac_scores$habitat <- metadata$habitat[
  match(unifrac_scores$sample_id, metadata$sample_id)
]
write.csv(
  unifrac_scores,
  file.path(results_dir, "unifrac_pcoa_scores_10k.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    samples = nrow(counts),
    asvs = ncol(counts),
    reads_per_sample = rarefaction_depth,
    rooting = "Archaea outgroup after pruning to the 10K table",
    unweighted_pcoa1_percent = 100 * unweighted_variance[1],
    unweighted_pcoa2_percent = 100 * unweighted_variance[2],
    weighted_pcoa1_percent = 100 * weighted_variance[1],
    weighted_pcoa2_percent = 100 * weighted_variance[2]
  ),
  file.path(results_dir, "unifrac_summary.csv"),
  row.names = FALSE
)

# Reviewed manuscript ordinations are refit by analysis/02_habitat_diversity.R.
message("UniFrac distance and source-ordination tables complete.")
