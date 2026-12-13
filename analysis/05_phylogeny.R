# Align the screened ASV catalog for the master phylogeny. FastTree then builds
# the tree from this alignment in 05_phylogeny.sh, which runs this script first.
# The catalog holds every bacterial and archaeal ASV in the DADA2 run, before
# the 10,000-read threshold and rarefaction, so the tree does not change when
# the rarefied table does. 06_unifrac.R and 07_icamp.R prune it to the ASVs of
# their table.
library(here)
library(Biostrings)
library(DECIPHER)

# 1. Settings ------------------------------------------------------------------
catalog_path <- here("data", "derived", "microbial_diversity_2016", "asv_metadata_screened.csv")
alignment_path <- here("results", "phylogeny_2016", "asv_alignment_screened.fasta")

# The worker count describes the machine, not the analysis.
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))

# 2. Align ---------------------------------------------------------------------
catalog <- read.csv(catalog_path, stringsAsFactors = FALSE)
sequences <- DNAStringSet(catalog$sequence)
names(sequences) <- catalog$asv_id

# Progressive alignment only. The optional refinement passes each need a new
# all-by-all distance matrix, which is costly for tens of thousands of
# sequences and adds little for short sequences of one amplicon.
alignment <- AlignSeqs(sequences, iterations = 0, refinements = 0, processors = cores)

dir.create(dirname(alignment_path), recursive = TRUE, showWarnings = FALSE)
writeXStringSet(alignment, alignment_path)
