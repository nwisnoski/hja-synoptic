# Rebuilding inputs

The completed inputs are already available. Use the main scripts in `analysis/`
for figures; rebuild preparation stages only when their inputs actually change.
Raw CSVs, workbooks, reads, completed DADA2 outputs, and the master tree stay intact
once built.

## Sequence and microbial inputs

Run these stages in numerical order when regenerating from raw reads:

| Script | Purpose and output |
| --- | --- |
| `01_sample_manifest.R` | Join the sequence index, environmental metadata, and soils; audit identity in `data/derived/hja_2016_mapping_issues.csv`. |
| `02_dada2.R` | Infer ASVs and assign SILVA taxonomy for the 92 soil, sediment, and porewater libraries using `config/dada2_run_config.csv`; output in `results/dada2_2016/`. |
| `03_dada2_summary.R` | Read retention by library and run, and ASV lengths. |
| `04_microbial_tables.R` | Screen Bacteria/Archaea, remove organelles, and construct fixed-10K tables in `data/derived/microbial_diversity_2016/`. |
| `05_align_asvs.R` | DECIPHER alignment of the screened catalog; `analysis/cluster/run_phylogeny.sh` runs it and then FastTree. Tree in `results/phylogeny_2016/`. |
| `06_unifrac.R` | Prune/root that tree in memory; save normalized weighted and unweighted distance tables in `results/diversity_2016/tables/`. |
| `07_molecular_tables.R` | FT-ICR presence or absence and compound-class fractions for the 44 sediment sites, in `data/derived/fticr_2016/`. Run after the environment steps below. |

DADA2 learns errors by technical sequencing plate and merges sequence tables
before chimera removal. `plot_quality_profiles.R` and the saved read retention at
candidate lengths (`results/dada2_2016/truncation_candidates.csv`) support the
truncation lengths; `analysis/cluster/run_dada2.sh` runs the
quality profiles, 02, and 03 on the cluster.
Large reads under `sequences/` and SILVA reference files under `reference/`
are untracked; see [taxonomy references](../../reference/README.md).
The master tree covers the 48,421-ASV screened catalog. Do not reconstruct it
for individual figures.

## Environment and molecular inputs

```r
source(here::here("analysis", "preparation", "environment", "run_data_preparation.R"))
```

The four numbered steps inventory sources, prepare environment, filter FT-ICR,
and build the regional soil-pool tables. `environment/config.R`
defines source columns, units, mappings, and filters; `helpers.R` contains shared
preparation checks. Outputs and audits go to `data/derived/analysis_inputs/`.
The last step requires the completed DADA2 marker. The FT-ICR primary table
has 60 profiles and 4,760 features; its inclusion decisions are saved explicitly.

## Supporting scripts

- `supporting/icamp/01_reviewed_pool.R` holds the pooled iCAMP run. It reuses the
  completed result and can start inference if the result is absent. Figure 1 C–D
  reads its tables.
- `supporting/11_asv_tree.R` draws the supplementary phylogeny.

Reuse completed results when plotting. iCAMP and sequence processing are
substantial computations. `analysis/cluster/` contains batch launchers;
all remote actions require explicit approval.
A distance-cache descriptor is reusable only with matching input hashes, tip
order, a completion record, and numerical validation. Resume checkpoints only
within the same run with unchanged inputs, settings, and package version.
