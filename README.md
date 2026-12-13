# HJA synoptic: 2016 microbial and molecular ecology

Soil, hyporheic porewater, and sediment communities across the HJ Andrews
stream network. Start with the five figures in [figures/manuscript](figures/manuscript).

## Workflow

Every script is in `analysis/` and numbered in the order it runs. Open a script
in Positron and run it; paths use `here()`, settings are at the top, and nothing
needs arguments. All inputs and completed results are in the repository, so any
figure script (08 to 12) runs on its own, except that 10 reads a table from 08.

| Script | What it does | Where and how long | Main output |
| --- | --- | --- | --- |
| [01_sample_manifest.R](analysis/01_sample_manifest.R) | Matches sequence files to samples and sites, and records exclusions | Needs the raw read files; seconds | `data/derived/hja_2016_sample_manifest.csv` |
| [02_dada2.R](analysis/02_dada2.R) | Read quality, ASV inference, and taxonomy | Cluster ([02_dada2.sh](analysis/02_dada2.sh)); 36 hours | `results/dada2_2016/` |
| [03_site_and_molecular_inputs.R](analysis/03_site_and_molecular_inputs.R) | Environmental and FT-ICR tables for each site | Laptop; seconds | `data/derived/analysis_inputs/`, `data/derived/fticr_2016/` |
| [04_microbial_tables.R](analysis/04_microbial_tables.R) | ASV screening, the 10,000-read table, and the shared definitions: cohort, stream groups, habitat pairs, and soil-core ASVs | Laptop; seconds | `data/derived/microbial_diversity_2016/`, `data/derived/soil_porewater_sediment_2016/` |
| [05_phylogeny.R](analysis/05_phylogeny.R) | Alignment, then the master tree | Cluster ([05_phylogeny.sh](analysis/05_phylogeny.sh)); 2 hours | `results/phylogeny_2016/` |
| [06_unifrac.R](analysis/06_unifrac.R) | UniFrac distances | Laptop; seconds | `results/diversity_2016/tables/` |
| [07_icamp.R](analysis/07_icamp.R) | iCAMP assembly processes for every pair of samples | Cluster ([07_icamp.sh](analysis/07_icamp.sh)); 25 hours | `results/icamp_2016/` |
| [08_fig1_habitats.R](analysis/08_fig1_habitats.R) | Diversity, composition, and assembly by habitat | Laptop; seconds | [Figure 1](figures/manuscript/fig1_habitat_diversity_assembly.pdf) |
| [09_fig2_molecular_gradients.R](analysis/09_fig2_molecular_gradients.R) | Molecular richness and richness difference along flow paths | Laptop; seconds | [Figure 2](figures/manuscript/fig2_molecular_richness_difference.pdf) |
| [10_fig3_first_detection.R](analysis/10_fig3_first_detection.R) | Where each stream ASV is first detected | Laptop; seconds | [Figure 3](figures/manuscript/fig3_first_detection.pdf) |
| [11_fig4_fig5_soil_core.R](analysis/11_fig4_fig5_soil_core.R) | Soil-core ASVs in sediment and porewater | Laptop; seconds | [Figure 4](figures/manuscript/fig4_soil_affinity.pdf), [Figure 5](figures/manuscript/fig5_soil_core_lineages.pdf) |
| [12_figS_asv_tree.R](analysis/12_figS_asv_tree.R) | Phylogenetic overview (supplement) | Laptop; a minute | [ASV tree](figures/supplement/asv_tree/2016_asv_tree_circular.png) |

[figure_style.R](analysis/figure_style.R) holds the text sizes, panel sizes, and
figure exporter that scripts 08 to 12 share. Script 02 stops if its completed
result exists; script 07 reuses its completed result and starts a new run only
if that result is missing.

## Where things belong

- `analysis/`: the scripts above and the [methods guide](analysis/METHODS.md),
  which defines the measurements and the limits on interpretation.
- `config/`: DADA2 settings for each sequencing run, and the source column, name,
  and units of every environmental variable.
- `data/`: original inputs. `data/derived/`: tables built by scripts 01, 03, and 04.
- `results/`: analysis tables and completed cluster results.
- `figures/manuscript/`: the five figures. `figures/supplement/`: individual panels
  and supporting figures, listed in [its guide](figures/supplement/README.md).

Raw reads (`sequences/`) and the SILVA files are not tracked; see
[taxonomy references](reference/README.md). Analyses the manuscript does not use,
and the older mothur files, are in Git history at commit a8818e9.

## Sample set and interpretation

The fixed-10K cohort has **76 samples: 15 soil, 27 porewater, and
34 sediment**. Only soil, sediment, and porewater libraries are processed;
four suspect porewater libraries are excluded before DADA2, and the sample
manifest records the reason. The cause of the anomalies is unresolved.
There are 18 sediment–porewater pairs and 33 sediment microbial–molecular
matches; sediment site 43 has no molecular profile. Soils form a regional pool.

[Methods](analysis/METHODS.md) gives the definitions and interpretation limits
needed for the figures. Numerical results and diagnostics belong in the saved
tables rather than duplicated reports.
