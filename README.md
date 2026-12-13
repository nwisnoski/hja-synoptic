# HJA synoptic: 2016 microbial and molecular ecology

Soil, hyporheic porewater, and sediment communities across the HJ Andrews
stream network. Start with the five figures in [figures/manuscript](figures/manuscript).

## Figure workflow

The numbered scripts in `analysis/` contain the analyses and their plotting
code. Open them directly in Positron; paths use `here()` and need no arguments.
Run `01_prepare_cohort.R` first, then the figure scripts in order.

| Script | Figure | Main output |
| --- | --- | --- |
| [01_prepare_cohort.R](analysis/01_prepare_cohort.R) | Cohort labels and sediment–porewater pair audit | `data/derived/soil_porewater_sediment_2016/` |
| [02_habitat_diversity.R](analysis/02_habitat_diversity.R) | 1. Hill diversity (q = 1), weighted UniFrac, and matched-habitat iCAMP contrasts | [Diversity and assembly](figures/manuscript/fig1_habitat_diversity_assembly.pdf) |
| [03_molecular_gradients.R](analysis/03_molecular_gradients.R) | 2. Sediment molecular richness and richness differences along flow paths on the 33 matched sites | [Richness and richness difference](figures/manuscript/fig2_molecular_richness_difference.pdf) |
| [04_soil_sharing.R](analysis/04_soil_sharing.R) | 3. First detection of sediment and porewater taxa, with soil-core and non-core soil ASVs | [First detection](figures/manuscript/fig3_first_detection.pdf) |
| [04_soil_sharing.R](analysis/04_soil_sharing.R) | 4. Soil-shared taxa in sediment across the stream network | [Soil affinity](figures/manuscript/fig4_soil_affinity.pdf) |
| [04_soil_sharing.R](analysis/04_soil_sharing.R) | 5. Soil-core lineages in soil, sediment, and porewater | [Soil-core lineages](figures/manuscript/fig5_soil_core_lineages.pdf) |

The checkout contains the prepared inputs and completed results used by these
scripts. Script 02 uses saved UniFrac distances, reuses completed iCAMP
assignments, and supplies the paired soil-sharing test for 04; 03 fits the
molecular richness models, builds the stream network, tests replacement and
richness difference along flow paths, and draws the molecular-class panels;
04 builds the first-detection inventory, identifies soil-core ASVs from the
soil samples, and maps their share of sediment and porewater reads.
They do not rerun DADA2, phylogeny construction, or iCAMP.
Each script declares its packages and analytical settings at the top.
All figures share the text sizes, panel sizes, and exporter in
[figure_style.R](analysis/figure_style.R), so they print at journal size.
Figure 1 habitat tests use weighted UniFrac; other microbial abundance
comparisons use Hellinger distance. Figure 1 C–D compare
dispersal limitation and homogeneous selection for sediment and porewater on
the same 18 sites, reusing completed reviewed-pool iCAMP assignments.
Paired soil sharing, same-site taxonomic resolution, and classification coverage
remain supporting analyses in script 04.
The [supporting figure guide](figures/supplement/README.md) points to the sampling
map and individual figure panels.
The [methods guide](analysis/METHODS.md) defines the measurements and inference
limits; numerical results remain in the saved tables.

## Where things belong

- `analysis/preparation/`: sample mapping, completed sequence processing,
  microbial tables, phylogeny, and UniFrac. See its [preparation guide](analysis/preparation/README.md)
  only when inputs need rebuilding.
- `analysis/supporting/`: the pooled iCAMP run (`icamp/`) and the supplementary
  phylogeny (11).
- `analysis/cluster/`: batch launchers for sequence processing, phylogeny, and iCAMP.
- `figures/manuscript/`: the five selected figures. `figures/supplement/`:
  panels and supporting analyses in named subfolders; its guide lists entry points.
- `data/`: original inputs; `data/derived/`: constructed inputs.
  `results/`: analysis tables, saved selections, checksums, and checkpoints.

Analyses the manuscript does not use, and the older mothur files, are in Git
history at commit a8818e9.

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

## Completed iCAMP results

[The iCAMP result guide](results/icamp_2016/README.md) distinguishes the completed
reviewed-pool run used by Figure 1 and the supplementary iCAMP figures. Reuse completed
assignments when plotting. The reviewed-pool script can start expensive inference
if its completed result is absent.
