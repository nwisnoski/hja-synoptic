# HJA synoptic: working instructions

This repository covers the 2016 HJ Andrews microbial and sediment survey.
Start with `README.md` for the figure workflow and `analysis/METHODS.md` for
interpretation. Consult the actual checkout before relying on historical status.

## Working with Nathan

Read the current synced Dropbox files under `work/style_notes/` when available:
`programming_style.md`, `nathan_writing_style_guide.md`,
`claude_working_notes.md`, and `agent_notes.md`. New explicit user instructions
win. Check in briefly that these project instructions are visible and understood.

- Write clear, mostly linear R with established packages, one package per line,
  a numbered settings block, numbered workflow sections, and explanatory comments.
- Use `here::here()` paths; analysis scripts run directly in Positron without
  arguments. Resource variables may set CPUs, never hidden analytical choices.
- Put analysis and its plots together. Keep the numbered main workflow in
  `analysis/`, input construction in `analysis/preparation/`, and additional
  analyses in `analysis/supporting/`. Avoid separate formatting scripts or wrappers.
- Figures go in `figures/manuscript/` or `figures/supplement/`; tables in
  `results/`; constructed inputs in `data/derived/`. Prefer inspectable CSV/TSV.
- Use white backgrounds, colorblind-safe palettes, no gray facet boxes, and
  vector PDF by default. Dense raster figures use 600 dpi and white backgrounds.
  Keep explanatory titles/footnotes in captions. Save individual panels.
- Give comparable panels consistent, pleasing aspect ratios and enough space;
  size the canvas around panels instead of squashing them. Preserve equal
  coordinate scales for ordinations and maps. Check the rendered figure set.
- Draw regression lines only for slopes passing the stated significance
  threshold, with multiplicity adjustment as appropriate; retain all tested
  slopes and observations in tables.
- Keep documentation short. Do not duplicate numerical output across reports.
  Keep only workflow, input provenance, methodological definitions, and necessary
  interpretation limits. Write American English with precise, calibrated claims.
- Save substantive results, required inputs, and meaningful diagnostics. Avoid
  separate CSVs for duplicate plot data, settings already declared in scripts,
  or simple summaries of saved tables. Remove outputs of retired workflows.
- Preserve unrelated changes and all raw inputs. Encode translations, exclusions,
  and transformations reproducibly. Keep completed DADA2 outputs and the master
  phylogeny intact. Do not rerun expensive processing without reason and authority.
- Validate readability changes against the same inputs, settings, and seeds.
  Never edit running scripts. Benchmark before proposing cluster computation.
- Retain failed runs and flagged diagnostics. Do not blanket-ignore `results/`.
- Use `stopifnot()` only where a mistake would otherwise pass silently (row
  alignment, reused expensive results, counts written into labels), each with
  a comment saying why. No input checksums or one-time cross-checks.
- Obtain approval of exact files and commit message before committing. Use simple
  descriptive subjects without Conventional Commit prefixes or `Co-Authored-By`.
  Push only with separate authorization.
- Later surveys belong in separate repositories; do not add 2025 workflows here.

## Current analytical decisions

- DADA2 processes only the 92 soil, sediment, and porewater libraries
  (`results/dada2_2016/`). Planktonic libraries (scope) and four suspect
  porewater libraries are excluded in `preparation/01_sample_manifest.R`, which
  records why. The suspect libraries' cause is unresolved; do not call
  contamination confirmed or exclude all Plate 2 libraries. Plate is technical
  QC, never an ecological covariate.
- `preparation/04_microbial_tables.R` draws the single 10K table (seed 2016):
  76 samples and 33,602 ASVs (15 soil, 27 porewater, 34 sediment); the screened
  catalog (Bacteria and Archaea, no organelles, 250-256 bp) has 48,421 ASVs. `01_prepare_cohort.R` labels the cohort and audits
  the pairs; it removes no samples.
- UniFrac and iCAMP use a midpoint root applied after pruning. iCAMP sets its
  bins by cutting the tree at (largest tip distance - ds) / 2 from the root, so
  another root breaks the ds limit. Only the tree figure is rooted on Archaea.
- There are 18 sediment–porewater pairs and 33 microbial–molecular sediment
  matches. Site 43 lacks FT-ICR; retain it in sediment-only microbial analyses.
- FT-ICR ecological analyses use presence/absence. Intensity and feature counts
  are detection/QC diagnostics, not calibrated richness. Formulas are not confirmed
  metabolites; network associations do not establish direct interactions.
- Soils are a regional pool. Soil 04 lacks GPS and `hja2016_200` is unresolved.
  First detection does not establish movement or source fractions. Align exact
  sites and balancing selections before comparing microbial and molecular results.
- The stable group is concentrated on channels draining Lookout Mountain (the
  Lookout branch and KC tributary) and nearly absent from the north branch. It
  was selected by co-occurrence, so its microbial–molecular concordance is not
  an independent result; a metabolic guild has not been established.
- Figure 4 (`04_soil_sharing.R`, with Figures 3 and 5) shows soil-core ASVs (5+ of 15 soils, defined
  from soils alone) as a diffuse component of sediment across the catchment.
  Say "shared with soil", not "from soil".
- Solute tracer breakthrough curves are in `data/tracer_2016/`, gitignored and
  redownloadable from the tracked `hydroshare_file_manifest.tsv`
  ([HydroShare](https://doi.org/10.4211/hs.6cc9446b42b34c99935ca9647253ab4a),
  CC BY 4.0). Field methods: [Ward et al. 2019 ESSD](https://doi.org/10.5194/essd-11-1567-2019);
  exchange analysis: [Ward et al. 2019 HESS](https://doi.org/10.5194/hess-23-5199-2019).
  About half the files are raw logger `.xlsx` exports (GMT-07:00), not CSV.
  Slug metrics detect flow paths of about 0.35 m and at most 2.8 h (HESS), not
  porewater at 50–65 cm. An exploratory check found no branch difference in
  recovery, spread, or tailing (3 usable north-branch reaches; not in a script).
- Stable isotopes: 12 of 119 water samples fall on an evaporation line
  (d-excess < 5 per mil, including stream water at sites 74, 82, and 169).
  Screen them before use. After screening, porewater matches stream water
  (rho = 0.94), so the isotopes do not detect a distinct groundwater source at
  sampling depth.

## Review of November 15, 2026

Checks against the saved tables. Figure numbers follow the order set on
November 19: (1) diversity, composition, and iCAMP (`02`); (2) molecular
gradients (`03`); (3) first detection, (4) soil-shared taxa, and (5) soil-core
lineages (all `04_soil_sharing.R`; Figure 5 was split from Figure 4 on
November 27). Manuscript PDFs are named `fig1_` to `fig5_` so they sort.

- Equal-feature Jaccard dispersion tracks detected feature count (Spearman
  rho = 0.95 across the 33 sites). Thinning binary detections removes more of a
  richer profile. It is retained in script 03 only as a diagnostic. No
  complete-data view shows a network-group dispersion difference for molecules
  or microbes. Raup–Crick was tried, saturated at zero, and removed.
- Figure 2 now shows the supported pattern on the 33 matched sites: sediment
  organic content declines with drainage area, feature count follows organic
  content, and drainage area adds nothing once organic content is in the model.
  Fixed sediment mass does not standardize carbon, so treat feature count as
  detected features per unit sediment, not chemodiversity.
- The direct feature-count decline with drainage area is the weakest link: it
  passes on the 33 matched sites (P = 0.033) and not on all 44 (P = 0.063).
- Figure 2 (rebuilt November 16) partitions binary Jaccard into replacement and
  richness difference (Podani–Carvalho, `adespatial::beta.div.comp`) for both
  data types. Richness difference is 60% of molecular and 10% of microbial beta
  diversity. Among the 120 flow-connected pairs, the molecular richness-difference
  share rises with watercourse distance (r = 0.48) and is flat among unconnected
  pairs; microbes show neither. Replacement is bounded by 1 minus richness
  difference, so its fall along flow paths is not a separate result. Panels:
  organic content and drainage area, feature count and organic content, and the
  richness-difference share against watercourse distance for each data type.
- Avoid "nested subset" as a finding. Pairwise Baselga nestedness tracked the
  difference in log feature count (r = 0.97), and site NODF ordered by drainage
  area is slightly below a curveball null that fixes site richness and feature
  prevalence (53.3 against 53.7–53.9; terminal check, not in a script). Along
  flow paths the downstream site is the poorer one in 97 of 120 pairs.
- `supporting/10_distance_decay.R` now tests only microbial Hellinger and
  molecular Jaccard, reading pair separations from script 03. Over all pairs,
  decay is weak (Mantel r = 0.12–0.17); among flow-connected pairs molecular
  Jaccard rises with channel distance (r = 0.58). Flow-connected pairs
  concentrate on the five mainstem sites.
- Every figure is built at printed size from `analysis/figure_style.R` (November
  16): black plain text, 9-point titles and 8-point tick and legend labels,
  2.1 x 1.6 in standard panels, 2.6 x 2.0 in panels for overlays, map and
  ordination heights from the data ranges, canvas measured around the panels.
  Composites use flat `wrap_plots(design = ...)` layouts; nested patchworks hide
  fixed panel sizes from the measurement.
- Open question: whether the four-panel Figure 2 is final. The direct
  feature-count decline with drainage area is a supplementary panel.
- Scripts 01-04 and `figure_style.R` were restyled for readability on
  November 21, and their checks cut to the few that guard silent errors on
  November 22; both reproduce every table and figure exactly. The supporting
  scripts and the iCAMP 01 and 03 scripts followed on November 22 and also
  reproduce exactly; the iCAMP inference block was left verbatim. Preparation
  scripts were already in this style and were not changed.
  `01_prepare_cohort.R` is the reference for the style.
- The Figure 1C–D porewater–sediment iCAMP contrast does not vary with porewater
  Hill diversity, pre-rarefaction depth, or plate.
- The mapped group is present at 17 sediment sites and nearly absent at 17. This
  is unrelated to plate, depth, feature count, or sampling date. The network's
  association counts do not exceed either profile-shuffle null, so its overlay
  map was retired from the main text (November 16).
- Figure 4 (rebuilt November 16): map of the soil-core read share and the share
  against drainage area in sediment and paired porewater. Figure 5: the 25
  soil-core lineages most abundant in soil, ordered from soil-dominant to more
  abundant in sediment. Most soil-core ASVs are more abundant in soil, but 63% of soil-core
  sediment reads come from ASVs more abundant in sediment than in soil: frame the
  figures as shared taxa, not soil input. The share is higher in sediment than in paired
  porewater, does not co-vary between the two habitats, and shows no
  drainage-area, branch, or clear spatial trend.
- Tried and not carried forward (November 16; recoverable from commit
  b9b5a4d and the conversation record, not in a script): a soil-core against
  soil-absent distance-decay contrast (robust across definitions but modest and
  developed during analysis); a sediment-only class (absent from soil and
  porewater) and its association with cold, isotopically light stream water
  (exploratory, about 40 tests); the 38-ASV group in Figure 4 and its
  Gemmatimonadia enrichment; a separate taxonomic figure for that group. The 38-ASV group was
  selected by co-occurrence with molecules; only 14 of its ASVs are absent from
  both soil and porewater, so do not call it sediment-specific.
- Exploratory, not in a script: in a selection-adjusted check, the network's
  largest module exceeded profile-shuffle expectation (P = 0.02 unrestricted,
  0.04 within order). Rerunning the network with a prevalence floor of 5 found a
  complementary, soil-shared module at the eight sites with the highest
  soil-core share; it is seed-dependent and unscreened.
- Network position returns no detectable effect in first detection, iCAMP,
  microbial dispersion, porewater composition, or soil sharing. The supported
  results are habitat contrasts on the 18 paired sites. Five mainstem sites
  limit power; a null here does not establish equivalence.
- Porewater uses the same square marker and blue in Figures 1, 3, and 4. Figure fixes pending: the
  supplementary dispersion panels reuse the habitat colors for network groups;
  Figure 3 splits the soil first detections into soil-core (5+ of 15 soils)
  and non-core ASVs; the total soil share grows with the number of soils
  sampled (70% of sediment reads with 15 soils, about 42% with 3), while the
  sediment-porewater contrast holds in every three-soil draw.
  Figure 1 habitat tests use the plotted weighted UniFrac (R2 0.35-0.43),
  with Hellinger retained as a companion.

## Cluster continuity and authorization

Host: `niw7@lugh`. Checkout: `/mnt/home/niw7/scratch/GitHub/hja-synoptic`
(`scratch` resolves to `/mnt/scratch/wisnoskilab`). New jobs use cluster R
4.6.1 (`module load R/4.6.1`, the default) with dada2 1.40; user packages are
under `~/R/x86_64-pc-linux-gnu-library/4.6`. The completed jobs and their
launchers (iCAMP, phylogeny, the August DADA2 run, the December 8 truncation
check) used R 4.4.0. FastTree 2.2.0 is at
`~/scratch/shared/bioinformatics/FastTree/FastTree`; its job loads `openmpi4`.

Before **every** remote action, show the exact command, host, and effect and
wait for explicit approval, including read-only checks, transfers, cleanup,
installation, submissions, and cancellations. Keep each approved action separate.
Before a job, also show its full script, partition, CPUs, memory, walltime, and
expected runtime or state that it is unknown. Prefer `sbatch` for substantial
work; cap arrays at five concurrent tasks. Inspect local/remote status before
approved synchronization, preserve unrelated files, and never use destructive sync.

DADA2 job **473451** (commit fa17cb2, R 4.6.1; 8 CPUs, 128 GB) completed
December 10 in 36.4 h with a peak of about 73 GB; its outputs are
`results/dada2_2016/`. Tree job 474272 (commit 3b720ed) rebuilt the master
tree from it in 1.7 h; the pooled iCAMP run (`run_icamp_reviewed_pool.sh`)
must be rebuilt on that tree. The sediment-only iCAMP run was retired on
December 11; the pooled run supplies the sediment maps. iCAMP scripts live in
`analysis/supporting/icamp/`. Never edit a script while it is running. Create
`logs/` before submissions. Distance caches and checkpoints from runs on the
previous ASV catalog must not be reused: ASV IDs were renumbered, so old caches
can match IDs while describing different sequences.
