# HJA synoptic: working instructions

This repository covers the 2016 HJ Andrews microbial and sediment survey.
Start with `README.md` for the run order and `analysis/METHODS.md` for what the
figures measure. History, exploratory checks, plans, and the dated log are in the
project notes, `~/Dropbox/work/project_notes/hja-synoptic/`; keep them out of this
file.

## Working with Nathan

Read the current synced Dropbox files under `work/style_notes/` when available:
`programming_style.md`, `nathan_writing_style_guide.md`,
`claude_working_notes.md`, and `agent_notes.md`. New explicit user instructions
win. Check in briefly that these project instructions are visible and understood.

- Write clear, mostly linear R with established packages, one package per line,
  a numbered settings block, numbered workflow sections, and explanatory comments.
- Use `here::here()` paths; analysis scripts run directly in Positron without
  arguments. Resource variables may set CPUs, never hidden analytical choices.
- Put analysis and its plots together. Keep every script in `analysis/`, numbered
  in run order, with the launcher of a cluster script beside it. README has the
  run-order table; update it with any change. Avoid separate formatting scripts
  or wrappers.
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

- Planktonic libraries and four suspect porewater libraries are excluded in
  `01_sample_manifest.R`, which records why. The suspect libraries' cause is
  unresolved: do not call contamination confirmed or exclude all Plate 2
  libraries. Plate is technical QC, never an ecological covariate.
- `04_microbial_tables.R` draws the single 10K table (seed 2016; 76 samples,
  33,602 ASVs) and makes every definition that figures share: cohort, stream
  groups, sediment–porewater pairs, and soil-core ASVs. Change them only there.
- Stream groups are headwater (orders 1–2) and downstream (orders 3–5). Order 3 is
  not a headwater; do not group it with orders 1–2, even as a sensitivity check.
- UniFrac and iCAMP use a midpoint root applied after pruning. iCAMP sets its
  bins by cutting the tree at (largest tip distance - ds) / 2 from the root, so
  another root breaks the ds limit. Only the tree figure is rooted on Archaea.
- Only two dissimilarities are used, so that a reader meets one measure per
  question: weighted UniFrac for every comparison among microbial communities, and
  binary Jaccard, divided into replacement and richness difference (Podani), for
  microbes against molecules. Do not add another measure, companion distance, or
  second way of dividing Jaccard, including as a sensitivity check.
- FT-ICR analyses use presence or absence. Site 43 lacks FT-ICR; retain it in
  sediment-only microbial analyses. Compare microbial and molecular results on
  the same 33 sites.
- Figures are built at printed size from `analysis/figure_style.R`. Composites use
  flat `wrap_plots(design = ...)` layouts, because nested patchworks hide fixed
  panel sizes from the canvas measurement.
- `04_microbial_tables.R` and `11_fig4_fig5_soil_core.R` are references for script
  style.
- The Spearman Mantel test of microbial against molecular Jaccard (33 matched
  sites; unrestricted and within-stream-order permutations) is retained in
  `09_fig2_molecular_gradients.R` to test for a microbe–molecule association.
- Stream-group tests of microbial composition (PERMANOVA and PERMDISP, headwater
  against downstream) and the drainage-area Mantel test are retained in
  `08_fig1_habitats.R` for both sediment and porewater, on weighted UniFrac.
- The co-occurrence network, molecular transformation, molecular group dispersion,
  distance-decay, and Procrustes analyses were removed and are in Git history at
  commit a8818e9. The Hellinger, unweighted UniFrac, and taxonomic-rank analyses
  were removed later and are at commit b141dad. Do not restore or rerun them.

## How to state the results

- The supported results are habitat contrasts on the 18 paired sites. Network
  position shows no clear effect in first detection, sediment or porewater
  composition, soil sharing, or iCAMP, and a null here does not establish
  equivalence.
- Do not claim longitudinal differences in microbial composition. Headwater and
  downstream sites show no detectable difference in composition or in variability
  among sites, in sediment or in porewater.
- Feature count is detected features per unit sediment, not chemodiversity. It
  follows sediment organic content, and drainage area adds nothing beyond that.
  The direct decline with drainage area is the weakest link: it passes on the 33
  matched sites and not on all 44.
- Molecular richness difference, not replacement, rises along flow paths. Do not
  call this a nested subset; a null-model check did not support it.
- Microbial and molecular Jaccard show no detectable association in bulk sediment.
  Do not say that microbes and molecules are independent or unrelated.
- Say "shared with soil", not "from soil". Most soil-core sediment reads come from
  ASVs more abundant in sediment than in soil. First detection does not establish
  movement or source fractions.
- The soil share of first detections grows with the number of soils sampled.
  Report that with the share; the contrast between sediment and porewater does not
  depend on it.

## Data not used in the manuscript

- Solute tracer curves in `data/tracer_2016/` are gitignored and can be downloaded
  again from `hydroshare_file_manifest.tsv`
  ([HydroShare](https://doi.org/10.4211/hs.6cc9446b42b34c99935ca9647253ab4a),
  CC BY 4.0). They detect shallow exchange, not porewater at 50–65 cm.
- Screen stable isotopes for evaporation (d-excess < 5 per mil) before use.
- The project notes hold the exploratory checks on both.

## Cluster use and authorization

Host: `niw7@lugh`. Checkout: `/mnt/home/niw7/scratch/GitHub/hja-synoptic`
(`scratch` resolves to `/mnt/scratch/wisnoskilab`). Jobs use R 4.6.1
(`module load R/4.6.1`, the default) with dada2 1.40; user packages are under
`~/R/x86_64-pc-linux-gnu-library/4.6`. FastTree 2.2.0 is at
`~/scratch/shared/bioinformatics/FastTree/FastTree`; its job loads `openmpi4`.

Before **every** remote action, show the exact command, host, and effect and
wait for explicit approval, including read-only checks, transfers, cleanup,
installation, submissions, and cancellations. Keep each approved action separate.
Before a job, also show its full script, partition, CPUs, memory, walltime, and
expected runtime or state that it is unknown. Prefer `sbatch` for substantial
work; cap arrays at five concurrent tasks. Inspect local/remote status before
approved synchronization, preserve unrelated files, and never use destructive sync.

The completed results come from jobs 473451 (DADA2), 474272 (tree), and 474343
(iCAMP); the project notes give their commits, run times, and memory.

Never edit a script while it is running. Create `logs/` before submissions. Do not
reuse distance caches or checkpoints from an earlier ASV catalog: ASV IDs are
renumbered in each run, so an old cache can match IDs while describing different
sequences.
