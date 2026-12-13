# Methods needed to read the figures

Settings, seeds, transformations, sample selections, and diagnostics are kept
in the scripts and result tables. This guide defines what the figures measure.

## Samples and preparation

Figures distinguish soil, sediment, and hyporheic porewater (hereafter porewater).
Source metadata retain the original habitat code `hyporheic` for porewater samples.

DADA2 processes the 92 soil, sediment, and porewater libraries; four suspect
porewater libraries are excluded beforehand, with the reason recorded in the
sample manifest. ASVs are kept if SILVA assigns them to Bacteria or Archaea,
not to mitochondria or chloroplasts, and they are 250-256 bp long (the V4
amplicon is 253 bp). The 76 libraries with at least 10,000 such reads are
rarefied once to 10,000 (seed 2016). Plate is never an ecological
predictor. Contamination remains a hypothesis, not a diagnosis.

Sediment analyses retain all 34 eligible samples. Molecular analyses use
44 sediment profiles; direct comparisons refit on the identical 33-site
intersection. Site 43 lacks a molecular profile. Missing profiles remain
distinct from nondetections. Thirteen soils have resolved locations; soil 04
lacks GPS and `hja2016_200` has unresolved identity. All 15 enter regional sharing.

Stream sites form two network groups: headwater (stream orders 1–2) and
downstream (orders 3–5). `01_prepare_cohort.R` assigns them, and every script
reads its table. The split was chosen for balance: 19 and 15 sediment samples, 14
and 13 porewater samples, 11 and seven paired sites, and 24 and 20 molecular
profiles. Where the line falls matters for one quantity, porewater dispersal
limitation in iCAMP. On the paired sites it is 1.8 points higher among headwater
than downstream pairs (site-jackknife 95% interval -7.8 to 11.3), but 9.1 points
higher (3.3 to 15.0) if order 3 is grouped with the headwaters.

The [2016 preparation methods](https://doi.org/10.5194/essd-11-1567-2019)
describe three sequential water extractions of 500 mg sediment, pooled to 5 mL,
followed by PPL extraction and fixed acquisition settings. They do not report
matching extracts to a common carbon concentration.

FT-ICR ecology uses binary detections. The preparation filter retains assigned
formulas with measured mass 200–900, C13 <= 0, and positive intensity in at
least two of 60 profiles. Raw intensity is retained for QC. Detected-feature
counts depend on detection and are not calibrated molecular richness.

## Supplementary sampling coverage

Four map panels show the 13 located soils, 27 porewater libraries, 34 sediment
libraries, and 44 sediment molecular profiles. Black rings identify the 33
sediment sites with both data types. The two unmapped soils remain in the
regional inventory. Maps use equal coordinate scales.

## Figure 1: habitat diversity, composition, and assembly

The main alpha-diversity panel shows Hill q = 1, the exponential of Shannon
entropy; q = 0 and 2 remain supplementary. Weighted UniFrac PCoA subsets the completed normalized
distance matrix to the 76 samples and refits with a Lingoes correction. The
underlying master tree was pruned and midpoint-rooted in memory for UniFrac.
Supplementary Hellinger PCA is also refitted on the 76-sample cohort. Panel A
shows Hill diversity and panel B shows individual libraries in the weighted
UniFrac ordination, without centroid ellipses.

Panels C–D show inferred dispersal limitation and homogeneous selection,
respectively, from the completed reviewed soil–porewater–sediment iCAMP pool.
Both habitats use the same 18 sites: 11 headwater and seven downstream. Small
translucent points show all unordered within-group site pairs in each habitat (55
and 21 pairs), including same-segment pairs.
Each site pair receives the same horizontal jitter in both habitats and both
process panels; there is no vertical jitter. Large opaque points and connecting
lines show arithmetic means. Both panels use the same
0–60% scale; no significance tests or confidence intervals are attached.
Pairwise rows share sites. These
assignments depend on the null model and regional-pool definition; they do not
measure dispersal or selection rates or establish soil-to-stream transport.
A supplementary figure shows all five processes for the same sites; the iCAMP
methods are given below.

Habitat PERMANOVA and median-based, bias-adjusted PERMDISP use the plotted
weighted UniFrac distances, with Hellinger as a companion that ignores
phylogeny. Each distance has its own BH family for the overall test and three
pairwise contrasts. Unrestricted
permutations do not control geography or repeated sites; dispersion differences
limit a pure centroid interpretation, especially with unequal group sizes
([Anderson and Walsh, 2013](https://doi.org/10.1890/12-2010.1)). Hellinger is
Euclidean distance between square-root relative-abundance profiles, with range
0 to sqrt(2) ([Legendre and Gallagher, 2001](https://doi.org/10.1007/s004420100716)). The 18-site
sediment–porewater test conditions on site and exchanges habitat labels only within site.

Script 02 also retains porewater environmental Mantel checks, which exchange
whole site labels and use separate eight-test BH families for unrestricted and
within-order permutations.

## Figure 2: molecular richness and richness differences along flow paths

All panels use the 33 matched sediment sites. Each panel has a fixed printed size
and the canvas is measured around the panels. Panels A and B relate sediment
organic content, detected feature count, and drainage area by least-squares
regression of log10 variables; slopes are scaling exponents. Three simple
regressions (feature count on drainage area, organic content on drainage area,
feature count on organic content) form one BH family; the first is saved as a
supplementary panel. A joint model of feature count on organic content and
drainage area asks whether network position explains richness beyond organic
content. The same models on all 44 molecular sites are a check, and ASV richness
at equal sequencing depth is the microbial contrast. Sites are treated as
independent, although some share stream segments.

Extracts used a fixed sediment mass, not a common carbon concentration, and
feature count tracks total signal intensity. Feature count is therefore detected
features per unit sediment, not calibrated molecular richness. More organic
sediment may yield more features through detection alone.

Panels C and D use presence and absence for both data types. Binary Jaccard
dissimilarity between every pair of sites (528 pairs) is the sum of replacement,
where each site holds features or ASVs the other lacks, and richness difference,
where one site holds more than the other (Podani and Schmera, 2011;
[Carvalho et al., 2012](https://doi.org/10.1111/j.1466-8238.2011.00694.x)).
Total beta diversity and the share from each component summarize each data type
over all pairs ([Legendre, 2014](https://doi.org/10.1111/geb.12207)). The
abundance-weighted form is not used: it measures differences in total abundance,
which are zero for samples rarefied to equal depth. Panels C and D plot each
pair's richness-difference share, its richness difference divided by its Jaccard
dissimilarity, against watercourse distance.

Pairs are flow-connected when their watercourse distance equals the difference
of their outlet distances, so water passes from one site to the other (120 of
528 pairs). The stream network is built from the surveyed centerline, joining
consecutive points within segments and segments at shared confluence points.
Graph distances to the outlet reproduce the centerline's own values; one
unsampled first-order segment (135) does not reach the outlet. Replacement,
richness difference, and the richness-difference share are each correlated with
watercourse distance and with the log drainage-area ratio, separately for
flow-connected and unconnected pairs, and the two slopes are compared. Null
distributions permute whole sites in the component matrix (9,999 permutations)
while separations and flow connections stay in place; tests are two-sided. For
each separation, slopes within pair sets and slope differences form separate BH
families. In panels A and B, fitted lines are drawn only for adjusted
P <= 0.05. In panels C and D, every flow-connected and unconnected slope is drawn
for comparison, solid for adjusted P <= 0.05 and dashed otherwise; lines span the
distances of the pairs they were fitted to.

Replacement cannot exceed one minus richness difference, so the two components
are not independent: where richness difference rises, replacement must fall.
Richness difference does not imply that the poorer site holds a subset of the
richer one. Flow-connected pairs are not independent either: each order-5 site
is connected to 13–29 others. The same detection limit applies as for feature
count, since lower-carbon extracts could lose rare features without any change in
the underlying molecular pool. The pattern is consistent with downstream loss of
site-specific terrestrial features
([Creed et al., 2015](https://doi.org/10.1139/cjfas-2014-0400)) but does not
establish it.

Molecular class fractions at the matched sites and at all 44 sites are
supplementary. Bars use workbook classifications and fractions of binary
detections. Formula classes are broad signatures, not identified structures or
confirmed metabolites.

## Figure 3: first detection

A single read establishes detection. Soil detections have precedence; remaining
ASVs are assigned at the first network group containing them: headwater, then
downstream. Sediment and porewater pools are parallel; ties remain
shared. The figure has sediment and porewater facets; bars summarize
percentages of ASV reads per library. Percentages of detected ASVs remain
supplementary. Soil first detections are split into soil-core ASVs, found in at
least five of the 15 soils (the Figure 4 definition), and non-core soil ASVs,
found in one to four. The total soil share grows with the number of soils in the
inventory; the soil-core part depends less on that effort. The split applies to
the full inventory only, since three soils per draw are too few for the same rule.
The 1,000 balanced draws select three libraries in each of four stream
habitat–network cells and three soils, rebuilding the inventory each time.
Draw quantiles describe sampling sensitivity, not confidence intervals.
This inventory does not establish contributing drainage, transport direction,
source proportions, viability, or recruitment. It adapts the inventory framework
of [Ruiz-Gonzalez et al. (2015)](https://doi.org/10.1111/ele.12499).

The supplementary paired soil-sharing plot connects percentages for sediment
and porewater at each of the 18 paired sites. Sharing is the percentage of reads belonging to ASVs
detected in any of the 15 soils. Its two-sided test exchanges habitat labels
within sites and tests the mean paired difference. This plot tests the habitat
contrast underlying the soil component of Figure 3; it is not independent
corroboration of that inventory. Script 02 retains 1,000 three-soil draws with
receiving communities fixed, plus drainage regressions on stream-segment means
with a four-test BH correction; fitted lines require adjusted P <= 0.05.

The supplementary taxonomic-resolution plot shows individual same-site
Hellinger distances as thin gray lines and their mean as a single black line,
from ASV through genus, family, order, class,
and phylum across the 18 pairs.
The mean curve for comparisons to the other 17 sediments nearly overlaps the
same-site curve at every rank and is omitted for clarity;
both comparisons remain in the saved tables and supplementary sensitivity plot.
Aggregation sums counts before the Hellinger transformation; its expected
reduction in distance does not itself
demonstrate ecological convergence. Taxa are grouped by complete lineage
prefixes to avoid conflating homonyms. ASVs with missing or generic unresolved
labels at any rank in the prefix remain ASV-specific, preserving every read
without treating unclassified taxa as shared. Sample-level classification
coverage is saved. A supplementary sensitivity retains the same ASVs with
complete genus lineages at every rank, renormalizing each sample.

Tests permute intact porewater profiles among sediment sites, globally and
within exact stream order, using the same 9,999 permutations at every rank and
in both read scopes. Each scope and null has its own six-rank BH family.
The ASV-level Hellinger, UniFrac, and read-sharing comparison in script 02 has
four metrics corrected separately per null. No detectable enhancement of
same-site resemblance does not establish equivalence, temporal transience,
or sediment retention of a local signal.

## Supporting figure: phylogenetic overview

`supporting/11_asv_tree.R` draws the master tree pruned to the 33,602 ASVs of
the 10K table and rooted on the Archaea. Lineages are phyla, with
Pseudomonadota split into classes and the Archaea kept together. Labeled clades
are the largest with at least 200 ASVs and at least 95% of them from one
lineage; the 28 clades do not overlap and hold 88% of the ASVs. When a lineage
forms several clades, a clade is named for its class if that class makes up at
least 90% of it. Rings show the share of each clade's ASVs detected in any
sample of a habitat; shares can sum to more than 100%, and they depend on
sampling effort (15 soil, 27 porewater, and 34 sediment samples), so compare
clades within a ring. Short V4 reads do not resolve deep branching order. The
figure is descriptive and carries no tests. Clade values are in
`results/diversity_2016/tables/asv_tree_clades.csv`.

## Figure 4: soil-shared taxa in sediment across the stream network

`04_soil_sharing.R` calls an ASV soil-core when it occurs in at least five of
the 15 reviewed soils. The class uses the soil samples only, so the sediment
data it is tested on play no part in defining it. Its share of a sample's
10,000 reads is measured for all 34 sediment and 27 porewater samples, counting
every soil-core ASV. Occurrence in soil does not establish origin or movement;
soil-core ASVs may be habitat generalists.

Each soil-core ASV is also classed by whether its mean abundance is higher in
sediment than in soil, and the share of soil-core sediment reads from ASVs more
abundant in sediment is recorded. This split does not depend on which lineages
Figure 5 shows; selecting lineages by soil abundance makes most of them appear
diluted in sediment by construction.

Sediment and porewater shares are compared at the 18 paired sites by exchanging
habitats within sites (9,999 sign flips). Spatial structure in the sediment
share uses Moran's I with inverse watercourse-distance weights. Each sample is
assigned to the north branch (above segment 134), the Lookout branch (above
segment 39), or the channels below their fork, from the same stream graph as
Figure 2. Drainage-area trends use Spearman correlations; the six site tests
form one BH family.

## Figure 5: soil-core lineages in soil, sediment, and porewater

Figure 5 shows the 25 soil-core lineages with the highest mean percentage of
soil reads, so it shows the lineages that dominate soils rather than taxa rare
in soil; together they hold 69% of soil-core reads in soil. Each lineage sums
its ASVs' mean percentages in soil, sediment, and porewater, drawn on a log
axis; a zero is not drawn. Rows are ordered by the ratio of soil to sediment
abundance, from soil-dominant lineages at the top to lineages more abundant in
sediment than in soil below the dashed line. A lineage is the family, or
"Unclassified" at the lowest assigned rank; SILVA placeholder families are
named by their order.

## iCAMP inference

`analysis/supporting/icamp/01_reviewed_pool.R` contains the pooled analysis of
the 76-sample cohort: soil, hyporheic porewater, and sediment. It uses the
fixed-10K counts and 1,000 randomizations (seed 2016), midpoint
rooting after pruning (which iCAMP's bin cut assumes), bMPD/Confidence, within-bin phylogenetic randomization,
across-all taxonomic randomization, minimum bin size 24, and ds = 0.2. It
requires iCAMP 1.9.1 and a distinct, validated distance cache. Saved
assignments are reused when plotting.

The regional abundance weights are mean relative abundances across all 76
samples, following the iCAMP default; habitats receive weights proportional
to their sample counts. Including soils and porewater in the regional pool
sets the ASV pool, bins, and null reference; it is not source attribution or a
test of directional soil-to-stream dispersal.
All soils remain in the regional pool, including unresolved identity/GPS flags.

Figures use only sediment-sediment or porewater-porewater pairs from the pooled
run, on the 18 shared sites (11 headwater and seven downstream),
and compare the same within-group site pairs in both habitats. Lines connect
descriptive group means; no significance tests or confidence intervals are
attached. The residual category includes drift and other processes. These
assignments are relative process importance under the
[iCAMP framework](https://doi.org/10.1038/s41467-020-18560-z), not measured local
rates or evidence of transport direction.
