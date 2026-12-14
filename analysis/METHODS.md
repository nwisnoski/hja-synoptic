# Methods needed to read the figures

This guide defines what each figure measures and what it cannot show. Seeds,
settings, and plotting details are in the scripts; results are in the saved
tables. Permutation tests use 9,999 permutations, and BH is the
Benjamini–Hochberg correction within the stated family of tests.

## Samples

**Habitats.** Soil, stream sediment, and hyporheic porewater (hereafter
porewater; `hyporheic` in the data files).

**Microbial data.** DADA2 processes 92 libraries. Four suspect porewater
libraries are excluded beforehand, with the reason in the sample manifest;
contamination is a hypothesis, not a diagnosis. ASVs are kept if SILVA assigns
them to Bacteria or Archaea, not to mitochondria or chloroplasts, and they are
250–256 bp long (the V4 amplicon is 253 bp). The 76 libraries with at least
10,000 such reads are rarefied once to 10,000: 15 soil, 27 porewater, and 34
sediment. Eighteen sites have both sediment and porewater.

**Molecular data.** FT-ICR profiles exist for 60 sediment sites, 44 of them with
a sequenced sediment library and 33 with one in the 10,000-read table. Features
are kept if they have an assigned formula, a mass of 200–900, no 13C isotope
peak, and a detection in at least two of the 60 profiles. Analyses use presence
or absence. Extracts came from a fixed 500 mg of sediment
([Ward et al., 2019](https://doi.org/10.5194/essd-11-1567-2019)), and the source
does not report matching them to a common carbon concentration. Feature count
therefore measures detected features per unit sediment, not calibrated molecular
richness, and formulas are not confirmed metabolites.

**Soils.** The 15 soils are a regional pool, not paired with stream sites.
Thirteen have coordinates; soil 04 lacks GPS and `hja2016_200` has an unresolved
identity.

**Stream groups.** Sites are headwater (stream orders 1–2) or downstream (orders
3–5). Orders 3–5 form one group to balance the number of sites:

| Samples | Headwater | Downstream |
| --- | --- | --- |
| Sediment | 19 | 15 |
| Porewater | 14 | 13 |
| Sites with both | 11 | 7 |
| Molecular profiles | 24 | 20 |

**Dissimilarity.** Two measures are used, one for each kind of comparison:

| Comparison | Measure | Reason |
| --- | --- | --- |
| Microbial communities with each other (Figure 1) | Normalized weighted UniFrac | Uses abundance and relatedness |
| Microbial with molecular composition (Figure 2) | Binary Jaccard | Molecules have presence or absence only and no phylogeny |

Jaccard is divided one way, into replacement and richness difference. iCAMP
computes its own Bray–Curtis and phylogenetic distances inside its null models;
they are not analyzed separately.

## Figure 1: habitat diversity, composition, and assembly

**Panel A** shows Hill diversity of order 1, the exponential of Shannon entropy.
Orders 0 and 2 are supplementary.

**Panel B** is a principal coordinates analysis of weighted UniFrac with a Lingoes
correction. The master tree is pruned to the ASVs in the table and rooted at its
midpoint. Habitats are compared by PERMANOVA and by dispersion around habitat
medians (PERMDISP), overall and for each pair (one BH family of four tests for
each). These permutations do not control for geography or repeated sites, and
habitats differ in dispersion, so a significant PERMANOVA is not purely a
difference in centroids
([Anderson and Walsh, 2013](https://doi.org/10.1890/12-2010.1)). A paired test at
the 18 shared sites, which no figure shows, asks whether sediment and porewater
still differ when compared within sites. It conditions on site and exchanges
habitats within sites.

**Panels C–D** show the relative importance of the five assembly processes
inferred by [iCAMP](https://doi.org/10.1038/s41467-020-18560-z). The null model was run once
on all 76 samples, with 1,000 randomizations, the bMPD metric with Confidence
significance, phylogenetic randomization within bins, taxonomic randomization
across all bins, a minimum bin size of 24, and ds = 0.2. Regional abundances are
means across the 76 samples, so habitats count in proportion to their samples.
iCAMP gives process importance for pairs of samples. The figure compares sediment
and porewater on the same 18 sites and the same pairs of sites within each stream
group: C shows the 55 headwater pairs and D the 21 downstream pairs. Points are
means across site pairs, bars are interquartile ranges, and each line joins the
two habitat means of one process. Pairs share sites, so they are not independent
and no test is attached. "Drift and other processes" is what iCAMP leaves
unassigned to the other four, not a direct estimate of drift. The site pairs
behind dispersal limitation and homogeneous selection are supplementary.

iCAMP values are relative importance given the null model and the regional pool.
They are not rates, and including soil in the pool does not test transport from
soil to stream.

**Composition along the network** (tables only). Weighted UniFrac is compared
between headwater and downstream sites within each stream habitat, using all 34
sediment and 27 porewater samples. PERMANOVA asks whether composition shifts
between the groups, and PERMDISP asks whether sites vary more within one group
than the other (one BH family of two tests for each). One-sided Spearman Mantel
tests ask whether sites that differ more in drainage area differ more in
composition. In porewater they also cover seven measures of water chemistry and
hydrology. The Mantel tests permute sites freely and within stream order; the
eight porewater variables form one BH family under each scheme, and the single
sediment test is not adjusted. Spatial dependence among sites is not controlled,
and a null result does not establish that the groups are equivalent.

## Figure 2: molecular richness and richness difference along flow paths

All panels use the 33 sites with both data types.

**Panels A–B** are least-squares regressions of log10 variables, so slopes are
scaling exponents. Three simple regressions form one BH family: organic content
on drainage area, feature count on organic content, and feature count on drainage
area (supplementary). A joint model asks whether drainage area explains feature
count beyond organic content. The same models on all 44 molecular sites are a
check, and ASV richness is the microbial contrast. Sites are treated as
independent, although some share stream segments. Lines are drawn only for
adjusted P <= 0.05.

**Panels C–D** divide binary Jaccard dissimilarity between sites into replacement,
where each site holds items the other lacks, and richness difference, where one
site holds more than the other (Podani and Schmera, 2011;
[Carvalho et al., 2012](https://doi.org/10.1111/j.1466-8238.2011.00694.x);
[Legendre, 2014](https://doi.org/10.1111/geb.12207)). The panels plot richness
difference as a share of dissimilarity against watercourse distance. The
abundance-weighted form is not used, because it measures differences in total
abundance, which are zero after rarefaction.

Pairs of sites are flow-connected when water passes from one to the other (120 of
528 pairs). Each component is correlated with watercourse distance and with the
log ratio of drainage areas, separately for connected and unconnected pairs, and
the two slopes are compared. The null permutes whole sites while distances and
flow connections stay in place. For each separation measure, the slopes and the
slope differences are separate BH families. Solid lines mark adjusted P <= 0.05
and dashed lines do not.

Three limits apply:

- More organic sediment can yield more features through detection alone, and
  extracts with less carbon can lose rare features without any change in the
  underlying molecules.
- Replacement cannot exceed one minus richness difference, so a fall in one as the
  other rises is not a separate result. Richness difference does not imply that the
  poorer site holds a subset of the richer one.
- Flow-connected pairs are not independent: each order-5 site is connected to 13–29
  others.

The pattern is consistent with downstream loss of site-specific terrestrial
features ([Creed et al., 2015](https://doi.org/10.1139/cjfas-2014-0400)) but does
not establish it.

**Microbe–molecule association.** A Spearman Mantel test, which no figure shows,
asks whether pairs of sites that differ more in their ASVs also differ more in
their molecular features. It compares the binary Jaccard dissimilarities behind
Panels C–D and is one-sided for a positive association. Sites are permuted freely
and within stream order; the second asks whether an association remains beyond
differences among orders. Both describe bulk sediment, and a null result does not
establish that microbes and molecules are independent.

**Molecular classes** (supplementary) are fractions of detected features in the
workbook's classes. They are broad signatures, not identified structures.

## Figure 3: first detection

Each stream ASV is assigned to the first place it is detected: soil, then headwater
sites, then downstream sites. One read counts as a detection, and ASVs first found
in both stream habitats at the same step are shown as shared. The approach adapts
[Ruiz-Gonzalez et al. (2015)](https://doi.org/10.1111/ele.12499). Bars show mean
percentages of reads per sample; percentages of ASVs are supplementary.

Soil first detections are divided into soil-core ASVs, found in at least five of
the 15 soils, and non-core ASVs, found in one to four. The total soil share grows
with the number of soils sampled, and the soil-core part depends less on it.
A sensitivity analysis rebuilds the inventory 1,000 times from three soils and
three samples in each combination of stream habitat and group. Its ranges describe
sampling sensitivity, not confidence intervals.

First detection does not establish source, transport direction, contributing area,
viability, or recruitment.

**Paired soil sharing** (supplementary) compares the percentage of reads in ASVs
found in any soil between sediment and porewater at the 18 shared sites, exchanging
habitats within sites. It tests the habitat contrast behind the soil share in
Figure 3 and is not independent support for it. Soil sharing is also regressed on
drainage area using stream-segment means (four tests, one BH family).

**Same-site resemblance** (supplementary) asks whether porewater resembles the
sediment at its own site more than sediment elsewhere, by reassigning porewater
profiles among sites freely and within stream order. Resemblance is measured by
weighted UniFrac and by the percentage of porewater reads in ASVs detected in the
sediment profile (one BH family of two tests under each scheme). A null result does
not establish equivalence.

## Figures 4 and 5: soil-core taxa

A soil-core ASV occurs in at least five of the 15 soils. The definition uses soil
samples only, so the stream data play no part in it. Occurrence in soil does not
establish origin or movement, and soil-core ASVs may be habitat generalists.

**Figure 4** shows the percentage of each sample's reads in soil-core ASVs. Six
tests form one BH family: the paired difference between sediment and porewater (18
sites, exchanging habitats within sites), the correlation between the two
habitats, the correlation with drainage area in each habitat, spatial structure in
sediment (Moran's I, weighted by inverse watercourse distance), and differences
among the north branch, the Lookout branch, and the channels below their fork.

**Figure 5** shows the 25 soil-core lineages most abundant in soil, which hold 69%
of soil-core reads in soil. A lineage is a family, or the lowest assigned rank
when no family is assigned. Rows are ordered by the ratio of soil to sediment
abundance. Choosing lineages by their abundance in soil makes most of them appear
diluted in sediment by construction. The share of soil-core sediment reads from
ASVs more abundant in sediment than in soil is therefore calculated across all
soil-core ASVs, not only those shown.

## Supplementary figures

**iCAMP between stream groups.** The five processes of Figure 1 are shown on the 18
paired sites, with the 77 pairs of one headwater and one downstream site beside the pairs
within each group. If selection differed along the network, heterogeneous selection
would be higher between groups than within them; if flow mixed communities,
homogenizing dispersal would be. Neither pattern appears. As in Figure 1, pairs
share sites and the means are descriptive.

**Sampling map.** The map shows the 13 located soils, 27 porewater samples, 34
sediment samples, and 44 molecular profiles. Black rings mark the 33 sites with
both data types.

**ASV tree.** The master tree is pruned to the 33,602 ASVs of the 10,000-read table
and rooted on the Archaea. The 28 labeled clades have at least 200 ASVs, at least
95% from one lineage, and together hold 88% of the ASVs. Rings show the percentage
of each clade's ASVs detected in each habitat. These percentages depend on the
number of samples, so compare clades within a ring, not rings with each other.
Short V4 reads do not resolve deep branching order.
