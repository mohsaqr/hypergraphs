# Legal hypergraphs

Legal datasets contain relations involving several entities within a
single observation. An arbitral tribunal groups its arbitrators within a
case. A citation block groups earlier decisions cited together in one
passage of a judgment. A hypergraph represents these observed groups as
hyperedges, retaining membership that a pairwise network cannot recover
from its edges alone.

This tutorial reconstructs selected analyses of Coupette, Hartung, and
Katz (2024) from their released data. It introduces temporal
construction, snapshots, alternative representations, growth measures,
null models, hyperedge centrality, motifs, and community detection. An
additional analysis examines hypergraph modularity. Some simulation and
optimization settings are reduced for the tutorial and are stated
explicitly, so the results are not presented as an exact replication of
every published estimate.

## Data

The package includes data released by Coupette, Hartung, and Katz
(2024), with source and license information recorded in the dataset help
pages. The release is archived as Zenodo record 8081507 under CC BY 4.0.
`icsid_tribunals` contains one row per seat on an International Centre
for Settlement of Investment Disputes (ICSID) tribunal. Rows identify
the case, seat, arbitrator, constitution date, conclusion date, and case
attributes such as economic sector. A missing conclusion date indicates
an open observation interval in this analysis.

``` r

head(icsid_tribunals)
#>       case         seat             arbitrator registered constituted
#> 1 ARB/74/1 arbitrator_1 Jacques Michel GROSSEN 1974-03-06  1974-10-07
#> 2 ARB/74/1 arbitrator_2       Dominique PONCET 1974-03-06  1974-10-07
#> 3 ARB/74/1    president           Pierre CAVIN 1974-03-06  1974-10-07
#> 4 ARB/74/2 arbitrator_1           Michael KERR 1974-06-21  1974-12-16
#> 5 ARB/74/2 arbitrator_2           Fuad ROUHANI 1974-06-21  1974-12-16
#> 6 ARB/74/2    president          Jørgen TROLLE 1974-06-21  1974-12-16
#>    concluded is_concluded   economic_sector                           subject
#> 1 1977-08-29         TRUE    Other Industry Production of fibers and textiles
#> 2 1977-08-29         TRUE    Other Industry Production of fibers and textiles
#> 3 1977-08-29         TRUE    Other Industry Production of fibers and textiles
#> 4 1977-02-27         TRUE Oil, Gas & Mining                    Bauxite mining
#> 5 1977-02-27         TRUE Oil, Gas & Mining                    Bauxite mining
#> 6 1977-02-27         TRUE Oil, Gas & Mining                    Bauxite mining
#>      respondent
#> 1 Côte d'Ivoire
#> 2 Côte d'Ivoire
#> 3 Côte d'Ivoire
#> 4       Jamaica
#> 5       Jamaica
#> 6       Jamaica
```

The dataset contains 742 cases and 441 arbitrators. At the observation
endpoint of 15 June 2023, 243 cases were recorded as pending.

The German Federal Constitutional Court (GFCC) data use two tables.
`gfcc_decisions` contains decision identifiers and dates.
`gfcc_citations` records individual citations, their citing and cited
decisions, their citation blocks, and the corresponding dates. Keeping
decision metadata separate permits the node universe to include
decisions that are never cited.

``` r

head(gfcc_citations)
#>    citing   cited       block date_citing date_cited
#> 1 001-001 001-014 001-001:000  1951-09-09 1951-10-23
#> 2 001-005 001-004 001-005:000  1951-09-27 1951-09-27
#> 3 001-066 001-014 001-066:000  1951-10-02 1951-10-23
#> 4 001-074 001-322 001-074:000  1951-11-13 1952-05-28
#> 5 001-085 001-117 001-085:000  1951-11-27 1952-02-20
#> 6 001-202 001-184 001-202:000  1952-03-20 1952-03-20
```

The release contains 3,618 decisions dated between 1951 and 2022, with
77,284 citations grouped into 46,257 blocks.

## Temporal hypergraphs

Temporal construction begins with a membership table and declared clock
columns. For interval data, `start` and `end` define when a membership
is active. For contact data, `time` identifies an instantaneous event.
Tribunal case intervals use the first format. Citation blocks dated by
the citing decision use the second. Calendar dates are stored relative
to a reported origin and unit. The underlying date conversion does not
change the interpretation of the observation interval.

For tribunals, the arbitrator column is specified as `node`, the case
column as `hyperedge`, and the constitution and conclusion dates as
`start` and `end`. An open interval remains active through the declared
`observation_end`. A column constant within a case, such as economic
sector, is retained as a hyperedge attribute. Activity here refers to
the recorded case interval, not continuous joint work by the
arbitrators.

``` r

tribunals <- hypergraph_temporal(icsid_tribunals, node = "arbitrator",
                                 hyperedge = "case", start = "constituted",
                                 end = "concluded",
                                 observation_end = as.Date("2023-06-15"))
summary(tribunals)
#>   n_nodes n_hyperedges n_event_times first_time last_time n_memberships
#> 1     441          742          1076          0     17782          2226
#>   mean_edge_size median_edge_size mean_duration   format time_unit
#> 1              3                3      1303.436 interval      days
```

Each tribunal contains three arbitrators. The mean observed interval is
1,303 days. Open cases are bounded by the observation endpoint, so this
summary is not an estimate of mean completed-case duration.

For citation blocks, cited decisions are nodes, blocks are hyperedges,
and the citing decision’s date is the contact time. The decision table
is supplied through `nodes` to include every decision from its own entry
date, including uncited decisions. The citing-decision identifier is
constant within a block and becomes a hyperedge attribute.
`sparse = TRUE` stores the incidence without allocating a cell for every
absent membership.

``` r

blocks <- hypergraph_temporal(gfcc_citations, node = "cited",
                              hyperedge = "block", time = "date_citing",
                              nodes = gfcc_decisions, sparse = TRUE)
summary(blocks)
#>   n_nodes n_hyperedges n_event_times first_time last_time n_memberships
#> 1    3618        46257          2026          0     25762         77284
#>   mean_edge_size median_edge_size mean_duration  format time_unit
#> 1       1.670644                1            NA contact      days
```

The median block size is 1 cited decisions, and the mean is 1.67. These
quantities correspond to the citation-block summaries in Table 1 of
Coupette et al. (2024).

## Snapshots and representations

A snapshot selects the memberships present under a specified temporal
rule. At a single time, `mode = "active"` selects intervals containing
that time and contacts occurring at that instant. `mode = "cumulative"`
selects everything observed up to that time. The cumulative snapshot at
the observation endpoint is the aggregate hypergraph.
`multiedges = FALSE` combines hyperedges with identical member sets.

``` r

tribunals_all <- hg_snapshot(tribunals, mode = "cumulative")
tribunals_active <- hg_snapshot(tribunals, at = as.Date("2023-06-15"),
                                mode = "active", multiedges = FALSE)
blocks_all <- hg_snapshot(blocks, mode = "cumulative")
```

Four representations of the same observations are compared. The
multi-hypergraph (`mh`) retains every observed group, while the binary
hypergraph (`bh`) retains each distinct member set once. Their graph
projections either count repeated pairwise edges (`mg`) or merge them
(`bg`). In the tribunal clique projection, an edge joins two arbitrators
who share a tribunal. Binary graph degree counts distinct colleagues;
hyperdegree counts incident tribunals. These measures have different
observational units.

``` r

hg_representations(tribunals_all)
#>   representation       type n_nodes n_edges mean_degree median_degree
#> 1             bg      graph     441    1869    8.476190             4
#> 2             mg      graph     441    2226   10.095238             4
#> 3             bh hypergraph     441     722    4.911565             2
#> 4             mh hypergraph     441     742    5.047619             2
```

The median number of distinct colleagues is 4, while the median number
of tribunals is 2. The 742 tribunals contain 722 distinct panels. Thus,
20 observations repeat a member set already counted. This is a count of
repetition, without an assumption about how the panels were selected.

For the GFCC data, the source-to-member citation graph is used. Each
citing decision is connected to the decisions cited in its blocks.
`graph = "citation"` selects this projection, and `edge_source`
identifies the hyperedge attribute containing the citing decision.

``` r

hg_representations(blocks_all, graph = "citation", edge_source = "citing")
#>   representation       type n_nodes n_edges mean_degree median_degree
#> 1             bg      graph    3618   39428    10.89773            15
#> 2             mg      graph    3618   77279    21.35959            22
#> 3             bh hypergraph    3618   13539    10.15285             6
#> 4             mh hypergraph    3618   46257    21.35959            10
#>   median_out_degree median_in_degree
#> 1                 6                7
#> 2                 9               10
#> 3                NA               NA
#> 4                NA               NA
```

The median binary out-degree is 6 cited decisions. The median
hyperdegree is 10 citation-block memberships. There are 46,257 blocks
and 13,539 distinct cited-decision sets, giving 3.4 blocks per distinct
set on average.

The counts differ from Table 2 of Coupette et al. (2024) in two places.
Five citations repeat a decision within a block. Each decision belongs
to a block only once here, so the multigraph has 77,279 edges for 77,284
input rows. The binary hypergraph also merges blocks that differ only in
within-block repetition, giving 13,539 distinct sets compared with
13,541 in the table. Counting every occurrence requires the original
citation rows.

## One decision as a hypergraph

A single judgment can be examined as a hypergraph of its citation
blocks. The following subset selects blocks whose `citing` attribute is
decision 153-001, dated 14 January 2020 (Kopftuch III). The operation
selects recorded citation structure and does not evaluate the legal
significance of the cited decisions.

``` r

headscarf <- hg_subset(blocks_all, where = c(citing = "153-001"))
headscarf
#> Hypergraph: 85 nodes, 68 hyperedges
#>   (sizes 1: 28, 2: 16, 3: 9, 4: 7, 5: 2, 6: 3, 7: 1, 8: 1, 12: 1)
#> Source: group membership (node = cited, hyperedge = block)
#>    hyperedge size                                              members
#>  153-001:000    2                                     012-180, 078-214
#>  153-001:001    4                   081-138, 099-129, 119-309, 139-148
#>  153-001:002    6 081-138, 107-299, 110-077, 117-244, 146-294, 149-293
#>  153-001:003    5          034-165, 041-029, 049-024, 081-138, 149-293
#>  153-001:004    6 024-236, 032-098, 044-037, 083-341, 108-282, 125-039
#>  153-001:005    4                   012-001, 024-236, 105-279, 123-148
#>  153-001:006    2                                     024-236, 093-001
#>  153-001:007    2                                     108-282, 138-296
#>  153-001:008    1                                              108-282
#>  153-001:009    1                                              138-296
#> ... 58 more rows
```

The selected judgment cites 85 decisions in 68 blocks, including 28
singleton blocks. The plot encloses the members of each block with at
least two decisions and uses color for block size. It follows the
representation used in Figure 3 of Coupette et al. (2024).

``` r

plot(headscarf, color_by = "size", labels = FALSE,
     legend_title = "block size")
```

![](legal-hypergraphs_files/figure-html/headscarf-plot-1.png)

There are 14 connected components. The largest contains 37 cited
decisions in 46 blocks. Components indicate chains of shared block
membership. Singleton citations appear outside the multi-member regions
unless the cited decision also belongs to another displayed block.

## Growth

[`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md)
counts nodes, hyperedges, distinct member sets, and memberships on a
measurement grid. With `mode = "cumulative"`, each row summarizes all
observations up to its time. The four counts distinguish growth in
observations from growth in distinct combinations.

``` r

blocks_growth <- hg_growth(blocks, mode = "cumulative")
tail(blocks_growth, 3)
#>       time n_nodes n_edges n_edges_distinct n_memberships
#> 2024 25722    3126   46167            13505         77029
#> 2025 25748    3126   46173            13506         77051
#> 2026 25762    3128   46257            13539         77284
```

The plot shows the cumulative counts against calendar time, following
the quantities in Figure 4a of Coupette et al. (2024).

``` r

plot(blocks_growth,
     columns = c("n_nodes", "n_edges", "n_edges_distinct", "n_memberships"))
```

![](legal-hypergraphs_files/figure-html/gfcc-growth-plot-1.png)

The curves describe the accumulation of decisions, blocks, and
memberships. At the final time, there are 46,257 blocks and 13,539
distinct member sets. Distinct sets account for 29% of the block count.
The visual trend should not be treated as a fitted growth law without a
separate model.

Block size is the number of distinct decisions cited in a block. The
distribution is computed for cumulative snapshots at the five specified
dates. Each snapshot contains all blocks observed up to its date.

``` r

census_dates <- as.Date(c("1960-12-31", "1975-12-31", "1990-12-31",
                          "2005-12-31", "2020-12-31"))
block_sizes <- hg_edges(blocks, what = "distribution", measure = "size",
                        at = census_dates, snapshot_mode = "cumulative")
```

The complementary cumulative distribution gives the proportion of blocks
with size at least each value on the horizontal axis. This is the
quantity displayed in Figure 4b of Coupette et al. (2024).

``` r

plot(block_sizes)
```

![](legal-hypergraphs_files/figure-html/gfcc-sizes-plot-1.png)

Across these snapshots, the largest observed block size ranges from 7 to
27 decisions, and the mean ranges from 1.24 to 1.64. The individual
curves show where in the distribution the temporal differences occur.

## Arbitrators and tribunals over time

For arbitrators, hyperdegree counts tribunal memberships. The cumulative
snapshot includes every tribunal observed by the selected date.

``` r

hg_get(tribunals_all, what = "nodes", sort_by = "degree", top = 5)
#>                        node degree
#> 1            Brigitte STERN     94
#> 2    Stanimir A. ALEXANDROV     50
#> 3 Gabrielle KAUFMANN-KOHLER     43
#> 4           Zachary DOUGLAS     40
#> 5          Bernard HANOTIAU     37
tribunal_counts <- hg_measures(tribunals_all, what = "distribution",
                               measure = "hyperdegree")
```

The complementary cumulative plot summarizes the distribution of
tribunal counts per arbitrator, corresponding to Figure 5a of Coupette
et al. (2024).

``` r

plot(tribunal_counts)
```

![](legal-hypergraphs_files/figure-html/icsid-degrees-plot-1.png)

The observed distribution is highly unequal: 61% of arbitrators appear
on one or two tribunals, while Brigitte STERN appears on 94 and Stanimir
A. ALEXANDROV on 50. A long upper tail in this plot is descriptive
evidence of concentration; it does not establish a particular
heavy-tailed probability model.

For interval observations, the default growth view counts active
tribunals and their arbitrators. Columns ending in `_cumulative` retain
the counts of everything observed by that time. With
`components = TRUE`, the result also gives connected-component count,
the proportion of active nodes in the largest component, and its
diameter.

``` r

tribunals_growth <- hg_growth(tribunals, components = TRUE)
tail(tribunals_growth, 3)
#>       time n_nodes n_edges n_edges_distinct n_memberships n_nodes_cumulative
#> 1074 17760     212     210              208           630                441
#> 1075 17777     212     209              207           627                441
#> 1076 17782     210     208              206           624                441
#>      n_edges_cumulative n_edges_distinct_cumulative n_components
#> 1074                742                         722            4
#> 1075                742                         722            4
#> 1076                742                         722            4
#>      largest_component diameter
#> 1074         0.9575472        7
#> 1075         0.9575472        7
#> 1076         0.9571429        7
```

The plot compares active and cumulative counts, following Figure 5b of
Coupette et al. (2024).

``` r

plot(tribunals_growth,
     columns = c("n_nodes", "n_edges", "n_nodes_cumulative",
                 "n_edges_cumulative"),
     facets = FALSE)
```

![](legal-hypergraphs_files/figure-html/icsid-growth-plot-1.png)

At the observation endpoint, 208 of the 742 tribunals are active,
involving 210 of the 441 arbitrators observed cumulatively. On the
inspected grid since 2007, the largest component contains between 91%
and 100% of active arbitrators, with diameter between 6 and 9. These
values describe concurrent structure under the recorded intervals.

The external neighborhood of a tribunal contains arbitrators outside
that tribunal who share another tribunal with at least one of its
members. `what = "summary"` reports the distribution of neighborhood
sizes across active tribunals at each measurement time.

``` r

neighborhood <- hg_edges(tribunals, what = "summary", measure = "n_neighbors")
```

Plot the mean and quartiles to examine changes in tribunal neighborhood
size, following Figure 5c of Coupette et al. (2024).

``` r

plot(neighborhood, columns = c("mean", "q25", "median", "q75"),
     facets = FALSE)
```

![](legal-hypergraphs_files/figure-html/icsid-neighborhood-plot-1.png)

The final snapshot has median neighborhood size 24. Its mean, median,
and quartiles describe location and spread. Similar mean and median
values alone are insufficient to establish that the distribution is
symmetric.

## Repeated collaboration

The repeated-pair count is the total number of pair occurrences across
tribunals minus the number of distinct pairs. Repeated-edge count is the
number of tribunals minus the number of distinct three-arbitrator
panels. These statistics count additional occurrences, not just the
number of pairs or panels that recur.

The assignment null of Coupette et al. (2024) processes arbitrators in
decreasing hyperdegree and assigns each to available tribunal seats.
Successful draws preserve each arbitrator’s tribunal count and each
tribunal’s size. They are not uniform draws from all incidence matrices
with these margins. The following test uses 999 draws and compares the
observed repetition counts with this specified reference distribution.

``` r

repeats <- hg_null_test(tribunals_all,
                        statistic = c("repeated_pairs", "repeated_edges"),
                        method = "assignment", n = 999, seed = 1)
repeats
#>        statistic observed  null_mean null_lo null_hi         z p_value   n
#> 1 repeated_pairs      357 299.438438     275     323  4.666061   0.001 999
#> 2 repeated_edges       20   2.612613       0       6 11.149553   0.001 999
#>       method
#> 1 assignment
#> 2 assignment
```

The observed additional pair count is 357, compared with a central 95%
null interval from 275 to 323. The corresponding panel count is 20, with
null interval 0 to 6. The table supplies the Monte Carlo p-values for
the selected test. An excess indicates repetition beyond this assignment
model; it does not identify the institutional or behavioral causes of
the repetition.

## Hyperedge centrality

An s-line graph represents each hyperedge as a vertex and connects two
vertices when their hyperedges share at least s members. Hyperedge
s-betweenness counts shortest paths passing through a hyperedge, with
fractional contributions when several shortest paths exist. Hyperedge
s-closeness uses graph distances, with the Wasserman–Faust correction
for disconnected line graphs when normalization is enabled.

At s = 1, two tribunals are adjacent when they share an arbitrator. The
following analysis uses tribunals active at the observation endpoint and
the normalization convention used by NetworkX in the source study.

``` r

central_cases <- hg_edge_centrality(tribunals_active, s = 1,
                                    measure = "betweenness", top = 10)
central_cases
#>         edge s     measure      value
#> 1  ARB/17/21 1 betweenness 0.02654013
#> 2  ARB/19/27 1 betweenness 0.02499207
#> 3  ARB/18/23 1 betweenness 0.02262065
#> 4  ARB/16/20 1 betweenness 0.02213551
#> 5  ARB/20/19 1 betweenness 0.02206388
#> 6  ARB/18/43 1 betweenness 0.02137011
#> 7   ARB/21/5 1 betweenness 0.02136420
#> 8  ARB/20/53 1 betweenness 0.01910242
#> 9  ARB/20/13 1 betweenness 0.01904040
#> 10 ARB/16/39 1 betweenness 0.01796559
```

``` r

hg_edge_centrality(tribunals_active, s = 1, measure = "closeness", top = 10)
#>          edge s   measure     value
#> 1   ARB/18/23 1 closeness 0.4865949
#> 2   ARB/17/21 1 closeness 0.4772147
#> 3   ARB/20/19 1 closeness 0.4760676
#> 4   ARB/21/52 1 closeness 0.4715336
#> 5   ARB/16/39 1 closeness 0.4681894
#> 6    ARB/21/5 1 closeness 0.4616413
#> 7   ARB/22/20 1 closeness 0.4616413
#> 8   ARB/18/32 1 closeness 0.4605677
#> 9   ARB/19/27 1 closeness 0.4573767
#> 10 ADHOC/17/1 1 closeness 0.4552738
```

Of the ten tribunals highest in betweenness, 6 also appear among the ten
highest in closeness. The ten highest-betweenness tribunals are selected
with `hg_subset(edges = ...)` and colored by economic sector. This
follows the display in Figure 6a of Coupette et al. (2024).

``` r

central_tribunals <- hg_subset(tribunals_active, edges = central_cases)
```

``` r

plot(central_tribunals, color_by = "economic_sector",
     legend_title = "economic sector", label_size = 2.8)
```

![](legal-hypergraphs_files/figure-html/icsid-central-plot-1.png)

Within this selected set, Brigitte STERN appears on 5 tribunals, which
collectively cover 5 economic sectors. Centrality describes connectivity
through shared arbitrators; the displayed sectors are attributes rather
than inputs to the centrality calculation.

## Motifs

For a simple three-uniform hypergraph, an induced set of four nodes can
contain up to four distinct three-node hyperedges. The labels Y, T, and
O denote configurations with exactly two, three, and four of these
hyperedges. The census first collapses repeated identical tribunals.

The configuration randomization exchanges members between hyperedge
pairs. It preserves degrees and edge sizes before duplicate-edge
collapse. Collapse can change the degrees in the simple hypergraphs used
for the census. The following comparison uses 300 draws on the aggregate
of all tribunals. It therefore uses a different null model from the
assignment test in the preceding section.

``` r

motifs <- hg_motifs(tribunals_all, n = 300, seed = 1)
motifs
#> Y/T/O motif census against 300 configuration-model draws
#>  motif count    expected    null_sd        z     p_value     delta
#>      Y   478 293.8700000 20.6699403 8.908105 0.003322259 0.2373207
#>      T     7   0.7466667  0.8220841 7.606683 0.003322259 0.5323496
#>      O     0   0.0000000  0.0000000       NA 1.000000000 0.0000000
#>  normalized_delta n_null             method
#>          0.407171    300 configuration_mcmc
#>          0.913352    300 configuration_mcmc
#>          0.000000    300 configuration_mcmc
```

The plot compares the observed Y count with its simulated null
distribution, following the quantity displayed in Figure 7c of Coupette
et al. (2024).

``` r

plot(motifs)
```

![](legal-hypergraphs_files/figure-html/icsid-motifs-plot-1.png)

The observed Y count is 478, with null mean 294 and standardized
deviation 8.9. The T count is 7, with null mean 0.7. An excess of Y
indicates a concentration of induced four-arbitrator sets containing two
tribunals that share a pair. This is related to repeated pair
membership, but the motif census and repeated-pair test use different
counting rules and reference distributions.

## Communities of arbitrators

Hypergraph modularity assesses a node partition relative to a
degree-based reference model (Kamiński et al. 2019). For an edge e, let
its size be d_e and its weight be w_e. Let c_e be the largest number of
its members assigned to one community. Only an edge with a strict
majority in a community contributes to that community. Under the default
linear rule, its contribution is w_e times c_e/d_e.

The reference contribution, called `degree_tax` in the output, depends
on community degree shares. In the formula below, W_d is the total
weight of size-d hyperedges, p_A is the proportion of total weighted
degree held by community A, and omega(d,c) is c/d for c greater than
d/2.

``` math
T_A = \sum_d W_d \sum_{c > d/2} \omega(d, c)\,
\binom{d}{c} p_A^{\,c} (1 - p_A)^{d-c},
```

The binomial term gives the reference probability of c of d positions
belonging to community A at degree share p_A. Let W be total hyperedge
weight and E_A the observed weighted majority contribution to A.
Modularity is the observed contribution minus this reference
contribution, divided by W:

``` math
Q = \frac{1}{W}\Big(\sum_A E_A - \sum_A T_A\Big),
\qquad E_A = \sum_{e \text{ owned by } A} w_e\,\omega(d_e, c_e).
```

A single-community partition has modularity zero under this definition.
Iteratively reweighted modularity maximization (IRMM; Kumar et al. 2020)
alternates a weighted clique projection, Louvain graph partitioning, and
updates to hyperedge weights. It does not guarantee the global optimum
of the reported hypergraph modularity.

The analysis uses 20 seeds to examine optimization variation. The
reported medoid is the run with the greatest summed adjusted mutual
information with the other runs. Graph modularity has a known resolution
limit (Fortunato and Barthélemy 2007), so the sizes and stability of the
resulting communities are examined, and one partition is not treated as
uniquely determined.

``` r

irmm <- hg_communities(tribunals_all, type = "irmm", seeds = 1:20,
                       n_runs = 20, max_iter = 300)
irmm
#> Hypergraph IRMM communities: 441 nodes, 17 communities
#>   (the medoid of 20 runs, run 2, seed 2)
#>                     node community
#>    Abdulqawi Ahmed YUSUF         1
#>          Achille NGWANZA         1
#>           Adolfo JIMÉNEZ         2
#>   Ahmed Sadek EL-KOSHERI         3
#>    Aimery DE SCHOUTHEETE         4
#>          Aktham EL KHOLY         5
#>             Alain PELLET         6
#>           Alain VIANDIER         7
#>  Albert Jan VAN DEN BERG         6
#>        Alejandro ESCOBAR         8
#> ... 431 more rows
```

The medoid contains 17 communities, with sizes from 3 to 68 arbitrators.
The runs produce between 13 and 17 communities. Median pairwise adjusted
mutual information is 0.53. Inspect the runs table for convergence
before interpreting the medoid. The next calculation scores that
partition on the original hypergraph.

``` r

irmm_modularity <- hg_modularity(tribunals_all, irmm)
irmm_modularity
#>     type modularity edge_contribution degree_tax n_communities n_edges
#> 1 linear  0.3559968         0.5849057  0.2289089            17     742
#>   total_weight
#> 1          742
```

The medoid’s normalized observed edge contribution is 0.58, and its
reference contribution is 0.23. Their difference is the modularity,
0.356. Across runs, modularity ranges from 0.338 to 0.362. The
per-community table decomposes the total score.

``` r

hg_modularity(tribunals_all, irmm, what = "communities")
#>    community n_nodes volume edge_contribution   degree_tax  modularity
#> 1          4      68    426       0.121293801 6.623957e-02 0.055054233
#> 2          2      59    341       0.096136568 4.333919e-02 0.052797381
#> 3          6      46    407       0.103324349 6.074798e-02 0.042576365
#> 4          3      42    205       0.052111411 1.618134e-02 0.035930070
#> 5          5      42    240       0.056603774 2.199558e-02 0.034608196
#> 6          8      35    114       0.031446541 5.111211e-03 0.026335330
#> 7          9      26     90       0.023360288 3.203282e-03 0.020157005
#> 8          7      26     96       0.022461815 3.639610e-03 0.018822205
#> 9          1      24     96       0.021563342 3.639610e-03 0.017923732
#> 10        10      23     91       0.019766397 3.274111e-03 0.016492286
#> 11        12      19     47       0.013926325 8.821982e-04 0.013044127
#> 12        13       9     25       0.008535490 2.508500e-04 0.008284640
#> 13        11      10     30       0.006289308 3.608160e-04 0.005928492
#> 14        16       3      9       0.004043127 3.262765e-05 0.004010499
#> 15        14       3      3       0.001347709 3.630191e-06 0.001344079
#> 16        15       3      3       0.001347709 3.630191e-06 0.001344079
#> 17        17       3      3       0.001347709 3.630191e-06 0.001344079
```

Inspect community contributions alongside their sizes and volumes. The 4
communities containing three arbitrators include small groups that
should be checked against the component structure. Community size alone
does not establish that a group is an isolated tribunal or that its
members have no other appointments.

The following plot shows the previously selected central tribunals, with
each arbitrator’s color and shape indicating its IRMM community.

``` r

plot(central_tribunals, node_groups = irmm, label_size = 2.8)
```

![](legal-hypergraphs_files/figure-html/icsid-communities-plot-1.png)

The 16 displayed arbitrators belong to 6 communities. Of the ten
tribunals, 9 include members from more than one community. This compares
a line-graph centrality ranking with a node partition; the two analyses
describe different structural features.

Infomap minimizes the description length of a random walk on a graph
(Rosvall and Bergstrom 2008). The default
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
call applies Infomap to the association projection, where a hyperedge of
size d adds 1/(d−1) to each pairwise edge among its members. This
differs from ordinary shared-hyperedge counts when hyperedge sizes vary.

``` r

infomap <- hg_communities(tribunals_all, seeds = 1:20, n_runs = 20)
hg_modularity(tribunals_all, infomap)
#>     type modularity edge_contribution degree_tax n_communities n_edges
#> 1 linear  0.1274398         0.8948787  0.7674389            59     742
#>   total_weight
#> 1          742
```

The Infomap medoid has 59 communities, with largest size 217. Its
observed edge contribution is 0.89, reference contribution is 0.77, and
hypergraph modularity is 0.127. Median agreement across Infomap runs is
0.98. The medoids are compared directly to assess how much the two
objectives change the partition.

``` r

hg_agreement(irmm, infomap, method = c("ari", "ami"))
#>     n  agreement aligned        ari       ami
#> 1 441 0.01587302     245 0.07474495 0.3724986
```

The medoids agree with adjusted Rand index 0.07 and adjusted mutual
information 0.37. The largest Infomap community contains 217
arbitrators, compared with 68 for IRMM. These differences are outcomes
of the specified objectives, projections, and optimization settings;
they do not identify a single objectively correct division of the
arbitrators.

## Communities of decisions across representations

The GFCC comparison follows eight representations used by Coupette et
al. (2024). Citation graphs differ by edge multiplicity and direction.
Association projections differ by repeated-hyperedge handling and by
self-association, which adds links from a citing decision to the cited
members of its blocks. The analysis retains backward citations, for
which the cited decision predates the citing decision. The next
specification table makes the abbreviated representation labels
explicit.

| Label | Projection  | Repeated observations | Direction  | Self-association |
|:------|:------------|:----------------------|:-----------|:-----------------|
| `bg`  | Citation    | Collapsed             | Directed   | Not applicable   |
| `bgu` | Citation    | Collapsed             | Undirected | Not applicable   |
| `mg`  | Citation    | Counted               | Directed   | Not applicable   |
| `mgu` | Citation    | Counted               | Undirected | Not applicable   |
| `bh`  | Association | Collapsed             | Undirected | Excluded         |
| `bhs` | Association | Collapsed             | Undirected | Included         |
| `mh`  | Association | Counted               | Undirected | Excluded         |
| `mhs` | Association | Counted               | Undirected | Included         |

``` r

backward_citations <- subset(gfcc_citations, date_citing > date_cited)
backward <- hypergraph_temporal(backward_citations, node = "cited",
                                hyperedge = "block", time = "date_citing",
                                nodes = gfcc_decisions, sparse = TRUE)
backward_all <- hg_snapshot(backward, mode = "cumulative")
```

Each representation is fitted with five seeds and five Infomap trials
per seed. The source study uses 50 seeds and 100 trials, so this
tutorial explores a smaller optimization ensemble. The citation graphs
use `method = "citation"`, the collapsed repeated observations use
`duplicate_edges = "collapse"`, and `self_association = TRUE` includes
the citing-decision term.

``` r

communities_bg <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                 seeds = 1:5, method = "citation",
                                 edge_source = "citing",
                                 duplicate_edges = "collapse", directed = TRUE)
communities_bgu <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                  seeds = 1:5, method = "citation",
                                  edge_source = "citing",
                                  duplicate_edges = "collapse")
communities_mg <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                 seeds = 1:5, method = "citation",
                                 edge_source = "citing", directed = TRUE)
communities_mgu <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                  seeds = 1:5, method = "citation",
                                  edge_source = "citing")
```

``` r

communities_bh <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                 seeds = 1:5, duplicate_edges = "collapse")
communities_bhs <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                  seeds = 1:5, duplicate_edges = "collapse",
                                  self_association = TRUE,
                                  edge_source = "citing")
communities_mh <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                 seeds = 1:5)
communities_mhs <- hg_communities(backward_all, n_runs = 5, trials = 5,
                                  seeds = 1:5, self_association = TRUE,
                                  edge_source = "citing")
```

[`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md)
reports partition sizes and agreement. When `hg` is supplied, it also
calculates quality measures on each fit’s saved projection. These
quality measures are defined here for undirected graphs. The two
directed citation fits therefore receive missing quality scores and an
explanatory warning.

``` r

comparison <- hg_compare_communities(
  bg = communities_bg, bgu = communities_bgu, mg = communities_mg,
  mgu = communities_mgu, bh = communities_bh, bhs = communities_bhs,
  mh = communities_mh, mhs = communities_mhs,
  hg = backward_all
)
#> Warning: fit(s) `bg`, `mg` ran on a directed citation graph; the quality scores
#> are defined on undirected projections, so their quality row is NA.
comparison
#> Community comparison across 8 representations: bg, bgu, mg, mgu, bh, bhs, mh,
#>   mhs
#>  model medoid_seed n_runs n_communities n_singletons n_nontrivial largest_size
#>     bg           1      5           326          217          109          366
#>    bgu           1      5           330          216          114          363
#>     mg           2      5           359          217          142          121
#>    mgu           5      5           404          216          188          132
#>     bh           2      5           874          664          210          120
#>    bhs           5      5           421          216          205          101
#>     mh           4      5           902          664          238           63
#>    mhs           2      5           450          216          234          102
#>  second_size   balance
#>          170 0.4644809
#>          190 0.5234160
#>           93 0.7685950
#>           92 0.6969697
#>           91 0.7583333
#>           89 0.8811881
#>           62 0.9841270
#>           87 0.8529412
```

Without self-association, the medoids contain 664 (`bh`) and 664 (`mh`)
singleton communities. Uncited decisions have no membership connections
in these association graphs. Adding self-association gives 216
singletons for `bhs`, compared with 217 in the binary citation graph.
Singleton communities need not all be isolated vertices, so attributing
their origin requires the graph itself. The plot follows Figure 8b of
Coupette et al. (2024).

``` r

plot(comparison)
```

![](legal-hypergraphs_files/figure-html/gfcc-compare-plot-1.png)

The community-size distributions differ particularly at the smallest and
largest sizes. Largest-community sizes are 366 for `bg`, 363 for `bgu`,
and 63 for `mh`. Adjusted mutual information and the adjusted Rand index
compare membership directly; similar size distributions alone do not
imply similar partitions.

``` r

plot(comparison, what = "similarity")
```

![](legal-hypergraphs_files/figure-html/gfcc-similarity-1.png)

The matrix displays adjusted mutual information below the diagonal and
the adjusted Rand index above it, following Figure 8c of Coupette et
al. (2024). Mean adjusted mutual information is 0.76 within the four
association representations and 0.51 between an association and a
citation representation. The subsequent table reports coverage,
performance, modularity, and worst-community conductance for the
eligible undirected fits.

``` r

hg_get(comparison, what = "quality")
#>   model  coverage weighted_coverage performance modularity conductance
#> 1    bg        NA                NA          NA         NA          NA
#> 2   bgu 0.4713374         0.4713374   0.9725865  0.4197613   0.8881988
#> 3    mg        NA                NA          NA         NA          NA
#> 4   mgu 0.3582378         0.5497558   0.9874580  0.5251639   0.8372881
#> 5    bh 0.4344190         0.5914135   0.9924775  0.5680416   0.7711864
#> 6   bhs 0.3167942         0.5720922   0.9879647  0.5521826   0.8374632
#> 7    mh 0.3769212         0.6147573   0.9937396  0.5950959   0.8333333
#> 8   mhs 0.2904028         0.6090068   0.9887366  0.5882855   0.8590284
#>   n_communities
#> 1            NA
#> 2           330
#> 3            NA
#> 4           404
#> 5           874
#> 6           421
#> 7           902
#> 8           450
```

Graph modularity ranges from 0.55 to 0.60 across association
representations, and from 0.42 to 0.53 across undirected citation
representations. Each score uses a different graph and reference
distribution. These values describe partition structure within each
representation and do not rank the partitions on a common objective.

## Interpretation

The tutorial shows how the observation unit and temporal rule change the
quantities reported for the same entities. Arbitrator hyperdegree counts
tribunal participation, graph degree counts distinct colleagues, and
repetition statistics retain information about observed panels. For
citation data, block membership and source-to-target citation edges also
define different relations.

Centrality, motifs, and community detection address separate structural
questions. Their results depend on the snapshot, projection, null model,
and optimization objective. They should be interpreted as analyses of
recorded relationships, with substantive explanations requiring
additional institutional evidence.

## Limitations

Observation ends on 15 June 2023. Pending cases are right-censored, and
the recorded case interval is an approximation to the time during which
tribunal membership is relevant. The assignment null preserves margins
but does not sample uniformly over all matching hypergraphs. The motif
randomization also includes duplicate collapse, which changes the final
simple-hypergraph degree sequences.

The tutorial uses 300 motif draws and five GFCC seeds with five trials,
compared with 1,000 draws and 50 seeds with 100 trials in the source
study. Smaller ensembles give less precise tail estimates and a more
limited assessment of optimization variability. Majority-based
hypergraph modularity counts a three-member tribunal split two-to-one as
contributing to the majority community. This convention should accompany
its reported score. None of these structural measures establishes the
legal importance of a case or a causal mechanism of appointment.

## References

Blondel, V. D., Guillaume, J.-L., Lambiotte, R., & Lefebvre, E. (2008).
Fast unfolding of communities in large networks. *Journal of Statistical
Mechanics: Theory and Experiment*, 2008(10), P10008.
<https://doi.org/10.1088/1742-5468/2008/10/P10008>

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141. <https://doi.org/10.1098/rsta.2023.0141>

Fortunato, S., & Barthélemy, M. (2007). Resolution limit in community
detection. *Proceedings of the National Academy of Sciences*, 104(1),
36–41. <https://doi.org/10.1073/pnas.0605965104>

Kamiński, B., Poulin, V., Prałat, P., Szufel, P., & Théberge, F. (2019).
Clustering via hypergraph modularity. *PLOS ONE*, 14(11), e0224307.
<https://doi.org/10.1371/journal.pone.0224307>

Kamiński, B., Prałat, P., & Théberge, F. (2020). Community detection
algorithm using hypergraph modularity. In *Complex Networks & Their
Applications IX*, Studies in Computational Intelligence 943, 152–163.
<https://doi.org/10.1007/978-3-030-65347-7_13>

Kumar, T., Vaidyanathan, S., Ananthapadmanabhan, H., Parthasarathy, S.,
& Ravindran, B. (2020). Hypergraph clustering by iteratively reweighted
modularity maximization. *Applied Network Science*, 5, 52.
<https://doi.org/10.1007/s41109-020-00300-3>

Lotito, Q. F., Contisciani, M., De Bacco, C., Di Gaetano, L., Gallo, L.,
Montresor, A., Musciotto, F., Ruggeri, N., & Battiston, F. (2023).
Hypergraphx: a library for higher-order network analysis. *Journal of
Complex Networks*, 11(3), cnad019.

Rosvall, M., & Bergstrom, C. T. (2008). Maps of random walks on complex
networks reveal community structure. *Proceedings of the National
Academy of Sciences*, 105(4), 1118–1123.
<https://doi.org/10.1073/pnas.0706851105>

Vinh, N. X., Epps, J., & Bailey, J. (2010). Information theoretic
measures for clusterings comparison: Variants, properties, normalization
and correction for chance. *Journal of Machine Learning Research*, 11,
2837–2854.
