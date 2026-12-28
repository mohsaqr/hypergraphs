# Analysis of ICSID tribunals in claims against Argentina

This case study examines tribunal membership in ICSID claims against the
Argentine Republic. In the released `icsid_tribunals` data, 47 of 742
cases concern Argentina, the largest count among respondent states.
Arbitrators are represented as nodes and three-member tribunals as
hyperedges. Constitution and conclusion dates define the recorded
observation interval for each tribunal.

The tutorial describes appointment concentration, repeated panels,
concurrent connectivity, hyperedge centrality, and communities. It also
compares these observations with cases against other states in the same
release. The hypergraph retains complete tribunal membership; temporal
snapshots distinguish concurrent appointments from relationships visible
only after aggregation. The analysis concerns recorded membership
structure and does not estimate appointment mechanisms or case outcomes.

## Data

The subset retains records whose respondent is Argentina. Each retained
row identifies one tribunal seat. Case identifiers and dates are kept
available so that repeated panels and overlapping observation intervals
can be examined separately.

``` r

argentina <- subset(icsid_tribunals, respondent == "Argentine Republic")
```

The subset contains 47 cases and 77 arbitrators. Tribunal constitution
dates range from 1997 to 2020; 26 tribunals were constituted before
2006, including 19 in 2003–2004. At the observation endpoint of 15 June
2023, 6 cases have a pending status. One of them, ARB/14/32, also has a
conclusion date of 5 November 2021. The temporal construction uses that
recorded date as its endpoint. This data inconsistency is retained
explicitly rather than resolved through the status label.

## The temporal hypergraph

Interval construction takes arbitrator identifiers as `node`, case
identifiers as `hyperedge`, and the constitution and conclusion columns
as the clock. Missing conclusion dates remain open through
`observation_end`. Case-level constants, including economic sector, are
stored as hyperedge attributes. Comparable objects are constructed for
all ICSID cases and for cases against states other than Argentina.

``` r

tribunals <- hypergraph_temporal(argentina, node = "arbitrator",
                                 hyperedge = "case", start = "constituted",
                                 end = "concluded",
                                 observation_end = as.Date("2023-06-15"))
summary(tribunals)
#>   n_nodes n_hyperedges n_event_times first_time last_time n_memberships
#> 1      77           47            82          0      9018           141
#>   mean_edge_size median_edge_size mean_duration   format time_unit
#> 1              3                3      2449.143 interval      days
all_tribunals <- hypergraph_temporal(icsid_tribunals, node = "arbitrator",
                                     hyperedge = "case", start = "constituted",
                                     end = "concluded",
                                     observation_end = as.Date("2023-06-15"))
others <- subset(icsid_tribunals, respondent != "Argentine Republic")
other_tribunals <- hypergraph_temporal(others, node = "arbitrator",
                                       hyperedge = "case", start = "constituted",
                                       end = "concluded",
                                       observation_end = as.Date("2023-06-15"))
```

The mean observed interval for the Argentina subset is 6.7 years. This
includes intervals bounded by the observation endpoint and therefore
differs from completed-case duration. The endpoint cumulative snapshot
contains all tribunals in the subset. Its multi-hypergraph (`mh`)
retains each observation, while its binary hypergraph (`bh`) retains
each distinct panel once. The clique projection either counts all pair
occurrences (`mg`) or retains distinct pairs only (`bg`).

``` r

argentina_all <- hg_snapshot(tribunals, mode = "cumulative")
icsid_all <- hg_snapshot(all_tribunals, mode = "cumulative")
others_all <- hg_snapshot(other_tribunals, mode = "cumulative")
hg_representations(argentina_all)
#>   representation       type n_nodes n_edges mean_degree median_degree
#> 1             bg      graph      77     127    3.298701             2
#> 2             mg      graph      77     141    3.662338             2
#> 3             bh hypergraph      77      44    1.714286             1
#> 4             mh hypergraph      77      47    1.831169             1
```

The 47 tribunals contribute 141 pair occurrences and 127 distinct
arbitrator pairs. The pairwise projection cannot recover which three
pairs belong to the same tribunal. There are 44 distinct panels, so
repeated observations beyond the first occurrence account for 6% of
tribunals. The corresponding share for cases against other states is 2%.
This comparison describes repetition in two differently sized sets of
observations.

## Who decided the claims

The incidence plot places arbitrators in rows and tribunals in columns.
Each column marks its three members. Rows are ordered by tribunal count
and columns by constitution date. Color and shape encode economic
sector, permitting membership structure to be read alongside case
attributes.

``` r

plot(argentina_all, type = "incidence", color_by = "economic_sector",
     sort_by = "start", edge_labels = TRUE,
     legend_title = "economic sector")
```

![](argentina-tribunals_files/figure-html/incidence-1.png)

An identical panel produces another column with marks in the same three
rows. The 3 repeated-panel pairs are ARB/03/13 and ARB/04/8, ARB/02/16
and ARB/03/2, ARB/03/17 and ARB/03/19. They were constituted in 2003 and
2004; 2 pairs share a constitution date. Of the seats held by
arbitrators with at least four appointments, 66% belong to tribunals
constituted before 2006. These temporal details bear on the
interpretation of repetition as a sequence of appointments.

Hyperdegree counts an arbitrator’s tribunals. Binary clique degree
counts distinct colleagues across those tribunals. An arbitrator can
therefore have a large appointment count while working repeatedly with a
relatively small set of colleagues.

``` r

hg_get(argentina_all, what = "nodes", sort_by = "degree", top = 5)
#>                        node degree
#> 1         Charles N. BROWER      6
#> 2   Albert Jan VAN DEN BERG      5
#> 3            Brigitte STERN      5
#> 4   Francisco ORREGO VICUÑA      5
#> 5 Gabrielle KAUFMANN-KOHLER      4
tribunal_counts <- hg_measures(argentina_all, what = "distribution",
                               measure = "hyperdegree")
colleague_counts <- hg_measures(argentina_all, what = "distribution",
                                measure = "n_neighbors")
```

The complementary cumulative curves give the proportion of arbitrators
with at least each tribunal count or colleague count.

``` r

plot(tribunal_counts)
```

![](argentina-tribunals_files/figure-html/degrees-plot-1.png)

``` r

plot(colleague_counts)
```

![](argentina-tribunals_files/figure-html/degrees-plot-2.png)

In this subset, 55% of arbitrators appear on one tribunal. Charles N.
BROWER has 6 tribunal memberships, and the largest colleague count is
10. The ten most frequently appointed arbitrators constitute 13% of
arbitrators and hold 31% of seats. The corresponding ten-person seat
share for cases against other states is 20%. This is a descriptive
concentration measure, whose denominator depends on the number of cases
and arbitrators in each subset.

Degree assortativity describes whether frequently appointed arbitrators
tend to share tribunals. The uniform choice function selects a pair of
distinct members within each tribunal, and the measure correlates their
degree ranks over that pair distribution. The function calculates the
expected coefficient directly rather than simulating one pair per
tribunal. This is a generalized Spearman-type measure (Chodrow 2020).

``` r

hg_assortativity(argentina_all)
#>      type scale assortativity n_edges
#> 1 uniform  rank     0.2509363      47
hg_assortativity(others_all)
#>      type scale assortativity n_edges
#> 1 uniform  rank     0.1467613     695
```

The rank assortativity coefficients are 0.25 for Argentina cases and
0.15 for the other cases. Positive values describe assortative mixing by
appointment frequency. The difference between these coefficients is
descriptive; no test of the between-subset difference has been specified
here.

## Repeated panels

Two repetition statistics count additional joint appearances.
`repeated_pairs` is the number of pair occurrences minus the number of
distinct pairs. `repeated_edges` is the number of tribunals minus the
number of distinct panels. Both retain multiplicity beyond the first
appearance of a pair or panel.

The two statistics are compared under two null models, each using 999
draws. The swap model preserves node hyperdegrees and tribunal sizes
through checkerboard swaps (Gotelli 2000). The assignment model
processes arbitrators in decreasing hyperdegree and assigns them to free
tribunal seats (Coupette et al. 2024). Successful assignment draws
preserve the same margins, but the two algorithms define different
reference distributions.

``` r

repeats_swap <- hg_null_test(argentina_all,
                             statistic = c("repeated_pairs", "repeated_edges"),
                             method = "swap", n = 999, seed = 1)
repeats_swap
#>        statistic observed  null_mean null_lo null_hi         z p_value   n
#> 1 repeated_pairs       14 2.58358358       0       6  7.816829   0.001 999
#> 2 repeated_edges        3 0.01101101       0       0 28.628429   0.001 999
#>   method
#> 1   swap
#> 2   swap
repeats_assignment <- hg_null_test(argentina_all,
                                   statistic = c("repeated_pairs", "repeated_edges"),
                                   method = "assignment", n = 999, seed = 1)
repeats_assignment
#>        statistic observed  null_mean null_lo null_hi         z p_value   n
#> 1 repeated_pairs       14 3.80080080       1       8  5.800674   0.001 999
#> 2 repeated_edges        3 0.03503504       0       1 16.117402   0.001 999
#>       method
#> 1 assignment
#> 2 assignment
```

The swap-model calculation is repeated on all ICSID tribunals and on the
subset excluding Argentina. This examines how the observed departure
changes when the subset is removed; it is not a formal test comparing
the two groups’ effects.

``` r

repeats_icsid <- hg_null_test(icsid_all,
                              statistic = c("repeated_pairs", "repeated_edges"),
                              method = "swap", n = 999, seed = 1)
repeats_icsid
#>        statistic observed   null_mean null_lo null_hi        z p_value   n
#> 1 repeated_pairs      357 235.8768769     216     259 10.98105   0.001 999
#> 2 repeated_edges       20   0.8448448       0       3 21.68183   0.001 999
#>   method
#> 1   swap
#> 2   swap
repeats_other <- hg_null_test(others_all,
                              statistic = c("repeated_pairs", "repeated_edges"),
                              method = "swap", n = 999, seed = 1)
repeats_other
#>        statistic observed   null_mean null_lo null_hi        z p_value   n
#> 1 repeated_pairs      330 220.2262262     200     240 10.58309   0.001 999
#> 2 repeated_edges       17   0.7757758       0       3 18.59461   0.001 999
#>   method
#> 1   swap
#> 2   swap
```

For Argentina cases, the additional pair count is 14, with a central 95%
swap-null interval from 0 to 6 and a z-score of 7.8. The additional
panel count is 3, with interval 0 to 0, z-score 28.6, and p-value 0.001.

Under the assignment model, the z-scores are 5.8 for pairs and 16.1 for
panels. For all ICSID tribunals, the corresponding swap-model z-scores
are 11.0 and 21.7. After excluding Argentina, p-values are 0.001 and
0.001. These results are conditional on each subset’s margins and the
chosen randomization. A change in statistical significance across
subsets does not itself establish a significant difference between them.

## Motifs

The motif census evaluates induced configurations on four arbitrators.
Y, T, and O contain exactly two, three, and four distinct three-member
tribunals, respectively. Duplicate panels are collapsed before counting.
The configuration randomization preserves degrees and edge sizes during
member exchanges, followed by duplicate collapse for the census of
distinct panels. The aggregate comparison uses 1,000 draws.

``` r

motifs <- hg_motifs(argentina_all, n = 1000, seed = 1)
motifs
#> Y/T/O motif census against 1000 configuration-model draws
#>  motif count expected  null_sd        z    p_value     delta normalized_delta
#>      Y     5    1.789 1.304791 2.460931 0.03196803 0.2976179                1
#>      T     0    0.000 0.000000       NA 1.00000000 0.0000000                0
#>      O     0    0.000 0.000000       NA 1.00000000 0.0000000                0
#>  n_null             method
#>    1000 configuration_mcmc
#>    1000 configuration_mcmc
#>    1000 configuration_mcmc
```

``` r

plot(motifs)
```

![](argentina-tribunals_files/figure-html/motifs-plot-1.png)

The aggregate has 5 Y configurations, with null mean 1.8, z-score 2.5,
and p-value 0.032. Aggregation can combine tribunals with
non-overlapping case intervals. The next calculation therefore repeats
the census on annual snapshots, which include only tribunals active
together at those measurement times.

``` r

years <- seq(as.Date("2003-01-01"), as.Date("2015-01-01"), by = "year")
yearly_motifs <- hg_motifs(tribunals, n = 300, seed = 1, at = years)
subset(yearly_motifs, motif == "Y",
       select = c(time, count, expected, z, p_value))
#>          time count  expected          z    p_value
#> 1  2003-01-01     0 0.5100000 -0.8879306 0.57142857
#> 4  2004-01-01     1 0.4800000  0.8477259 0.42192691
#> 7  2005-01-01     3 0.9833333  1.9086503 0.08970100
#> 10 2006-01-01     2 0.6700000  1.7250435 0.13289037
#> 13 2007-01-01     3 0.8266667  2.4985428 0.05980066
#> 16 2008-01-01     2 0.5900000  2.0036146 0.10963455
#> 19 2009-01-01     1 0.6033333  0.5368263 1.00000000
#> 22 2010-01-01     2 0.6033333  1.8901700 0.12292359
#> 25 2011-01-01     1 0.4533333  0.8854651 0.39202658
#> 28 2012-01-01     1 0.3866667  1.0168384 0.33222591
#> 31 2013-01-01     0 0.1766667 -0.4529584 1.00000000
#> 34 2014-01-01     0 0.1666667 -0.4368520 1.00000000
#> 37 2015-01-01     0 0.1000000 -0.3216338 1.00000000
```

The largest annual-snapshot Y count is 3, and the smallest snapshot
p-value is 0.06. The evidence from these snapshots differs from that of
the aggregate. The snapshots have smaller counts and address concurrent
structure; absence of a small p-value is not evidence that concurrent
structure is random.

## How the docket changed

The active tribunal and arbitrator counts are measured on 1 January of
each year from 2002 to 2022. Columns ending in `_cumulative` describe
everything observed by that date. With `components = TRUE`, the result
also reports concurrent component count, the largest component’s node
share, and its diameter. This is a sequence of static snapshots, not a
model of time-ordered movement through cases.

``` r

grid <- seq(as.Date("2002-01-01"), as.Date("2022-01-01"), by = "year")
docket <- hg_growth(tribunals, components = TRUE, at = grid)
tail(docket, 3)
#>    time n_nodes n_edges n_edges_distinct n_memberships n_nodes_cumulative
#> 19 8066      15       5                5            15                 71
#> 20 8432      21       7                7            21                 77
#> 21 8797      18       6                6            18                 77
#>    n_edges_cumulative n_edges_distinct_cumulative n_components
#> 19                 45                          42            5
#> 20                 47                          44            7
#> 21                 47                          44            6
#>    largest_component diameter
#> 19         0.2000000        1
#> 20         0.1428571        1
#> 21         0.1666667        1
```

``` r

plot(docket,
     columns = c("n_nodes", "n_edges", "n_nodes_cumulative",
                 "n_edges_cumulative"),
     facets = FALSE)
```

![](argentina-tribunals_files/figure-html/growth-plot-1.png)

``` r

plot(docket, columns = c("n_components", "diameter"), facets = TRUE)
```

![](argentina-tribunals_files/figure-html/growth-plot-2.png)

At the inspected dates in 2005 and 2006, all active tribunals belong to
one component, involving up to 41 arbitrators. The largest reported
diameter is 14 in 2005; each graph step links arbitrators sharing an
active tribunal. At the last date, 2022, there are 6 active tribunals in
6 components.

The active-arbitrator count divided by active-tribunal count reaches
1.62 in 2005 and is 3.00 at the final date. A smaller ratio is
consistent with more shared memberships, but component structure and the
actual incidence are needed to describe how that overlap is arranged.

A tribunal’s external neighborhood consists of non-member arbitrators
connected to one of its members through another tribunal. These
neighborhood sizes are summarized within each active snapshot.

``` r

neighborhood <- hg_edges(tribunals, what = "summary", measure = "n_neighbors",
                          at = grid)
```

``` r

plot(neighborhood, columns = c("mean", "q25", "median", "q75"),
     facets = FALSE)
```

![](argentina-tribunals_files/figure-html/neighborhood-plot-1.png)

The largest mean neighborhood size is 4.5 arbitrators in 2005. The
surrounding time series shows whether this observation is isolated or
part of a sustained change.

The storyline display follows the eight arbitrators with the largest
tribunal counts (Tanahashi and Ma 2012). Columns are ordered by tribunal
constitution, and a line spans an arbitrator’s first and last displayed
tribunal. Gray bars mark common memberships. The layout brings
frequently co-occurring arbitrators closer together, and line width
represents appointment count. The lines do not represent continuous
observation or uninterrupted service between cases.

``` r

plot(tribunals, type = "storyline", spacing = "strength", width_by = "degree")
```

![](argentina-tribunals_files/figure-html/storyline-1.png)

Francisco ORREGO VICUÑA and Marc LALONDE share 3 tribunals, the largest
pair count among these eight arbitrators. Gabrielle KAUFMANN-KOHLER and
Henri C. ÁLVAREZ shares no tribunal with another member of the displayed
subset. The longest displayed span is for Francisco ORREGO VICUÑA, from
2001 to 2013. These are summaries of the selected appointments, rather
than measures of the full careers.

## Which tribunals held the docket together

For s = 1, the line graph connects tribunals sharing an arbitrator.
Tribunal betweenness accumulates the fractions of shortest paths between
other tribunals passing through it. Computing this measure within each
snapshot identifies cases that connect concurrently active tribunal
groups under the shared-member definition.

``` r

bridges <- hg_edge_centrality(tribunals, s = 1, measure = "betweenness",
                              at = grid, top = 1)
bridges
#>          time      edge s     measure      value
#> 1  2002-01-01  ARB/01/3 1 betweenness 0.00000000
#> 2  2003-01-01  ARB/01/8 1 betweenness 0.66666667
#> 3  2004-01-01 ARB/01/12 1 betweenness 0.22222222
#> 4  2005-01-01  ARB/02/8 1 betweenness 0.54940711
#> 5  2006-01-01  ARB/02/8 1 betweenness 0.54940711
#> 6  2007-01-01  ARB/05/1 1 betweenness 0.49692308
#> 7  2008-01-01  ARB/05/1 1 betweenness 0.46320346
#> 8  2009-01-01  ARB/04/1 1 betweenness 0.47186147
#> 9  2010-01-01 ARB/07/17 1 betweenness 0.15151515
#> 10 2011-01-01 ARB/07/17 1 betweenness 0.12987013
#> 11 2012-01-01 ARB/03/10 1 betweenness 0.06315789
#> 12 2013-01-01 ARB/03/10 1 betweenness 0.07500000
#> 13 2014-01-01 ARB/03/10 1 betweenness 0.02500000
#> 14 2015-01-01 ARB/03/10 1 betweenness 0.03296703
#> 15 2016-01-01 ARB/02/17 1 betweenness 0.00000000
#> 16 2017-01-01 ARB/02/17 1 betweenness 0.00000000
#> 17 2018-01-01 ARB/02/17 1 betweenness 0.00000000
#> 18 2019-01-01 ARB/02/17 1 betweenness 0.00000000
#> 19 2020-01-01 ARB/02/17 1 betweenness 0.00000000
#> 20 2021-01-01 ARB/02/17 1 betweenness 0.00000000
#> 21 2022-01-01 ARB/02/17 1 betweenness 0.00000000
```

Across the grid, 7 tribunals attain the largest positive betweenness at
least once. From 2016, the inspected snapshots have no active tribunal
with positive intermediary betweenness. A zero score is not attributable
to one cause without reference to the line-graph structure, because it
can occur in isolated or directly connected groups as well as fully
disconnected data.

The largest active docket on this grid occurs in 2007, with 27
tribunals. A closer view covers the ten highest-betweenness tribunals in
the snapshot dated 1 June 2006 (Aksoy et al. 2020). This is a ranked
subset of the snapshot, rather than a formally defined network backbone.

``` r

peak <- hg_snapshot(tribunals, at = as.Date("2006-06-01"))
backbone_cases <- hg_edge_centrality(peak, s = 1, measure = "betweenness",
                                     top = 10)
backbone <- hg_subset(peak, edges = backbone_cases)
```

``` r

plot(backbone, color_by = "economic_sector", legend_title = "economic sector")
```

![](argentina-tribunals_files/figure-html/backbone-plot-1.png)

The selected date contains 25 active tribunals. The top-ten subset
covers 4 economic sectors, and Francisco ORREGO VICUÑA appears on 3 of
its tribunals. The economic sector colors help describe the selected
cases without affecting their betweenness ranking.

Closeness calculated on the aggregate of all tribunals supplies a
further comparison. Aggregate paths can connect cases that were never
concurrently active, so this ranking describes a different relation from
snapshot closeness.

``` r

aggregate_cases <- hg_edge_centrality(argentina_all, s = 1,
                                      measure = "closeness", top = 10)
aggregate_cases
#>         edge s   measure     value
#> 1  ARB/07/17 1 closeness 0.3864734
#> 2   ARB/07/5 1 closeness 0.3700278
#> 3  ARB/03/13 1 closeness 0.3585836
#> 4   ARB/04/8 1 closeness 0.3585836
#> 5  ARB/03/15 1 closeness 0.3478261
#> 6  ARB/03/20 1 closeness 0.3478261
#> 7  ARB/08/14 1 closeness 0.3478261
#> 8  ARB/12/38 1 closeness 0.3443823
#> 9   ARB/05/2 1 closeness 0.3376952
#> 10  ARB/02/8 1 closeness 0.3344482
```

Among the 45 pairs in the selected aggregate top ten, 14 have no overlap
in their case intervals. Aggregation retains their shared-arbitrator
relations while removing the constraint of concurrent activity. The
aggregate analysis suits a research question about appointment history,
and the snapshot analysis suits a question about concurrent structure.

The following table reports aggregate betweenness for comparison with
the snapshot ranking.

``` r

aggregate_bridges <- hg_edge_centrality(argentina_all, s = 1,
                                        measure = "betweenness", top = 10)
aggregate_bridges
#>         edge s     measure      value
#> 1   ARB/07/5 1 betweenness 0.15209838
#> 2  ARB/03/10 1 betweenness 0.13913043
#> 3  ARB/07/17 1 betweenness 0.12971398
#> 4   ARB/05/2 1 betweenness 0.11784909
#> 5  ARB/03/15 1 betweenness 0.10109731
#> 6  ARB/03/27 1 betweenness 0.08490683
#> 7   ARB/04/1 1 betweenness 0.07816463
#> 8  ARB/03/20 1 betweenness 0.07620006
#> 9  ARB/04/14 1 betweenness 0.07171613
#> 10 ARB/12/38 1 betweenness 0.06957787
```

The aggregate top-ten betweenness and closeness lists share 6 tribunals.
The highest-betweenness subset is plotted by economic sector for
inspection of its membership structure.

``` r

central_tribunals <- hg_subset(argentina_all, edges = aggregate_bridges)
```

``` r

plot(central_tribunals, color_by = "economic_sector",
     legend_title = "economic sector")
```

![](argentina-tribunals_files/figure-html/aggregate-central-plot-1.png)

Within this selected subset, Brigitte STERN appears on 3 tribunals.
Shared membership helps explain the displayed connectivity, but the
aggregate still includes nonconcurrent appointments.

## Communities of arbitrators

Two community objectives are compared on the aggregate. IRMM iterates
weighted clique projection, Louvain partitioning, and hyperedge
reweighting (Kumar et al. 2020). Infomap partitions the association
projection by minimizing random-walk description length (Rosvall and
Bergstrom 2008). Each method uses 20 seeds. Its medoid is the run with
greatest summed adjusted mutual information with the other runs.
Hypergraph modularity subsequently scores the partitions using
majority-based hyperedge contributions (Kamiński et al. 2019).

``` r

irmm <- hg_communities(argentina_all, type = "irmm", seeds = 1:20,
                       n_runs = 20, max_iter = 300)
hg_modularity(argentina_all, irmm)
#>     type modularity edge_contribution degree_tax n_communities n_edges
#> 1 linear  0.6136052          0.893617  0.2800118            11      47
#>   total_weight
#> 1           47
infomap <- hg_communities(argentina_all, seeds = 1:20, n_runs = 20)
hg_modularity(argentina_all, infomap)
#>     type modularity edge_contribution degree_tax n_communities n_edges
#> 1 linear  0.6401226         0.8510638  0.2109413            14      47
#>   total_weight
#> 1           47
hg_agreement(irmm, infomap, method = c("ari", "ami"))
#>    n agreement aligned       ari       ami
#> 1 77 0.3116883      57 0.5772323 0.7344407
```

The IRMM medoid has 11 communities, sizes from 3 to 14, and hypergraph
modularity 0.614. Median agreement across its runs is 0.89. The Infomap
medoid has 14 communities, modularity 0.640, and median run agreement
1.00. Between the medoids, the adjusted Rand index is 0.58 and adjusted
mutual information is 0.73. The plot applies IRMM labels to the
previously selected top-ten snapshot tribunals.

``` r

plot(backbone, node_groups = irmm)
```

![](argentina-tribunals_files/figure-html/communities-plot-1.png)

The per-community decomposition gives the observed and reference
contributions underlying the total hypergraph modularity of the IRMM
partition.

``` r

hg_modularity(argentina_all, irmm, what = "communities")
#>    community n_nodes volume edge_contribution   degree_tax modularity
#> 1          2      13     35        0.21985816 0.1079383324 0.11191982
#> 2          6      12     20        0.13475177 0.0373855647 0.09736621
#> 3          8      14     30        0.17730496 0.0809069281 0.09639804
#> 4          4       7     14        0.09929078 0.0187384441 0.08055234
#> 5          7       8     13        0.07801418 0.0162174156 0.06179677
#> 6          9       6     11        0.05673759 0.0116976150 0.04503997
#> 7          3       5      6        0.04255319 0.0035444940 0.03900870
#> 8          1       3      3        0.02127660 0.0008957553 0.02038084
#> 9         10       3      3        0.02127660 0.0008957553 0.02038084
#> 10        11       3      3        0.02127660 0.0008957553 0.02038084
#> 11         5       3      3        0.02127660 0.0008957553 0.02038084
```

The community containing 13 arbitrators makes the largest contribution,
0.112, to total modularity 0.614. There are 4 communities of three
arbitrators and weighted degree volume three. Their member sets are
compared with the observed panels to determine whether each community
corresponds to a single tribunal.

## Argentina and the other cases

The table brings together the descriptive comparisons made above.
Concentration, repetition, assortativity, and null-model deviations
measure different aspects of tribunal membership. Their denominators and
reference distributions differ between subsets. A comparative
inferential analysis would need to specify a common estimand and account
for those differences.

|  | claims against Argentina | cases against other states |
|:---|:---|:---|
| tribunals | 47 | 695 |
| arbitrators | 77 | 420 |
| share of seats held by the ten busiest arbitrators | 31% | 20% |
| share of tribunals that repeat a panel | 6% | 2% |
| degree assortativity | 0.25 | 0.15 |
| repeated panels, z against the swap null | 28.6 | 18.6 |

## References

Aksoy, S. G., Joslyn, C., Ortiz Marrero, C., Praggastis, B., & Purvine,
E. (2020). Hypernetwork science via high-order hypergraph walks. *EPJ
Data Science*, 9, 16. <https://doi.org/10.1140/epjds/s13688-020-00231-0>

Chodrow, P. S. (2020). Configuration models of random hypergraphs.
*Journal of Complex Networks*, 8(3), cnaa018.
<https://doi.org/10.1093/comnet/cnaa018>

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141. <https://doi.org/10.1098/rsta.2023.0141>

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606–2621.

Kamiński, B., Poulin, V., Prałat, P., Szufel, P., & Théberge, F. (2019).
Clustering via hypergraph modularity. *PLOS ONE*, 14(11), e0224307.
<https://doi.org/10.1371/journal.pone.0224307>

Kumar, T., Vaidyanathan, S., Ananthapadmanabhan, H., Parthasarathy, S.,
& Ravindran, B. (2020). Hypergraph clustering by iteratively reweighted
modularity maximization. *Applied Network Science*, 5, 52.
<https://doi.org/10.1007/s41109-020-00300-3>

Rosvall, M., & Bergstrom, C. T. (2008). Maps of random walks on complex
networks reveal community structure. *Proceedings of the National
Academy of Sciences*, 105(4), 1118–1123.
<https://doi.org/10.1073/pnas.0706851105>

Tanahashi, Y., & Ma, K.-L. (2012). Design considerations for optimizing
storyline visualizations. *IEEE Transactions on Visualization and
Computer Graphics*, 18(12), 2679–2688.
<https://doi.org/10.1109/TVCG.2012.212>

Vinh, N. X., Epps, J., & Bailey, J. (2010). Information theoretic
measures for clusterings comparison: Variants, properties, normalization
and correction for chance. *Journal of Machine Learning Research*, 11,
2837–2854.
