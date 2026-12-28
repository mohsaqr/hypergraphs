# Temporal hypergraphs

A temporal hypergraph is a hypergraph whose hyperedges carry time. Each
hyperedge has an interval, from its start to its end, and each
membership can carry its own time within that interval. A snapshot is
the static hypergraph of the hyperedges selected at one time or within
one window. An active snapshot holds the hyperedges whose interval
overlaps the window. A cumulative snapshot holds every hyperedge that
has started by the end of the window.

Temporal data often repeat the same set of nodes many times. The same
data can then be represented with or without the repetitions, and as a
hypergraph or as its pairwise projection. The representations differ in
size and in what they retain. This article builds the temporal
hypergraph of the problem steps of an AI-tutoring event log and follows
its growth. It then compares the representations of a snapshot and
analyzes the snapshot by the sizes and the centrality of its hyperedges,
by its motifs and by its communities.

## Data

The examples use `tutor_events`, a simulated event log of 200 children
working through mathematics skills with an AI tutor. In each problem
step a child attempts an answer, the platform marks it right or wrong,
and the tutor responds. The tutor praises a right answer, and after a
wrong one it gives a hint, asks a question, gives an order, disproves
the answer or reassures the child, and may offer to skip the step. A
step usually ends with a right answer or when the child quits. Each row
is one event with its time, and the columns `vocabulary` and `age`
describe the child.

``` r

library(hypergraphs)
head(tutor_events)
#>   child session    step order   event                time vocabulary age
#> 1     1    1-01 1-01-01     1 Attempt 2025-09-30 14:09:40        low   7
#> 2     1    1-01 1-01-01     2   Right 2025-09-30 14:09:40        low   7
#> 3     1    1-01 1-01-01     3  Praise 2025-09-30 14:09:40        low   7
#> 4     1    1-01 1-01-02     4 Attempt 2025-09-30 14:09:49        low   7
#> 5     1    1-01 1-01-02     5   Wrong 2025-09-30 14:09:49        low   7
#> 6     1    1-01 1-01-02     6   Order 2025-09-30 14:09:49        low   7
```

## The temporal hypergraph

The states are the nodes, and each problem step is one hyperedge. The
column `time` gives the time of each event, so every membership has its
own time, and a step lasts from its first event to its last.

``` r

steps <- hypergraph(tutor_events, type = "temporal", node = "event",
                    hyperedge = "step", time = "time")
steps
#> Temporal hypergraph: 11 nodes, 7350 hyperedges, 24841 event times
#> Format: interval; memberships carry their own times
#>   (a hyperedge spans its first to its last membership)
#> Time: days since 2025-09-15 15:12:53; observed from 2025-09-15 15:12:53 to
#>   2025-10-16 22:06:03
#>     edge               start                 end members                       
#>  1-01-01 2025-09-30 14:09:40 2025-09-30 14:09:40 Attempt, Right, Praise        
#>  1-01-02 2025-09-30 14:09:49 2025-09-30 14:10:01 Attempt, Wrong, Order, Ques...
#>  1-01-03 2025-09-30 14:10:10 2025-09-30 14:10:10 Attempt, Right, Praise        
#>  1-01-04 2025-09-30 14:10:16 2025-09-30 14:10:16 Attempt, Right, Praise        
#>  1-01-05 2025-09-30 14:10:23 2025-09-30 14:10:23 Attempt, Right, Praise        
#>  1-02-01 2025-09-30 14:14:24 2025-09-30 14:14:24 Attempt, Right, Praise        
#>  1-02-02 2025-09-30 14:14:27 2025-09-30 14:14:46 Attempt, Wrong, Question, H...
#>  1-02-03 2025-09-30 14:14:55 2025-09-30 14:14:55 Attempt, Right, Praise        
#>  1-02-04 2025-09-30 14:15:03 2025-09-30 14:15:52 Attempt, Wrong, Question, H...
#>  1-03-01 2025-09-30 14:16:34 2025-09-30 14:16:34 Attempt, Right, Praise        
#> ... 7340 more hyperedges
```

Times are counted in days from the first event of the log. The summary
gives the number of steps, their mean size and their mean duration.

``` r

step_summary <- summary(steps)
step_summary[c("n_hyperedges", "last_time", "mean_edge_size",
               "mean_duration")]
#>   n_hyperedges last_time mean_edge_size mean_duration
#> 1         7350  31.28692        3.86068  0.0001078245
```

The log holds 7,350 steps over 31 days. A step holds 3.9 states on
average and lasts 9 seconds on average.

A column that is constant within a step is kept as an attribute of the
hyperedge. The table of the hyperedges lists the start and the end of
each step with these attributes.

``` r

step_table <- hg_get(steps, what = "edges")
head(step_table)
#>      edge    start      end child session vocabulary age
#> 1 1-01-01 14.95609 14.95609     1    1-01        low   7
#> 2 1-01-02 14.95620 14.95634     1    1-01        low   7
#> 3 1-01-03 14.95644 14.95644     1    1-01        low   7
#> 4 1-01-04 14.95652 14.95652     1    1-01        low   7
#> 5 1-01-05 14.95660 14.95660     1    1-01        low   7
#> 6 1-02-01 14.95938 14.95938     1    1-02        low   7
```

The columns `child`, `session`, `vocabulary` and `age` are the
attributes of the steps.

## Growth

The growth of a temporal hypergraph is followed on a grid of times. In
cumulative mode each row counts the hyperedges that have started by the
end of its window, here the day that begins at `time` (Coupette et al.
2024). The column `n_edges` counts every step, and `n_edges_distinct`
counts the distinct sets of states among them.

``` r

daily <- hg_growth(steps, step = 1, mode = "cumulative")
head(daily)
#>   time n_nodes n_edges n_edges_distinct n_memberships
#> 1    0      11     244               15          1418
#> 2    1      11     602               16          3181
#> 3    2      11     952               22          5237
#> 4    3      11    1377               26          7509
#> 5    4      11    1799               29          9947
#> 6    5      11    2034               30         11164
```

``` r

plot(daily, columns = c("n_edges", "n_edges_distinct"), facets = TRUE)
```

![](temporal-hypergraphs_files/figure-html/growth-plot-1.png)

The number of steps grows through the first three weeks. The number of
distinct sets grows quickly in the first days and changes little
afterward. At the end of the second week the log holds 5,562 of its
7,350 steps and 35 of its 37 sets. A step in progress counts with the
states it holds so far, so the number of distinct sets can fall slightly
when such a step is completed.

A series of snapshots summarizes the log window by window. Each row
below is the active snapshot of one week.

``` r

weekly <- hg_snapshots(steps, step = 7, window = 7)
weekly
#> Snapshots of a temporal hypergraph: 5 (window = 7, in days)
#>  snapshot time            datetime n_nodes n_hyperedges n_distinct_sets
#>         0    0 2025-09-15 15:12:53      11         2229              32
#>         7    7 2025-09-22 15:12:53      11         3333              25
#>        14   14 2025-09-29 15:12:53      11         1771              24
#>        21   21 2025-10-06 15:12:53       0            0               0
#>        28   28 2025-10-13 15:12:53      11           17               5
```

The fourth week holds no step, and the steps of the fifth week fall on
the last day of observation.

## Snapshots

A snapshot is a static hypergraph, and every measure of a hypergraph
applies to it. Without `at`, a cumulative snapshot holds every hyperedge
of the observed period. With `multiedges = FALSE`, hyperedges with the
same members are combined into one hyperedge, and its multiplicity is
the number of hyperedges that were combined.

``` r

all_steps <- hg_snapshot(steps, mode = "cumulative")
distinct_steps <- hg_snapshot(steps, mode = "cumulative", multiedges = FALSE)
frequent_sets <- hg_get(distinct_steps, sort_by = "multiplicity", top = 5)
frequent_sets
#>   hyperedge size                                        members multiplicity
#> 1   1-01-01    3                         Attempt, Praise, Right         5230
#> 2   1-02-04    6  Attempt, Hint, Praise, Question, Right, Wrong          549
#> 3  10-05-02    5            Attempt, Hint, Praise, Right, Wrong          483
#> 4   1-01-02    6 Attempt, Order, Praise, Question, Right, Wrong          294
#> 5 102-02-02    5           Attempt, Order, Praise, Right, Wrong          153
```

The first set is the step without a wrong answer, and it accounts for
5,230 of the 7,350 steps. The other four hold a wrong answer and a right
one, with a hint or an order, with or without a question.

An active snapshot holds the hyperedges whose interval overlaps one
window. The growth table with a window of one day counts the steps of
each day, and its largest row gives the day with the most steps.

``` r

per_day <- hg_growth(steps, step = 1, window = 1)
busiest <- per_day[which.max(per_day$n_edges), ]
busiest[c("time", "n_edges", "n_edges_distinct")]
#>    time n_edges n_edges_distinct
#> 11   10     636               17
```

``` r

busy_day <- hg_snapshot(steps, at = busiest$time, window = 1,
                        mode = "active", multiedges = FALSE)
busy_sets <- hg_get(busy_day, sort_by = "multiplicity", top = 8)
busy_sets[c("hyperedge", "size", "multiplicity")]
#>   hyperedge size multiplicity
#> 1 116-01-01    3          480
#> 2 116-05-04    5           43
#> 3 116-07-03    6           33
#> 4 138-05-01    6           30
#> 5 116-03-01    5           15
#> 6 116-01-02    7            7
#> 7 124-01-04    7            6
#> 8 116-04-01    6            4
```

The snapshot of that day holds 17 distinct sets. The figure plots the
eight most frequent of them, each in its own panel, with the states of
the set on a circle and the set plotted as a region around them.

``` r

frequent_that_day <- hg_subset(busy_day, edges = busy_sets$hyperedge)
plot(frequent_that_day, dismantled = TRUE, ncol = 4)
```

![](temporal-hypergraphs_files/figure-html/busiest-plot-1.png)

## Representations

The same data can be written as four objects (Coupette et al. 2024). The
multihypergraph keeps every hyperedge, and the binary hypergraph keeps
each distinct set of nodes once. Each has a pairwise projection that
connects two nodes when a hyperedge holds both. The multigraph has one
edge for every hyperedge that two nodes share. The binary graph has one
edge for each pair of nodes that share at least one hyperedge.

``` r

representations <- hg_representations(all_steps)
representations
#>   representation       type n_nodes n_edges mean_degree median_degree
#> 1             bg      graph      11      53    9.636364            10
#> 2             mg      graph      11   48167 8757.636364          6924
#> 3             bh hypergraph      11      37   22.272727            21
#> 4             mh hypergraph      11    7350 2579.636364          1267
```

The 7,350 steps hold 37 distinct sets. Their projection holds 48,167
edges between 53 pairs of states. The 11 states allow 55 pairs, so the
binary graph is almost complete and records little about the states that
occur together. The binary hypergraph is the smallest of the four
objects, and it still tells the sets of states apart.

## Sizes of the hyperedges

The size of a hyperedge is its number of nodes. The summary of the sizes
at a time is taken over the hyperedges of the snapshot at that time.
With `snapshot_mode = "cumulative"` the snapshot holds every step that
has started by that time.

``` r

weeks <- c(7, 14, 21)
size_summary <- hg_edges(steps, what = "summary", measure = "size",
                         at = weeks, snapshot_mode = "cumulative")
size_summary
#>   time n_edges     mean       sd min q25 median q75 max
#> 1    7    2229 3.888739 1.454641   3   3      3   5   9
#> 2   14    5562 3.820748 1.403766   3   3      3   5   9
#> 3   21    7333 3.860085 1.435105   3   3      3   5   9
```

The distribution of the sizes at the same times gives the share of steps
of each size and the share of steps of that size or larger (`ccdf`).

``` r

size_distribution <- hg_edges(steps, what = "distribution", measure = "size",
                              at = weeks, snapshot_mode = "cumulative")
after_three_weeks <- subset(size_distribution, time == 21)
after_three_weeks
#>    time value    n  proportion        ccdf
#> 15   21     3 5218 0.711577799 1.000000000
#> 16   21     4   11 0.001500068 0.288422201
#> 17   21     5  649 0.088504023 0.286922133
#> 18   21     6 1007 0.137324424 0.198418110
#> 19   21     7  274 0.037365335 0.061093686
#> 20   21     8  163 0.022228283 0.023728351
#> 21   21     9   11 0.001500068 0.001500068
```

``` r

plot(size_distribution)
```

![](temporal-hypergraphs_files/figure-html/sizes-plot-1.png)

The three curves nearly coincide, so the sizes of the steps keep one
distribution while the log grows. After three weeks 71% of the steps
hold three states, and the larger steps hold at least one wrong answer.

The attributes of the hyperedges select the steps of one group. The
steps of the children with low and with high vocabulary scores are taken
from the snapshot of all steps, and the sizes of each group are
summarized.

``` r

low_steps <- hg_subset(all_steps, where = list(vocabulary = "low"))
high_steps <- hg_subset(all_steps, where = list(vocabulary = "high"))
low_sizes <- hg_edges(low_steps, what = "summary", measure = "size")
high_sizes <- hg_edges(high_steps, what = "summary", measure = "size")
group_sizes <- rbind(low = low_sizes, high = high_sizes)
group_sizes
#>      n_edges     mean       sd min q25 median q75 max
#> low     3049 4.100689 1.530753   3   3      3   5   9
#> high    4301 3.690537 1.339655   3   3      3   3   9
```

The steps of the children with low vocabulary scores hold 4.10 states on
average, against 3.69 for the children with high scores. At least a
quarter of their steps hold 5 states or more, as a step with a wrong
answer, one response of the tutor and a right answer does.

## Centrality of the hyperedges

The centrality of a hyperedge is computed on a line graph. Each
hyperedge is a vertex of the line graph, and two hyperedges are adjacent
when they share at least `s` nodes (Aksoy et al. 2020). The betweenness
of a hyperedge is the share of the shortest paths between other
hyperedges that pass through it. With `s = 1` every two sets of states
are adjacent, because every step holds `Attempt`, and every betweenness
is 0. With `s = 6` two sets are adjacent when they share at least six
states.

``` r

central <- hg_edge_centrality(distinct_steps, s = 6, measure = "betweenness",
                              top = 6)
central
#>        edge s     measure      value
#> 1 121-02-02 6 betweenness 0.09519530
#> 2 144-02-02 6 betweenness 0.09450894
#> 3  51-08-03 6 betweenness 0.05766383
#> 4  67-02-02 6 betweenness 0.03061729
#> 5   1-02-02 6 betweenness 0.02306123
#> 6  45-02-03 6 betweenness 0.02306123
```

The six sets with the highest betweenness are taken from the snapshot,
with their sizes and the number of steps that hold each.

``` r

central_steps <- hg_subset(distinct_steps, edges = central$edge)
central_sets <- hg_get(central_steps)
central_sets[c("hyperedge", "size", "multiplicity")]
#>   hyperedge size multiplicity
#> 1   1-02-02    8          114
#> 2 121-02-02    9            2
#> 3 144-02-02    9            5
#> 4  45-02-03    9            3
#> 5  51-08-03    9            1
#> 6  67-02-02    8            2
```

``` r

plot(central_steps, dismantled = TRUE, ncol = 3)
```

![](temporal-hypergraphs_files/figure-html/centrality-plot-1.png)

The sets with the highest betweenness are large, and all but one are
rare. The three highest hold nine states, among them `Right` and
`Praise` together with `Reassure` and `SkipOffer`. Such a set shares at
least six states with sets of steps that hold a right answer and with
sets of steps that a child quits. It therefore lies on shortest paths
between the two kinds.

## Motifs

A motif is a small pattern of overlapping hyperedges. In a hypergraph
whose hyperedges all hold three nodes, four nodes can carry two, three
or four hyperedges. These patterns are the motifs Y, T and O (Coupette
et al. 2024). The count of each motif is compared with its count in
random hypergraphs that keep the degree of every node, drawn from a
configuration model (Chodrow 2020).

The steps hold between three and nine states, so the census is taken on
hyperedges of three states from the same log. A window of three
consecutive events with three different states gives one such hyperedge.

``` r

windows <- hypergraph(tutor_events, type = "window", action = "event",
                      actor = "child", session = "session", time = "order",
                      window = 3)
triples <- hg_subset(windows, size = 3)
triples
#> Hypergraph: 11 nodes, 39 hyperedges (sizes 3: 39)
#> Source: windowed sequences, window = 3, step = 1
#>   (36535 windows from 1769 sequences)
#>  hyperedge size                  members weight
#>         h2    3  Attempt, Disprove, Hint    137
#>         h3    3 Attempt, Disprove, Right     63
#>         h4    3 Attempt, Disprove, Wrong    194
#>         h6    3     Attempt, Hint, Order      6
#>         h7    3  Attempt, Hint, Question    575
#>         h8    3      Attempt, Hint, Quit      1
#>         h9    3     Attempt, Hint, Right    596
#>        h10    3     Attempt, Hint, Wrong   3254
#>        h12    3 Attempt, Order, Question    463
#>        h13    3     Attempt, Order, Quit      6
#> ... 29 more rows
```

``` r

motifs <- hg_motifs(triples, n = 200, seed = 1)
motif_table <- hg_get(motifs)
motif_table[c("motif", "count", "expected", "z", "p_value")]
#>   motif count expected        z     p_value
#> 1     Y    59   46.065 2.178623 0.049751244
#> 2     T    26   13.960 2.987823 0.004975124
#> 3     O    10    1.715 6.168809 0.004975124
```

Each motif occurs more often than in the random hypergraphs. The motif
O, in which all four sets of three among four states occur, is counted
10 times against 1.7 expected. The windows therefore return to a few
groups of four states more often than the degrees of the states alone
produce.

## Communities and modularity

A community is a set of nodes whose hyperedges fall mostly inside the
set. Iteratively reweighted modularity maximization finds communities
from the hyperedges (Kumar et al. 2020), and Infomap finds them on the
pairwise projection (Rosvall and Bergstrom 2008). Each result below is
the medoid partition of ten runs. This section uses the optional
`igraph` package.

``` r

from_steps <- hg_communities(all_steps, type = "irmm", n_runs = 10,
                             seeds = 1:10)
from_sets <- hg_communities(distinct_steps, type = "irmm", n_runs = 10,
                            seeds = 1:10)
from_pairs <- hg_communities(all_steps, n_runs = 10, seeds = 1:10)
```

The first partition is found on all steps, so a frequent set of states
weighs more than a rare one. The second is found on the distinct sets,
each counted once. The third is found on the pairwise projection of all
steps.

``` r

membership_steps <- hg_get(from_steps)
membership_sets <- hg_get(from_sets)
memberships <- merge(membership_steps, membership_sets, by = "node",
                     suffixes = c("_steps", "_sets"))
memberships
#>         node community_steps community_sets
#> 1    Attempt               1              1
#> 2   Disprove               2              1
#> 3       Hint               2              1
#> 4      Order               2              2
#> 5     Praise               1              1
#> 6   Question               2              1
#> 7       Quit               2              2
#> 8   Reassure               2              2
#> 9      Right               1              1
#> 10 SkipOffer               2              2
#> 11     Wrong               2              1
```

On all steps, `Attempt`, `Praise` and `Right` form one community and the
other states the second. These three states are the most frequent set,
and its weight decides the partition. On the distinct sets every set
counts once, and `Quit`, `Reassure` and `SkipOffer` form a community
with `Order`.

The modularity of a partition is the share of the hyperedge weight that
falls within communities, less the share expected when the nodes keep
their degrees and the hyperedges their sizes (Kamiński et al. 2019). In
the linear form, a hyperedge with a majority of its nodes in one
community contributes the share of its nodes in that community.

``` r

modularity_steps <- hg_modularity(all_steps, from_steps)
modularity_steps[c("modularity", "edge_contribution", "degree_tax",
                   "n_communities")]
#>   modularity edge_contribution degree_tax n_communities
#> 1 0.02294806         0.8145943  0.7916462             2
```

``` r

by_community <- hg_modularity(all_steps, from_steps, what = "communities")
by_community
#>   community n_nodes volume edge_contribution degree_tax  modularity
#> 1         1       3  21377        0.76538095 0.70478986  0.06059109
#> 2         2       8   6999        0.04921331 0.08685635 -0.03764303
```

The contribution of the hyperedges is close to the expected
contribution, so the modularity is low. `Attempt` belongs to every step,
and every step with a wrong answer holds states of both communities. The
first community contributes more than expected and the second less.

Partitions of the same nodes are compared by their sizes and by their
agreement. The adjusted mutual information is 1 for identical partitions
and 0 for the agreement expected by chance (Vinh et al. 2010).

``` r

comparison <- hg_compare_communities(steps = from_steps, sets = from_sets,
                                     pairs = from_pairs, hg = all_steps)
partition_sizes <- hg_get(comparison)
partition_sizes[c("model", "n_communities", "largest_size", "second_size")]
#>   model n_communities largest_size second_size
#> 1 steps             2            8           3
#> 2  sets             2            7           4
#> 3 pairs             1           11          NA
```

``` r

agreement <- hg_get(comparison, what = "similarity")
agreement
#>   model_a model_b n_nodes       ami         ari       nmi
#> 1   steps    sets      11 0.1625127 -0.01583113 0.2438707
#> 2   steps   pairs      11 0.0000000  0.00000000 0.0000000
#> 3    sets   pairs      11 0.0000000  0.00000000 0.0000000
```

The two partitions found on the hyperedges have an adjusted mutual
information of 0.16, so they agree little beyond chance. The answer
depends on whether a repeated set of states counts once or as often as
it occurs. Infomap finds 1 community on the pairwise projection, which
is almost complete, and its agreement with either partition is 0.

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

Vinh, N. X., Epps, J., & Bailey, J. (2010). Information theoretic
measures for clusterings comparison: Variants, properties, normalization
and correction for chance. *Journal of Machine Learning Research*, 11,
2837–2854.
