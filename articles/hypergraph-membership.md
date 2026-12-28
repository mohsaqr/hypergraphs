# Hypergraph analysis

A hypergraph is a network in which an edge can hold any number of nodes.
A hyperedge binds a set of nodes that belong together, such as the
authors of a paper, the members of a team or the events of a problem
step. It holds all of its members at once. A step in which a child
answers wrongly, receives a hint and then answers rightly is one
hyperedge of those states. A pairwise network of the same data replaces
the step by the pairs of its states, so it records that a hint occurred
with a wrong answer and with a right answer. It loses that the three
occurred in one step.

The set of nodes that belong together is defined when the hypergraph is
constructed. Membership data name the group of each node, and each group
becomes one hyperedge. A sequence of events gives the windows of
consecutive events, a network gives its cliques, and records with a
start and an end give hyperedges that are active for a time. Each of
these inputs is accepted by
[`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md).

This vignette follows one analysis from the data to the structure. It
builds the hypergraph of the steps of an AI-tutoring event log from
membership data and analyzes it in the order of a network analysis. The
order is description, plotting, the structure that exceeds chance, the
importance of each state, the backbone, the comparison of two groups of
children, communities, the pairwise network and the simplicial complex.
The last section builds hypergraphs of the same log from windows and
from cliques.

## Data

The examples use `tutor_events`, a simulated event log of 200 children
working through mathematics skills with an AI tutor. In each problem
step a child attempts an answer and the platform marks it right or
wrong. The tutor praises a right answer, and after a wrong one it gives
a hint, asks a question, gives an order, disproves the answer or
reassures the child, and may offer to skip the step. A step usually ends
with a right answer or when the child quits. Each row is one event, and
the columns `vocabulary` and `age` describe the child.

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

## Building the hypergraph

Membership data are a data frame in long format, with one row per member
of a group. One column names the member, and another names the group it
belongs to. The groups can have any size, and a member can belong to any
number of groups. In the event log the states are the nodes, and each
step is the hyperedge of the states that occur in it. A state that
occurs twice in a step counts once.

``` r

steps <- hypergraph(tutor_events, type = "membership", node = "event",
                    hyperedge = "step")
steps
#> Hypergraph: 11 nodes, 7350 hyperedges
#>   (sizes 3: 5230, 4: 11, 5: 650, 6: 1008, 7: 275, 8: 165, 9: 11)
#> Source: group membership (node = event, hyperedge = step)
#>  hyperedge size
#>    1-01-01    3
#>    1-01-02    6
#>    1-01-03    3
#>    1-01-04    3
#>    1-01-05    3
#>    1-02-01    3
#>    1-02-02    8
#>    1-02-03    3
#>    1-02-04    6
#>    1-03-01    3
#>                                                           members
#>                                            Attempt, Praise, Right
#>                    Attempt, Order, Praise, Question, Right, Wrong
#>                                            Attempt, Praise, Right
#>                                            Attempt, Praise, Right
#>                                            Attempt, Praise, Right
#>                                            Attempt, Praise, Right
#>  Attempt, Hint, Order, Question, Quit, Reassure, SkipOffer, Wrong
#>                                            Attempt, Praise, Right
#>                     Attempt, Hint, Praise, Question, Right, Wrong
#>                                            Attempt, Praise, Right
#> ... 7340 more rows
```

The same hypergraph is built by
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
which takes the same arguments without `type`.

``` r

same_steps <- hypergraph_membership(tutor_events, node = "event",
                                    hyperedge = "step")
identical(same_steps, steps)
#> [1] TRUE
```

## Describing the hypergraph

The summary gives the number of nodes and hyperedges, the density of the
incidence matrix, and the mean size of a hyperedge. It also gives the
share of pairs of nodes that occur together in at least one hyperedge.

``` r

step_summary <- hg_measures(steps, what = "summary")
step_summary
#>   n_nodes n_hyperedges   density avg_edge_size pairwise_participation
#> 1      11         7350 0.3509709       3.86068              0.9636364
```

A step holds 3.9 states on average, and 96% of the pairs of states occur
together in some step. The size of a hyperedge is the number of states
in a step.

``` r

step_sizes <- hg_measures(steps, what = "distribution", measure = "size")
step_sizes
#>   value    n  proportion        ccdf
#> 1     3 5230 0.711564626 1.000000000
#> 2     4   11 0.001496599 0.288435374
#> 3     5  650 0.088435374 0.286938776
#> 4     6 1008 0.137142857 0.198503401
#> 5     7  275 0.037414966 0.061360544
#> 6     8  165 0.022448980 0.023945578
#> 7     9   11 0.001496599 0.001496599
```

The 5,230 steps of size three hold `Attempt`, `Right` and `Praise` and
no wrong answer. The larger steps hold at least one wrong answer and the
tutor’s response to it. The figure plots the share of steps of each size
or larger, on a log scale.

``` r

plot(step_sizes)
```

![](hypergraph-membership_files/figure-html/sizes-plot-1.png)

The degree of a state is the number of steps in which it occurs.

``` r

state_degree <- hg_get(steps, what = "nodes", sort_by = "degree")
state_degree
#>         node degree
#> 1    Attempt   7350
#> 2      Right   7016
#> 3     Praise   7011
#> 4      Wrong   2120
#> 5       Hint   1564
#> 6   Question   1267
#> 7      Order    772
#> 8   Reassure    378
#> 9  SkipOffer    360
#> 10      Quit    334
#> 11  Disprove    204
```

Every step holds an attempt, 2,120 steps hold a wrong answer, and a
child quits 334 steps. The figure plots the share of states with each
degree or larger.

``` r

degree_distribution <- hg_measures(steps, what = "distribution",
                                   measure = "hyperdegree")
plot(degree_distribution)
```

![](hypergraph-membership_files/figure-html/degree-plot-1.png)

## Plotting the hypergraph

The figure plots the whole hypergraph. Steps with the same set of states
are plotted once, so the 7,350 steps become one region for each distinct
set, colored by the number of steps with that set.

``` r

plot(steps)
```

![](hypergraph-membership_files/figure-html/whole-plot-1.png)

The regions overlap where sets share states, and every set holds
`Attempt`. The most frequent sets are easier to read on their own.
Counting each distinct set of states, and keeping the eight most
frequent, gives the ways in which steps recur. The share is the count
divided by the number of steps.

``` r

step_sets <- hypergraph(tutor_events, type = "membership", node = "event",
                        hyperedge = "step", top = 8)
frequent_steps <- hg_get(step_sets, what = "sets")
frequent_steps
#>       group
#> 1 All steps
#> 2 All steps
#> 3 All steps
#> 4 All steps
#> 5 All steps
#> 6 All steps
#> 7 All steps
#> 8 All steps
#>                                                                 hyperedge
#> 1                                                Attempt + Praise + Right
#> 2                      Attempt + Hint + Praise + Question + Right + Wrong
#> 3                                 Attempt + Hint + Praise + Right + Wrong
#> 4                     Attempt + Order + Praise + Question + Right + Wrong
#> 5                                Attempt + Order + Praise + Right + Wrong
#> 6 Attempt + Hint + Order + Question + Quit + Reassure + SkipOffer + Wrong
#> 7                      Attempt + Disprove + Hint + Praise + Right + Wrong
#> 8         Attempt + Hint + Question + Quit + Reassure + SkipOffer + Wrong
#>                                                                       set size
#> 1                                                Attempt + Praise + Right    3
#> 2                      Attempt + Hint + Praise + Question + Right + Wrong    6
#> 3                                 Attempt + Hint + Praise + Right + Wrong    5
#> 4                     Attempt + Order + Praise + Question + Right + Wrong    6
#> 5                                Attempt + Order + Praise + Right + Wrong    5
#> 6 Attempt + Hint + Order + Question + Quit + Reassure + SkipOffer + Wrong    8
#> 7                      Attempt + Disprove + Hint + Praise + Right + Wrong    6
#> 8         Attempt + Hint + Question + Quit + Reassure + SkipOffer + Wrong    7
#>   count      share
#> 1  5230 0.71156463
#> 2   549 0.07469388
#> 3   483 0.06571429
#> 4   294 0.04000000
#> 5   153 0.02081633
#> 6   114 0.01551020
#> 7   108 0.01469388
#> 8    99 0.01346939
```

The first set is the step without a wrong answer. The next four hold a
wrong answer and a right one, with a hint or an order, with or without a
question. The sixth and eighth sets hold `Quit`, where the tutor offers
to skip the step, reassures the child, and the child leaves without a
right answer.

The figure plots the eight sets as hyperedges. Each set is a region
plotted around its states and colored by the number of steps with that
set, and each state is a dot sized by the number of steps in which it
occurs.

``` r

plot(step_sets)
```

![](hypergraph-membership_files/figure-html/sets-plot-1.png)

The dismantled view plots each set in its own panel, with the states of
the set on a circle and the set plotted as a region around them. The
panels run in order of the number of steps with the set, from the step
without a wrong answer to the steps a child quits.

``` r

plot(step_sets, dismantled = TRUE, ncol = 4)
```

![](hypergraph-membership_files/figure-html/sets-dismantled-1.png)

The incidence view plots the sets as the columns of a matrix of states.
The dots of a column are the states of one set, the bar above it is the
number of steps with that set, and the bar beside each state is the
number of sets that hold it.

``` r

plot(step_sets, type = "incidence")
```

![](hypergraph-membership_files/figure-html/sets-incidence-1.png)

## Pairs of states beyond chance

Two states that occur in many steps occur together in many steps by
chance alone. This adaptation of HYPA (LaRock et al. 2020) compares the
number of steps that hold both states of a pair with the number expected
when every state keeps its total co-occurrence and the states are paired
at random. A ratio above one marks a pair that occurs together more
often than this null predicts, and a ratio below one a pair that occurs
together less often. The Benjamini–Hochberg adjustment covers the 55
pairs in each tail separately (Benjamini and Hochberg 1995). HYPA uses a
strict upper tail, which can flag too many small counts. The flags stay
exploratory even after adjustment.

``` r

state_pairs <- hypa(steps, p_adjust = "BH")
state_pairs
#>         from        to observed   expected      ratio       p_under
#> 1     Praise     Right     7011 4892.63423 1.43297040  1.000000e+00
#> 2   Reassure SkipOffer      360   51.71994 6.96056461  1.000000e+00
#> 3       Quit SkipOffer      334   45.43465 7.35121685  1.000000e+00
#> 4       Quit  Reassure      334   47.43917 7.04059513  1.000000e+00
#> 5       Hint     Wrong     1564  867.88072 1.80209096  1.000000e+00
#> 6    Attempt    Praise     7011 5691.37040 1.23186500  1.000000e+00
#> 7    Attempt     Right     7016 5699.11466 1.23106841  1.000000e+00
#> 8   Question     Wrong     1267  754.54941 1.67914782  1.000000e+00
#> 9      Order     Wrong      772  437.36334 1.76512281  1.000000e+00
#> 10     Order  Question      531  275.01453 1.93080706  1.000000e+00
#> 11      Hint  Question      893  545.72432 1.63635734  1.000000e+00
#> 12     Order  Reassure      235   92.78101 2.53284579  1.000000e+00
#> 13  Question SkipOffer      329  153.30438 2.14605741  1.000000e+00
#> 14  Question  Reassure      339  160.06797 2.11785037  1.000000e+00
#> 15  Question      Quit      305  140.61564 2.16903327  1.000000e+00
#> 16     Order SkipOffer      223   88.86060 2.50954861  1.000000e+00
#> 17     Order      Quit      206   81.50576 2.52742866  1.000000e+00
#> 18  Disprove      Hint      192   85.08682 2.25651874  1.000000e+00
#> 19      Hint      Quit      269  161.73573 1.66320698  1.000000e+00
#> 20      Hint SkipOffer      285  176.33029 1.61628500  1.000000e+00
#> 21      Hint  Reassure      293  184.10975 1.59144209  1.000000e+00
#> 22  Disprove     Wrong      204  117.64586 1.73401763  1.000000e+00
#> 23  Reassure     Wrong      378  254.56058 1.48491175  1.000000e+00
#> 24 SkipOffer     Wrong      360  243.80426 1.47659437  1.000000e+00
#> 25      Quit     Wrong      334  223.62500 1.49357182  1.000000e+00
#> 26  Disprove SkipOffer       38   23.90251 1.58979110  9.972184e-01
#> 27  Disprove      Quit       35   21.92414 1.59641370  9.964461e-01
#> 28  Disprove  Reassure       38   24.95706 1.52261533  9.944650e-01
#> 29  Disprove  Question       72   73.97584 0.97329069  4.392506e-01
#> 30   Attempt      Hint     1564 2039.92210 0.76669595  2.097661e-29
#> 31   Attempt     Wrong     2120 2820.51203 0.75163657  6.716828e-46
#> 32   Attempt     Order      772 1028.00663 0.75096792  1.944552e-17
#> 33      Hint     Order      237  316.32098 0.74923895  1.722183e-06
#> 34      Hint     Right     1295 1753.63611 0.73846563  9.256707e-32
#> 35   Attempt  Disprove      204  276.52232 0.73773429  2.751994e-06
#> 36      Hint    Praise     1290 1751.25318 0.73661537  3.661673e-32
#> 37     Right     Wrong     1786 2424.67679 0.73659302  2.364668e-44
#> 38    Praise     Wrong     1781 2421.38200 0.73553037  1.187851e-44
#> 39   Attempt  Question     1267 1773.54097 0.71439004  2.914221e-38
#> 40  Disprove    Praise      169  237.39171 0.71190354  1.697400e-06
#> 41  Disprove     Right      169  237.71473 0.71093617  1.540875e-06
#> 42     Order    Praise      566  882.53364 0.64133533  8.436834e-31
#> 43     Order     Right      566  883.73451 0.64046384  5.424514e-31
#> 44   Attempt      Quit      334  525.62244 0.63543710  1.437446e-19
#> 45   Attempt  Reassure      378  598.33540 0.63175270  1.667508e-22
#> 46  Question     Right      962 1524.63935 0.63096889  1.285005e-55
#> 47    Praise  Question      959 1522.56759 0.62985710  6.838052e-56
#> 48   Attempt SkipOffer      360  573.05306 0.62821408  4.940183e-22
#> 49  Disprove     Order       21   42.87900 0.48975026  1.661284e-04
#> 50  Reassure     Right       44  514.36403 0.08554253 3.292819e-160
#> 51    Praise  Reassure       43  513.66509 0.08371213 5.318227e-161
#> 52    Praise SkipOffer       26  491.96045 0.05284978 5.814938e-172
#> 53     Right SkipOffer       26  492.62986 0.05277796 3.064099e-172
#> 54    Praise      Quit        0  451.24173 0.00000000 1.265972e-197
#> 55      Quit     Right        0  451.85573 0.00000000 6.811409e-198
#>           p_over p_adjusted_under p_adjusted_over anomaly
#> 1  5.286156e-201     1.000000e+00   2.907386e-199    over
#> 2  4.347582e-173     1.000000e+00   1.195585e-171    over
#> 3  1.277517e-167     1.000000e+00   2.342115e-166    over
#> 4  3.355139e-162     1.000000e+00   4.613316e-161    over
#> 5  1.376414e-102     1.000000e+00   1.514055e-101    over
#> 6   2.812391e-73     1.000000e+00    2.578025e-72    over
#> 7   6.496670e-73     1.000000e+00    5.104526e-72    over
#> 8   2.332403e-66     1.000000e+00    1.603527e-65    over
#> 9   3.764120e-48     1.000000e+00    2.300295e-47    over
#> 10  2.573771e-43     1.000000e+00    1.415574e-42    over
#> 11  3.881325e-43     1.000000e+00    1.940663e-42    over
#> 12  1.117161e-35     1.000000e+00    5.120319e-35    over
#> 13  2.137473e-35     1.000000e+00    9.043154e-35    over
#> 14  2.323044e-35     1.000000e+00    9.126244e-35    over
#> 15  9.805218e-34     1.000000e+00    3.595247e-33    over
#> 16  2.020068e-33     1.000000e+00    6.943985e-33    over
#> 17  1.984384e-31     1.000000e+00    6.420065e-31    over
#> 18  7.433045e-24     1.000000e+00    2.271208e-23    over
#> 19  4.472988e-15     1.000000e+00    1.294812e-14    over
#> 20  1.929780e-14     1.000000e+00    5.306896e-14    over
#> 21  4.961011e-14     1.000000e+00    1.299312e-13    over
#> 22  1.862603e-13     1.000000e+00    4.454050e-13    over
#> 23  1.783391e-13     1.000000e+00    4.454050e-13    over
#> 24  1.257547e-12     1.000000e+00    2.881879e-12    over
#> 25  2.094170e-12     1.000000e+00    4.607175e-12    over
#> 26  2.781620e-03     1.000000e+00    5.884196e-03    over
#> 27  3.553903e-03     1.000000e+00    7.239431e-03    over
#> 28  5.535041e-03     1.000000e+00    1.087240e-02    over
#> 29  5.607494e-01     8.947697e-01    1.000000e+00  normal
#> 30  1.000000e+00     6.786550e-29    1.000000e+00   under
#> 31  1.000000e+00     4.104728e-45    1.000000e+00   under
#> 32  1.000000e+00     5.092874e-17    1.000000e+00   under
#> 33  9.999983e-01     3.946669e-06    1.000000e+00   under
#> 34  1.000000e+00     3.636563e-31    1.000000e+00   under
#> 35  9.999972e-01     6.054387e-06    1.000000e+00   under
#> 36  1.000000e+00     1.549169e-31    1.000000e+00   under
#> 37  1.000000e+00     1.182334e-43    1.000000e+00   under
#> 38  1.000000e+00     6.533181e-44    1.000000e+00   under
#> 39  1.000000e+00     1.335685e-37    1.000000e+00   under
#> 40  9.999983e-01     3.946669e-06    1.000000e+00   under
#> 41  9.999985e-01     3.852186e-06    1.000000e+00   under
#> 42  1.000000e+00     2.900162e-30    1.000000e+00   under
#> 43  1.000000e+00     1.988988e-30    1.000000e+00   under
#> 44  1.000000e+00     3.952975e-19    1.000000e+00   under
#> 45  1.000000e+00     5.095164e-22    1.000000e+00   under
#> 46  1.000000e+00     8.834406e-55    1.000000e+00   under
#> 47  1.000000e+00     5.372755e-55    1.000000e+00   under
#> 48  1.000000e+00     1.430053e-21    1.000000e+00   under
#> 49  9.998339e-01     3.514254e-04    1.000000e+00   under
#> 50  1.000000e+00    3.018417e-159    1.000000e+00   under
#> 51  1.000000e+00    5.850050e-160    1.000000e+00   under
#> 52  1.000000e+00    7.995539e-171    1.000000e+00   under
#> 53  1.000000e+00    5.617515e-171    1.000000e+00   under
#> 54  1.000000e+00    3.481424e-196    1.000000e+00   under
#> 55  1.000000e+00    3.481424e-196    1.000000e+00   under
```

The strongest over-represented pairs are `Quit`, `SkipOffer` and
`Reassure`, each pair about seven times more frequent than expected: the
tutor’s offer to skip and its reassurance belong to the steps a child
leaves. `Hint` occurs with `Wrong` 1.8 times more often than expected.
`Quit` never occurs with `Right` or `Praise`, against an expected count
of about 451 each, so a step ends either way and never both.

## Importance of the states

Centrality measures rank the states by their position in the hypergraph.
The clique eigenvector centrality is the eigenvector centrality of the
weighted pairwise network of the hypergraph (Benson 2019). The PageRank
of a state is its share of time in a random walk that moves from a state
to a step that holds it and from the step to one of its states (Chitra
and Raphael 2019).

``` r

state_centrality <- hg_centrality(steps, type = c("clique", "pagerank"),
                                  sort_by = "pagerank")
state_centrality
#>         node     clique   pagerank
#> 1    Attempt 0.54898399 0.21724500
#> 2      Right 0.53947234 0.19919772
#> 3     Praise 0.53924080 0.19903069
#> 4      Wrong 0.23244468 0.08930735
#> 5       Hint 0.17792289 0.06956601
#> 6   Question 0.14391845 0.06157308
#> 7      Order 0.08607495 0.04353033
#> 8   Reassure 0.03075624 0.03352105
#> 9  SkipOffer 0.02846284 0.03282664
#> 10      Quit 0.02490842 0.03168365
#> 11  Disprove 0.02491039 0.02251847
```

``` r

cograph::plot_centrality(state_centrality)
```

![](hypergraph-membership_files/figure-html/centrality-plot-1.png)

`Attempt`, `Right` and `Praise` share the top of both rankings, since
nearly every step holds them. Among the tutor’s responses to a wrong
answer `Hint` ranks first, then `Question` and `Order`.

The degree assortativity measures whether states of high degree share
steps with states of high degree (Chodrow 2020). Its value lies between
-1 and 1.

``` r

step_assortativity <- hg_assortativity(steps)
step_assortativity
#>      type scale assortativity n_edges
#> 1 uniform  rank     0.2233673    7350
```

The positive value shows that the frequent states tend to occur in the
same steps, as `Attempt`, `Right` and `Praise` do.

## Repetition beyond chance

A whole hypergraph can be compared with random hypergraphs of the same
margins. The swap null keeps the number of steps that hold each state
and the number of states in each step, and exchanges states between
steps by checkerboard swaps (Gotelli 2000). The mean Jaccard similarity
of pairs of steps measures how much their sets of states overlap, and
the number of repeated hyperedges counts the steps whose set already
occurred in an earlier step. The test is run with 19 draws of the null,
which keeps the example short; an analysis would use several hundred.

``` r

step_null <- hg_null_test(steps, statistic = c("avg_jaccard",
                                               "repeated_edges"),
                          n = 19, seed = 2026)
step_null
#>        statistic     observed    null_mean      null_lo      null_hi         z
#> 1    avg_jaccard    0.7517189    0.7069171    0.7065669    0.7072879 243.31528
#> 2 repeated_edges 7313.0000000 7156.3684211 7145.1500000 7167.2000000  24.82741
#>   p_value  n method
#> 1    0.05 19   swap
#> 2    0.05 19   swap
```

Both statistics lie above every draw of the null. The steps repeat a few
compositions far more often than random steps with the same states and
sizes would.

## The backbone of the steps

Many steps hold the states of another step and a few more. The backbone
of a hypergraph is a set of its hyperedges from which the remaining
hyperedges are described with few bits (Kirkley et al. 2026). A
hyperedge of the backbone is described on its own, by its size and its
nodes. Each remaining hyperedge is described from one hyperedge of the
backbone that shares nodes with it, by the nodes that the two share and
the nodes that they do not share. This description is short when the two
hyperedges share most of their nodes and the hyperedge of the backbone
holds few of the nodes of the hypergraph. The backbone that is kept
gives the shortest total description found by a greedy search, which is
not always the shortest one that exists, and the method sets no
threshold.

The description length is computed on the distinct sets of states. The
summary gives the number of distinct sets, the number of sets in the
backbone, the length of the description with the backbone and the length
when every set is described on its own. Both lengths are in bits. The
compression is the first length divided by the second.

``` r

step_backbone <- hg_backbone(steps)
backbone_summary <- hg_get(step_backbone, what = "summary")
backbone_summary
#>   n_hyperedges n_backbone   length baseline compression
#> 1           37          8 317.3176 401.8822   0.7895787
```

The table of roles has one row for each distinct set, named after the
first step with that set. A set of the backbone is a parent. Every other
set is a child, and the table gives the set it is described from, the
number of states that the two share and the bits that this saves.

``` r

backbone_roles <- hg_get(step_backbone, what = "roles", top = 5)
backbone_roles
#>   hyperedge size weight   role    parent overlap      bits    saved
#> 1   1-01-01    3      1  child 117-10-05       3  6.392317 3.781360
#> 2   1-01-02    6      1  child  85-04-03       6  8.199672 3.459432
#> 3   1-02-02    8      1  child 101-04-05       7  7.614710 2.558967
#> 4   1-02-04    6      1 parent      <NA>      NA 11.659104 0.000000
#> 5   1-07-03    7      1  child 128-08-04       6  7.714246 3.459432
```

The first row is the step without a wrong answer (`Attempt`, `Praise`,
`Right`). It is described from a set that holds its three states and
`Wrong`. The figure plots the sets of the backbone, each in its own
panel.

``` r

plot(step_backbone, dismantled = TRUE, ncol = 4)
```

![](hypergraph-membership_files/figure-html/backbone-plot-1.png)

The backbone holds large sets, because a small set takes few bits when
it is described from a larger set that contains it. The number of steps
with each set plays no part in this description. With
`edge_weights = "count"` each distinct set is weighted by the number of
steps that hold it, and the weight of a set is described together with
its states. A large weight takes more bits in a child than in a parent,
so a set that occurs often stays in the backbone. The argument `gamma`
sets the size of this difference, and smaller values keep more of the
frequent sets.

``` r

weighted_backbone <- hg_backbone(steps, edge_weights = "count")
weighted_roles <- hg_get(weighted_backbone, what = "roles",
                         sort_by = "weight", top = 8)
weighted_roles
#>   hyperedge size weight   role  parent overlap     bits    saved
#> 1   1-01-01    3   5230 parent    <NA>      NA 46.79279 0.000000
#> 2   1-02-04    6    549 parent    <NA>      NA 22.70073 0.000000
#> 3  10-05-02    5    483 parent    <NA>      NA 22.34010 0.000000
#> 4   1-01-02    6    294 parent    <NA>      NA 21.30738 0.000000
#> 5 102-02-02    5    153 parent    <NA>      NA 20.53694 0.000000
#> 6   1-02-02    8    114 parent    <NA>      NA 18.83842 0.000000
#> 7  10-01-01    6    108 parent    <NA>      NA 20.29106 0.000000
#> 8   1-07-03    7     99  child 1-02-02       7 16.73639 3.020062
```

The seven most frequent sets are parents in the weighted backbone. The
eighth is described from a set that holds its seven states and one more.

## Comparing groups of children

The simulator assigned the `vocabulary` label partly from each child’s
fraction of steps without a wrong answer. The comparison illustrates how
to recover a built-in association. It cannot establish that vocabulary
predicts performance in real children. The comparison computes the
degree, clique and PageRank centrality of each state in the steps of
each group. It tests the difference by permuting the groups across
children, since the steps of one child are not independent. The
intervals are percentile intervals of a bootstrap that resamples
children, and the p-values are adjusted with the method of Benjamini and
Hochberg (1995).

``` r

by_vocabulary <- hg_compare(steps, group = "vocabulary", cluster = "child",
                            n_perm = 99, n_boot = 99, seed = 2026)
vocabulary_differences <- hg_get(by_vocabulary, significant = TRUE,
                                 sort_by = "abs_diff", top = 10)
vocabulary_differences
#>        node measure      high       low        diff       lower        upper
#> 1     Wrong  degree 0.2287840 0.3725812 -0.14379717 -0.17776135 -0.108193109
#> 2      Hint  degree 0.1592653 0.2882912 -0.12902596 -0.16813009 -0.091077018
#> 3     Wrong  clique 0.1882348 0.2861347 -0.09789986 -0.11823115 -0.074159942
#> 4      Hint  clique 0.1352404 0.2308585 -0.09561809 -0.11966470 -0.069681469
#> 5  Question  degree 0.1406650 0.2171204 -0.07645541 -0.10379760 -0.043115779
#> 6  Question  clique 0.1179271 0.1764316 -0.05850453 -0.07874502 -0.033417877
#> 7    Praise  clique 0.5530704 0.5171732  0.03589711  0.02607443  0.045466897
#> 8     Right  clique 0.5532254 0.5175141  0.03571129  0.02589945  0.045363448
#> 9     Order  degree 0.0916066 0.1239751 -0.03236847 -0.05307170 -0.007548212
#> 10  Attempt  clique 0.5592224 0.5327015  0.02652086  0.01935357  0.032053589
#>    p_value      p_adj significant higher
#> 1     0.01 0.01434783        TRUE    low
#> 2     0.01 0.01434783        TRUE    low
#> 3     0.01 0.01434783        TRUE    low
#> 4     0.01 0.01434783        TRUE    low
#> 5     0.01 0.01434783        TRUE    low
#> 6     0.01 0.01434783        TRUE    low
#> 7     0.01 0.01434783        TRUE   high
#> 8     0.01 0.01434783        TRUE   high
#> 9     0.02 0.02750000        TRUE    low
#> 10    0.01 0.01434783        TRUE   high
```

``` r

plot(by_vocabulary)
```

![](hypergraph-membership_files/figure-html/compare-plot-1.png)

In the simulated low group `Hint`, `Wrong` and `Question` occur more
often, and `Right` and `Praise` less often. The degree of `Hint` is the
share of a group’s steps that hold a hint, 16% for the high group
against 29% for the low group.

The frequent steps of each group show the same difference in the sets
themselves. With `group`, the sets are counted within each value of
`vocabulary`, and a bar above a column of the incidence view is the
share of the group’s steps with that set.

``` r

group_sets <- hypergraph(tutor_events, type = "membership", node = "event",
                         hyperedge = "step", group = "vocabulary", top = 5)
group_sets
#> Hypergraph: 7 nodes, 10 hyperedges (sizes 3: 2, 5: 4, 6: 4)
#> Source: sets of event per step, counted within each vocabulary (top 5 per group)
#>                                                  hyperedge size
#>   high: Attempt + Hint + Praise + Question + Right + Wrong    6
#>              high: Attempt + Hint + Praise + Right + Wrong    5
#>  high: Attempt + Order + Praise + Question + Right + Wrong    6
#>             high: Attempt + Order + Praise + Right + Wrong    5
#>                             high: Attempt + Praise + Right    3
#>    low: Attempt + Hint + Praise + Question + Right + Wrong    6
#>               low: Attempt + Hint + Praise + Right + Wrong    5
#>   low: Attempt + Order + Praise + Question + Right + Wrong    6
#>              low: Attempt + Order + Praise + Right + Wrong    5
#>                              low: Attempt + Praise + Right    3
#>                                         members
#>   Attempt, Hint, Praise, Question, Right, Wrong
#>             Attempt, Hint, Praise, Right, Wrong
#>  Attempt, Order, Praise, Question, Right, Wrong
#>            Attempt, Order, Praise, Right, Wrong
#>                          Attempt, Praise, Right
#>   Attempt, Hint, Praise, Question, Right, Wrong
#>             Attempt, Hint, Praise, Right, Wrong
#>  Attempt, Order, Praise, Question, Right, Wrong
#>            Attempt, Order, Praise, Right, Wrong
#>                          Attempt, Praise, Right
```

``` r

plot(group_sets, type = "incidence", color_by = "group",
     legend_title = "Vocabulary")
```

![](hypergraph-membership_files/figure-html/group-incidence-1.png)

The five sets of each group are nested. All of them hold `Attempt`,
`Praise` and `Right`, four of them add `Wrong`, and the rest differ by
`Hint`, `Order` or `Question`. The fan layout plots this nesting. The
states held by every set form the base row, and each row above holds
states of fewer sets. A state points to the side of the sets that hold
it, so that each set opens upwards from the base (Sugiyama et al. 1981).
The outline of the most frequent set is solid, and the rarer sets are
dashed, then dotted.

``` r

plot(group_sets, group = "high", layout = "fan", linetype_by = "count")
```

![](hypergraph-membership_files/figure-html/group-high-1.png)

``` r

plot(group_sets, group = "low", layout = "fan", linetype_by = "count")
```

![](hypergraph-membership_files/figure-html/group-low-1.png)

## Communities of states

A community is a set of nodes that share more hyperedges with each other
than with the other nodes. Iteratively reweighted modularity
maximization finds communities from the hyperedges themselves (Kumar et
al. 2020). It gives more weight to a hyperedge whose nodes fall in one
community and less to a hyperedge split between communities, and repeats
until the weights settle. The result is the medoid partition of ten
runs. This section uses the optional `igraph` package.

``` r

state_communities <- hg_communities(steps, type = "irmm", n_runs = 10)
state_communities
#> Hypergraph IRMM communities: 11 nodes, 2 communities
#>   (the medoid of 10 runs, run 1, seed 1)
#>       node community
#>    Attempt         1
#>   Disprove         2
#>       Hint         2
#>      Order         2
#>     Praise         1
#>   Question         2
#>       Quit         2
#>   Reassure         2
#>      Right         1
#>  SkipOffer         2
#> ... 1 more row
```

The 11 states form 2 communities. One holds `Attempt`, `Praise`,
`Right`, the states of a step without a wrong answer. The other holds
the wrong answer and the states that follow it. Infomap on the pairwise
network (Rosvall and Bergstrom 2008) finds 1 community for the same
states, because almost every pair of states shares a step.

The figure plots the eight most frequent sets of states as regions and
marks each state by its community. The sets come from the table of
frequent steps, with each set split back into its states.

``` r

frequent_sets <- hypergraph(frequent_steps, type = "membership",
                            node = "set", hyperedge = "hyperedge",
                            separator = " + ")
```

``` r

plot(frequent_sets, node_groups = state_communities)
```

![](hypergraph-membership_files/figure-html/communities-plot-1.png)

The smallest region holds the first community alone. Every other region
holds states of both communities. The two regions with `Quit` hold
`Attempt` without `Right` and `Praise`.

## The pairwise network

The pairwise network connects two states when a step holds both,
weighted by the number of such steps. A step with six states adds
fifteen edges, and the network keeps no record of which pairs came from
the same step.

``` r

state_network <- pairwise_network(steps)
state_network
#> Pairwise network of a hypergraph: 11 nodes, 53 edges (undirected)
#> Weights: 21 to 7,016
#> Strongest edges (10 of 53):
#>     from     to weight
#>  Attempt  Right   7016
#>  Attempt Praise   7011
#>   Praise  Right   7011
#>  Attempt  Wrong   2120
#>    Right  Wrong   1786
#>   Praise  Wrong   1781
#>  Attempt   Hint   1564
#>     Hint  Wrong   1564
#>     Hint  Right   1295
#>     Hint Praise   1290
#> hg_get() lists every edge; hg_get(what = "nodes") the nodes.
```

The plot places the states on an oval, ordered so that states that share
many steps sit next to each other. The width of an edge grows with the
number of steps the pair shares.

``` r

plot(state_network)
```

![](hypergraph-membership_files/figure-html/pairwise-plot-1.png)

The heatmap plots the same weights as a matrix, one cell for each pair
of states.

``` r

cograph::plot_heatmap(state_network)
```

![](hypergraph-membership_files/figure-html/pairwise-heatmap-1.png)

In the network `Hint` is connected to both `Right` and `Quit`, and the
1,295 steps that hold `Hint` and `Right` are most of the 1,564 steps
with a hint. The network does not show what else those steps hold. The
frequent sets show what else those steps hold. A hint and a right answer
co-occur with or without a question, and the sets that hold `Quit` also
hold `SkipOffer` and `Reassure`.

## The simplicial complex of the states

A hypergraph can be read as a simplicial complex by closing it under
subsets. Each distinct set of states held by a step becomes a simplex,
and so does every subset of it (Battiston et al. 2020). The complex then
holds a group of states only when some step held them all. A complex
built from the pairwise network would hold every group whose pairs all
share steps, whether or not a step held the whole group. The f-vector
counts the simplices of each dimension, a simplex of dimension k holding
k + 1 states, and the Betti numbers count the connected components
(dimension 0) and the holes of each higher dimension.

``` r

state_complex <- simplicial(steps)
state_complex
#> Simplicial closure of a hypergraph (min_count = 1)
#>   11 nodes, 1183 simplices, dimension 8; f-vector
#>     (11, 53, 148, 264, 311, 241, 118, 33, 4); Betti (1, 0, 0, 0, 0, 0, 0, 0, 0)
#>  simplex dimension size   members
#>        1         0    1   Attempt
#>        2         0    1 SkipOffer
#>        3         0    1     Wrong
#>        4         0    1  Disprove
#>        5         0    1      Hint
#>        6         0    1     Order
#>        7         0    1    Praise
#>        8         0    1  Question
#>        9         0    1      Quit
#>       10         0    1  Reassure
#> ... 1173 more rows
```

The 7,350 steps hold 37 distinct sets of states, and their closure has
1,183 simplices up to dimension 8. It is one component with no holes.
`Attempt` belongs to every step, and a complex in which one state
belongs to every maximal set has no holes.

The four panels plot the f-vector, the Betti numbers, the simplicial
degree of each state, which is the number of simplices of dimension one
or more that hold it, and that degree split by dimension. The simplicial
degree is a higher-order centrality: a state counts once for every group
of states it belongs to, where the degree of the pairwise network counts
its partners only (Serrano and Gómez 2020).

``` r

if (requireNamespace("gridExtra", quietly = TRUE)) {
  plot(state_complex, type = "summary")
} else {
  complex_panels <- plot(state_complex, type = "summary", combined = FALSE)
  invisible(lapply(complex_panels, print))
}
```

![](hypergraph-membership_files/figure-html/simplicial-plot-1.png)

The complex has four maximal simplices, each of nine states, and each is
held by between one and five steps. Most of the simplices are faces of
these four rare steps, so the simplicial degree of the complex mostly
reflects which states those steps hold. Keeping only the sets of states
held by at least 20 steps removes them.

``` r

frequent_complex <- simplicial(steps, min_count = 20)
frequent_complex
#> Simplicial closure of a hypergraph (min_count = 20)
#>   11 nodes, 527 simplices, dimension 7; f-vector
#>     (11, 48, 111, 151, 125, 62, 17, 2); Betti (1, 0, 0, 0, 0, 0, 0, 0)
#>  simplex dimension size   members
#>        1         0    1   Attempt
#>        2         0    1 SkipOffer
#>        3         0    1     Wrong
#>        4         0    1  Disprove
#>        5         0    1      Hint
#>        6         0    1     Order
#>        7         0    1    Praise
#>        8         0    1  Question
#>        9         0    1      Quit
#>       10         0    1  Reassure
#> ... 517 more rows
```

``` r

state_degree <- hg_degree(frequent_complex)
state_degree
#>         node d0 d1 d2 d3 d4 d5 d6 d7 total
#> 1    Attempt  1 10 38 73 78 47 15  2   263
#> 2       Hint  1 10 38 73 78 47 15  2   263
#> 3   Question  1 10 38 73 78 47 15  2   263
#> 4      Wrong  1 10 38 73 78 47 15  2   263
#> 5       Quit  1  8 27 50 55 36 13  2   191
#> 6   Reassure  1  8 27 50 55 36 13  2   191
#> 7  SkipOffer  1  8 27 50 55 36 13  2   191
#> 8   Disprove  1  9 30 51 49 27  8  1   175
#> 9      Order  1  9 30 51 49 27  8  1   175
#> 10    Praise  1  7 20 30 25 11  2  0    95
#> 11     Right  1  7 20 30 25 11  2  0    95
```

`Attempt`, `Hint`, `Question` and `Wrong` have the highest simplicial
degree, and `Right` and `Praise` the lowest, although they lead the
eigenvector and PageRank rankings. The 5,230 steps without a wrong
answer all hold the same three states, which make one simplex however
often they occur. A wrong answer, a hint and a question occur in many
different sets of states, the sets of the steps that go wrong.

## Persistence across counts

The cut-off of 20 steps is one choice among many. Persistent homology
follows the complex over every cut-off, from the set held by the most
steps down to the sets held by one step. It records the count at which
each component or hole appears (its birth) and the count at which it
disappears (its death). A component disappears when it merges into
another, and a hole when it is filled (Edelsbrunner et al. 2002;
Zomorodian and Carlsson 2005). In this view, the counts of the sets form
a filtration of the complex (Petri et al. 2013). The barcode shows the
range of counts over which each feature survives. Counts decrease from
left to right on a logarithmic scale.

``` r

state_homology <- hg_homology(state_complex)
state_homology
#> Persistent homology: 9 features in dimension 0
#>  dimension birth death persistence
#>          0  5230     0        5230
#>          0  5230   108        5122
#>          0  5230   114        5116
#>          0  5230   114        5116
#>          0  5230   114        5116
#>          0  5230   294        4936
#>          0  5230   549        4681
#>          0  5230   549        4681
#>          0  5230   549        4681
```

``` r

plot(state_homology)
```

![](hypergraph-membership_files/figure-html/homology-plot-1.png)

Every feature is a component. At 5,230 steps the complex holds
`Attempt`, `Right` and `Praise` together, and every other state is a
component of its own. The other states join as the count falls: `Hint`,
`Question` and `Wrong` at 549 steps, `Order` at 294, `Quit`, `Reassure`
and `SkipOffer` at 114, and `Disprove` at 108. An arrow marks the
component that survives to the last count. No hole appears at any count,
since `Attempt` belongs to every set at every choice of `min_count`.

## Other constructions

The steps are groups recorded in the data. The same event log gives
other hypergraphs when the set of states that belong together is defined
in another way. The measures, tests and plots of the earlier sections
take these hypergraphs as well.

A window hypergraph reads the events of each session as a sequence and
binds the distinct states of every window of consecutive events
(Siebert-Evenstone et al. 2017; Ding et al. 2020). The window moves one
event at a time, and identical sets are collapsed into one hyperedge
whose weight is the number of windows that held it. A window can cross
the boundary between two steps of a session, so its hyperedges record
closeness in the sequence. With `min_weight` the hypergraph keeps the
sets held by at least that many windows.

``` r

frequent_windows <- hypergraph(tutor_events, type = "window",
                               action = "event", actor = "child",
                               session = "session", time = "order",
                               window = 3, min_weight = 1000)
frequent_windows
#> Hypergraph: 11 nodes, 5 hyperedges (sizes 3: 5)
#> Source: windowed sequences, window = 3, step = 1
#>   (36535 windows from 1769 sequences)
#>  hyperedge size                  members weight
#>         h1    3     Attempt, Hint, Wrong   3254
#>         h2    3    Attempt, Order, Wrong   1235
#>         h3    3   Attempt, Praise, Right  20026
#>         h4    3   Attempt, Praise, Wrong   1562
#>         h5    3 Attempt, Question, Wrong   2517
```

A window of three events holds at most three states, so these hyperedges
are smaller than those of the steps. The figure plots the sets held by
at least 1,000 windows. Every one holds `Attempt`, and the states that
belong to no frequent set are plotted apart.

``` r

plot(frequent_windows)
```

![](hypergraph-membership_files/figure-html/window-plot-1.png)

A network can also be turned into a hypergraph. Each clique of the
network, a set of nodes whose every pair is connected, becomes a
hyperedge (Burgio et al. 2020). With `threshold` the pairwise network of
the steps keeps the pairs of states that share at least that many steps,
and `include_pairwise = FALSE` keeps the cliques of three nodes or more.

``` r

state_cliques <- hypergraph(state_network, type = "cliques",
                            threshold = 1500, max_size = 6,
                            include_pairwise = FALSE)
state_cliques
#> Hypergraph: 11 nodes, 6 hyperedges (sizes 3: 5, 4: 1)
#> Source: network cliques (p = 1.00, include_pairwise = FALSE, max_size = 6)
#>  hyperedge size                       members
#>         h1    3         Attempt, Right, Wrong
#>         h2    3          Attempt, Hint, Wrong
#>         h3    3        Attempt, Praise, Right
#>         h4    4 Attempt, Praise, Right, Wrong
#>         h5    3          Praise, Right, Wrong
#>         h6    3        Attempt, Praise, Wrong
```

A clique holds a set of states whose pairs co-occur, and a step holds a
set of states that occurred together. The two can differ, because three
states can share steps in pairs without ever occurring in one step.

Records with a start and an end give a temporal hypergraph, whose
hyperedges are active for a time, and a corpus gives a hypergraph of
documents and words. The articles on the [package
website](https://pak.dynasite.org/hypergraphs/) cover these
constructions, memory networks estimated from sequences, and simplicial
complexes.

## References

Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M.,
Patania, A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
interactions: Structure and dynamics. *Physics Reports*, 874, 1–92.

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
rate: a practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society B*, 57(1), 289–300.

Benson, A. R. (2019). Three hypergraph eigenvector centralities. *SIAM
Journal on Mathematics of Data Science*, 1(2), 293–312.

Burgio, G., Matamalas, J. T., Gómez, S., & Arenas, A. (2020). Evolution
of cooperation in the presence of higher-order interactions: From
networks to hypergraphs. *Entropy*, 22(7), 744.

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *Proceedings of the 36th International
Conference on Machine Learning*, PMLR 97, 1172–1181.

Chodrow, P. S. (2020). Configuration models of random hypergraphs.
*Journal of Complex Networks*, 8(3), cnaa018.

Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
Hypergraph attention networks for inductive text classification.
*Proceedings of EMNLP 2020*, 4927–4936.

Edelsbrunner, H., Letscher, D., & Zomorodian, A. (2002). Topological
persistence and simplification. *Discrete & Computational Geometry*,
28(4), 511–533.

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606–2621.

Kirkley, A., Felippe, H., Malizia, F., & Battiston, F. (2026).
Hypergraph backboning. *arXiv*, 2606.00893.

Kumar, T., Vaidyanathan, S., Ananthapadmanabhan, H., Parthasarathy, S.,
& Ravindran, B. (2020). Hypergraph clustering by iteratively reweighted
modularity maximization. *Applied Network Science*, 5, 52.

LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
& Schweitzer, F. (2020). HYPA: Efficient detection of path anomalies in
time series data on networks. *Proceedings of the SIAM International
Conference on Data Mining*, 460–468.

Petri, G., Scolamiero, M., Donato, I., & Vaccarino, F. (2013).
Topological strata of weighted complex networks. *PLoS ONE*, 8(6),
e66506.

Rosvall, M., & Bergstrom, C. T. (2008). Maps of random walks on complex
networks reveal community structure. *Proceedings of the National
Academy of Sciences*, 105(4), 1118–1123.

Serrano, D. H., & Gómez, D. S. (2020). Centrality measures in simplicial
complexes: Applications of topological data analysis to network science.
*Applied Mathematics and Computation*, 382, 125331.

Siebert-Evenstone, A. L., Arastoopour Irgens, G., Collier, W., Swiecki,
Z., Ruis, A. R., & Williamson Shaffer, D. (2017). In search of
conversational grain size: Modelling semantic structure using moving
stanza windows. *Journal of Learning Analytics*, 4(3), 123–139.

Sugiyama, K., Tagawa, S., & Toda, M. (1981). Methods for visual
understanding of hierarchical system structures. *IEEE Transactions on
Systems, Man, and Cybernetics*, 11(2), 109–125.

Zomorodian, A., & Carlsson, G. (2005). Computing persistent homology.
*Discrete & Computational Geometry*, 33(2), 249–274.
