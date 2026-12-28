# Hypergraphs

Hypergraphs extend ordinary networks by allowing edges to connect more
than two nodes. These edges, called hyperedges, can represent
interactions or associations involving an entire group. Hyperedges can
differ in size, allowing pairs and larger groups to be represented
within the same hypergraph.

For example, consider a scientific article written by three researchers.
A coauthorship network represents the article by connecting each pair of
authors, producing three edges. A hypergraph represents the article by
one hyperedge containing all three authors. An article with four authors
forms a hyperedge containing four nodes. Each hyperedge therefore
identifies the complete authorship group associated with an article.

This tutorial uses an event log from an AI tutoring system. Event types
are nodes, and each trial forms a hyperedge containing the distinct
event types recorded within it. The analysis examines which events occur
together within trials, how frequently they participate, and how they
form communities. The examples introduce hypergraph construction,
structural measures, centrality, clustering, and comparison with
randomized hypergraphs using the `hypergraphs` R package.

## Data

The examples use `tutoring_events`, an event log containing 13,309
problem steps completed or discontinued by learners working with an AI
tutor. Each row records one event. A step begins with a task and can
include an initial answer, tutor feedback, and further attempts. The
events `Completed` and `Stopped` identify the recorded outcomes. A trial
is the portion of a step between successive answers, so a trial in which
the learner gives up holds no attempt. The supplied `trial` identifier
defines its boundaries.

``` r

library(hypergraphs)
head(tutoring_events, 12)
#>    step   trial position     event   outcome
#> 1     1 00001.1        1     Begin completed
#> 2     1 00001.1        2      Task completed
#> 3     1 00001.1        3   Attempt completed
#> 4     1 00001.1        4   Correct completed
#> 5     1 00001.1        5 Completed completed
#> 6     2 00002.1        1      Task   stopped
#> 7     2 00002.1        2   Attempt   stopped
#> 8     2 00002.1        3 Incorrect   stopped
#> 9     2 00002.2        4  Question   stopped
#> 10    2 00002.2        5  Guidance   stopped
#> 11    2 00002.2        6  Question   stopped
#> 12    2 00002.2        7 Reattempt   stopped
```

There are 20,626 trials and 15 event types. The event types, rather than
individual event occurrences, will be the nodes of the hypergraph.

## Hypergraphs from observed groups

The observational unit is specified first. Here, each trial is an
observed group, and its distinct event types form a hyperedge. In
[`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md),
`action = "event"` identifies the event-type column and
`session = "trial"` identifies the grouping column. The resulting object
retains one hyperedge per trial, including trials with identical
membership. This representation records which event types occurred
together; it does not retain their order or repeated occurrences within
a trial.

``` r

trial_hg <- hypergraph(tutoring_events, action = "event", session = "trial")
trial_hg
#> Hypergraph: 15 nodes, 20626 hyperedges
#>   (sizes 2: 52, 3: 5734, 4: 11219, 5: 3551, 6: 70)
#> Source: group membership (node = event, hyperedge = trial)
#>  hyperedge size                                  members
#>    00001.1    5 Attempt, Begin, Completed, Correct, Task
#>    00002.1    3                 Attempt, Incorrect, Task
#>    00002.2    4 Guidance, Incorrect, Question, Reattempt
#>    00002.3    3           Incorrect, Question, Reattempt
#>    00002.4    4 Guidance, Incorrect, Question, Reattempt
#>    00002.5    3                 Comfort, GiveUp, Stopped
#>    00003.1    4        Attempt, Completed, Correct, Task
#>    00004.1    3                 Attempt, Incorrect, Task
#>    00004.2    2                     Incorrect, Reattempt
#>    00004.3    4 Guidance, Incorrect, Question, Reattempt
#> ... 20616 more rows
```

The most common hyperedge size is 4 distinct event types, and the
largest is 6. The 20,626 trials contain 56 distinct member sets. The
argument `top` controls how many sets are kept; a whole number, such as
`top = 4`, selects that many most frequent sets. A fraction, such as
`top = 0.95`, selects the most frequent sets whose cumulative counts
cover at least 95% of trials. The set that crosses the threshold is
included in full, so coverage can exceed the requested share. The value
`top = Inf` retains every set. The object `trial_hg` retains every trial
for the subsequent analyses.

``` r

trial_preview <- hypergraph(tutoring_events, action = "event",
                            session = "trial", top = 0.95)
plot(trial_preview) +
  ggplot2::guides(size = ggplot2::guide_legend(nrow = 2))
```

![The most frequent event sets covering at least 95 percent of trials,
with shared events appearing in overlapping
regions](hypergraphs_files/figure-html/trials-plot-1.png)

The 16 retained sets account for 95.17% of trials. Each enclosed region
contains the event types in one set, and overlapping regions indicate
shared event types. Color indicates set frequency, and node size
summarizes event participation.

A minimum support threshold selects sets by their individual
frequencies. Here, support is the proportion of trials with exactly the
same event set. With `min_share = 0.01`, a set is retained when it
accounts for at least 1% of trials.

``` r

common_trials <- hypergraph(tutoring_events, action = "event",
                            session = "trial", min_share = 0.01)
common_trials
#> Hypergraph: 13 nodes, 14 hyperedges (sizes 3: 4, 4: 7, 5: 3)
#> Source: sets of event per trial, counted over all of them
#>   (sets of at least 1% per group)
#>                                              hyperedge size
#>           Attempt + Begin + Completed + Correct + Task    5
#>                     Attempt + Begin + Incorrect + Task    4
#>                   Attempt + Completed + Correct + Task    4
#>                             Attempt + Incorrect + Task    3
#>                             Comfort + GiveUp + Stopped    3
#>  Completed + Correct + Guidance + Question + Reattempt    5
#>             Completed + Correct + Guidance + Reattempt    4
#>     Completed + Correct + Order + Question + Reattempt    5
#>                Completed + Correct + Order + Reattempt    4
#>             Completed + Correct + Question + Reattempt    4
#>                                            members
#>           Attempt, Begin, Completed, Correct, Task
#>                    Attempt, Begin, Incorrect, Task
#>                  Attempt, Completed, Correct, Task
#>                           Attempt, Incorrect, Task
#>                           Comfort, GiveUp, Stopped
#>  Completed, Correct, Guidance, Question, Reattempt
#>            Completed, Correct, Guidance, Reattempt
#>     Completed, Correct, Order, Question, Reattempt
#>               Completed, Correct, Order, Reattempt
#>            Completed, Correct, Question, Reattempt
#> ... 4 more rows
```

``` r

plot(common_trials)
```

![](hypergraphs_files/figure-html/common-trials-plot-1.png)

The 14 retained sets account for 93% of trials. The set containing
`Comfort`, `GiveUp`, and `Stopped` describes a recorded termination
pattern. Its position in the figure summarizes shared membership;
distances between plotted regions are not estimates of differences in
learning outcomes.

[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the node table. In this trial-level representation, the degree
of an event type is the number of trials containing it.

``` r

trial_nodes <- hg_get(trial_hg, what = "nodes", sort_by = "degree")
trial_nodes
#>         node degree
#> 1       Task  13700
#> 2    Attempt  13309
#> 3    Correct  12725
#> 4  Completed  12637
#> 5  Incorrect   7317
#> 6  Reattempt   6645
#> 7   Question   3482
#> 8   Guidance   3353
#> 9      Begin   3148
#> 10     Order   1324
#> 11    GiveUp    728
#> 12   Stopped    672
#> 13   Comfort    666
#> 14    Refute    333
#> 15   Reflect    318
```

## Frequent sets

An alternative summary retains a fixed number of frequent event sets.
The following call selects the eight sets with the largest counts. This
changes the unit represented by a hyperedge from an individual trial to
a distinct event set, with its frequency stored as an attribute.

``` r

trial_sets <- hypergraph(tutoring_events, action = "event",
                         session = "trial", top = 8)
trial_set_table <- hg_get(trial_sets, what = "sets")
trial_set_table
#>        group                                             hyperedge
#> 1 All trials                  Attempt + Completed + Correct + Task
#> 2 All trials                            Attempt + Incorrect + Task
#> 3 All trials          Attempt + Begin + Completed + Correct + Task
#> 4 All trials                      Guidance + Incorrect + Reattempt
#> 5 All trials            Completed + Correct + Guidance + Reattempt
#> 6 All trials                    Attempt + Begin + Incorrect + Task
#> 7 All trials                      Incorrect + Question + Reattempt
#> 8 All trials Completed + Correct + Guidance + Question + Reattempt
#>                                                     set size count      share
#> 1                  Attempt + Completed + Correct + Task    4  7229 0.35047998
#> 2                            Attempt + Incorrect + Task    3  2932 0.14215068
#> 3          Attempt + Begin + Completed + Correct + Task    5  2245 0.10884321
#> 4                      Guidance + Incorrect + Reattempt    3   975 0.04727044
#> 5            Completed + Correct + Guidance + Reattempt    4   973 0.04717347
#> 6                    Attempt + Begin + Incorrect + Task    4   903 0.04377970
#> 7                      Incorrect + Question + Reattempt    3   865 0.04193736
#> 8 Completed + Correct + Guidance + Question + Reattempt    5   638 0.03093183
```

These eight sets account for 81% of trials. The most frequent set is
Attempt + Completed + Correct + Task, which contains the events
associated with a correct initial response. Other retained sets include
incorrect responses and reattempts following tutor feedback. These
labels describe co-occurrence within trials; the event order must be
examined in the original log.

``` r

plot(trial_sets)
```

![](hypergraphs_files/figure-html/sets-plot-1.png)

A comparison of outcomes counts sets separately within each value of
`outcome`. The argument `group = "outcome"` performs this comparison,
and `top = 6` retains the six most frequent sets in each group. The
outcome is defined for the complete problem step, so trials preceding
its termination are grouped by that final outcome.

``` r

outcome_sets <- hypergraph(tutoring_events, action = "event",
                         session = "trial", group = "outcome", top = 6)
outcome_set_table <- hg_get(outcome_sets, what = "sets")
outcome_set_table
#>        group                                                        hyperedge
#> 1  completed                  completed: Attempt + Completed + Correct + Task
#> 2  completed                            completed: Attempt + Incorrect + Task
#> 3  completed          completed: Attempt + Begin + Completed + Correct + Task
#> 4  completed            completed: Completed + Correct + Guidance + Reattempt
#> 5  completed                    completed: Attempt + Begin + Incorrect + Task
#> 6  completed completed: Completed + Correct + Guidance + Question + Reattempt
#> 7    stopped                              stopped: Attempt + Incorrect + Task
#> 8    stopped                        stopped: Incorrect + Question + Reattempt
#> 9    stopped                              stopped: Comfort + GiveUp + Stopped
#> 10   stopped                        stopped: Guidance + Incorrect + Reattempt
#> 11   stopped                stopped: Incorrect + Order + Question + Reattempt
#> 12   stopped             stopped: Guidance + Incorrect + Question + Reattempt
#>                                                      set size count      share
#> 1                   Attempt + Completed + Correct + Task    4  7229 0.42048627
#> 2                             Attempt + Incorrect + Task    3  2287 0.13302699
#> 3           Attempt + Begin + Completed + Correct + Task    5  2245 0.13058399
#> 4             Completed + Correct + Guidance + Reattempt    4   973 0.05659609
#> 5                     Attempt + Begin + Incorrect + Task    4   876 0.05095393
#> 6  Completed + Correct + Guidance + Question + Reattempt    5   638 0.03711028
#> 7                             Attempt + Incorrect + Task    3   645 0.18782761
#> 8                       Incorrect + Question + Reattempt    3   633 0.18433314
#> 9                             Comfort + GiveUp + Stopped    3   605 0.17617938
#> 10                      Guidance + Incorrect + Reattempt    3   536 0.15608620
#> 11              Incorrect + Order + Question + Reattempt    4   265 0.07716948
#> 12           Guidance + Incorrect + Question + Reattempt    4   143 0.04164240
```

``` r

plot(outcome_sets, group = "completed")
```

![](hypergraphs_files/figure-html/sets-completed-plot-1.png)

``` r

plot(outcome_sets, group = "stopped")
```

![](hypergraphs_files/figure-html/sets-stopped-plot-1.png)

Comparing the two groups in the table and the plots identifies the event
combinations that are frequent within completed and stopped steps. The
set `Comfort + GiveUp + Stopped`, for example, occurs in stopped steps
and contains a tutor response, learner withdrawal, and termination.
Differences between the groups are descriptive associations. They do not
establish an effect of a particular tutor response on completion.

## Hypergraphs from sequences

A window-based representation uses local sequence positions as its
observational units. The following call forms overlapping windows of
three events within each problem step. `action` identifies event types,
`actor` identifies the independent sequences, and `time` specifies their
ordering. Each window contributes its distinct event types. Windows with
identical membership are combined, and their count is retained as a
hyperedge weight.

``` r

window_hg <- hypergraph(tutoring_events, action = "event", actor = "step",
                        time = "position", window = 3)
window_hg
#> Hypergraph: 15 nodes, 103 hyperedges (sizes 1: 3, 2: 31, 3: 69)
#> Source: windowed sequences, window = 3, step = 1
#>   (57738 windows from 13309 sequences)
#>  hyperedge size                       members weight
#>         h1    3          Attempt, Begin, Task   2848
#>         h2    3   Attempt, Completed, Correct   9474
#>         h3    3        Attempt, Correct, Task   9474
#>         h4    3    Attempt, GiveUp, Incorrect      1
#>         h5    3  Attempt, Guidance, Incorrect   2543
#>         h6    3     Attempt, Incorrect, Order    968
#>         h7    3  Attempt, Incorrect, Question    124
#>         h8    3 Attempt, Incorrect, Reattempt     15
#>         h9    3   Attempt, Incorrect, Reflect      3
#>        h10    3    Attempt, Incorrect, Refute    180
#> ... 93 more rows
window_edges <- hg_get(window_hg, sort_by = "weight", top = 8)
window_edges
#>   hyperedge size                        members weight
#> 1        h2    3    Attempt, Completed, Correct   9474
#> 2        h3    3         Attempt, Correct, Task   9474
#> 3       h78    3 Incorrect, Question, Reattempt   4589
#> 4       h11    3       Attempt, Incorrect, Task   3836
#> 5       h57    3 Guidance, Incorrect, Reattempt   3328
#> 6       h21    3  Completed, Correct, Reattempt   3163
#> 7        h1    3           Attempt, Begin, Task   2848
#> 8        h5    3   Attempt, Guidance, Incorrect   2543
```

``` r

plot(window_hg)
```

![](hypergraphs_files/figure-html/window-plot-1.png)

The 57,738 windows produce 103 distinct member sets. A three-position
window can contain fewer than three event types when an event repeats.
The next example uses `min_weight = 2000` to retain recurrent sets and
`hg_subset(size = 3)` to select sets with three distinct event types.
Nodes without a retained membership are removed by the subset operation.

``` r

frequent_windows <- hypergraph(tutoring_events, action = "event",
                               actor = "step", time = "position",
                               window = 3, min_weight = 2000)
frequent_windows <- hg_subset(frequent_windows, size = 3)
frequent_windows
#> Hypergraph: 9 nodes, 8 hyperedges (sizes 3: 8)
#> Source: windowed sequences, window = 3, step = 1
#>   (57738 windows from 13309 sequences)
#>  hyperedge size                        members weight
#>         h1    3           Attempt, Begin, Task   2848
#>         h2    3    Attempt, Completed, Correct   9474
#>         h3    3         Attempt, Correct, Task   9474
#>         h4    3   Attempt, Guidance, Incorrect   2543
#>         h5    3       Attempt, Incorrect, Task   3836
#>         h6    3  Completed, Correct, Reattempt   3163
#>         h7    3 Guidance, Incorrect, Reattempt   3328
#>         h8    3 Incorrect, Question, Reattempt   4589
```

``` r

plot(frequent_windows)
```

![](hypergraphs_files/figure-html/window-frequent-plot-1.png)

The regions now represent recurrent sets of three distinct events.
Window boundaries are determined by the chosen length and sequence unit.
Because the sequence unit is a problem step, a window can cross a trial
boundary within that step. The remaining sections use observed trials so
that their measures refer to the same grouping throughout.

## Projection to a network

The clique projection connects two event types when they occur in at
least one common trial. For the binary incidence used here, the
projected edge weight equals the number of shared trials. Weighted
incidence has a different interpretation, so the weighting convention
should always be specified when reporting a projection.

``` r

trial_network <- pairwise_network(trial_hg)
trial_network_edges <- hg_get(trial_network, sort_by = "weight", top = 8)
trial_network_edges
#>        from        to weight
#> 1   Attempt      Task  13309
#> 2 Completed   Correct  12637
#> 3   Correct      Task   9653
#> 4 Completed      Task   9645
#> 5   Attempt Completed   9474
#> 6   Attempt   Correct   9474
#> 7 Incorrect      Task   4050
#> 8   Attempt Incorrect   3835
```

``` r

plot(trial_network)
```

![](hypergraphs_files/figure-html/project-plot-1.png)

Edge width increases with the number of trials containing both events.
The strong connections among `Task`, `Attempt`, `Correct`, and
`Completed` reflect their frequent joint occurrence. The projection
summarizes pairwise counts, but it cannot identify which additional
event types accompanied each pair in a particular trial.

A network can also generate a hypergraph through its cliques. A clique
is a set of nodes in which every pair is connected. The next call
promotes cliques of three to six nodes to hyperedges. These are
candidate groups defined by pairwise connectivity; they need not
correspond to observed trials. `include_pairwise = FALSE` excludes
size-two hyperedges.

``` r

clique_hg <- hypergraph(trial_network, max_size = 6, include_pairwise = FALSE)
clique_hg
#> Hypergraph: 15 nodes, 401 hyperedges (sizes 3: 139, 4: 149, 5: 87, 6: 26)
#> Source: network cliques (p = 1.00, include_pairwise = FALSE, max_size = 6)
#>  hyperedge size                            members
#>         h1    3         Completed, Reattempt, Task
#>         h2    3         Incorrect, Reattempt, Task
#>         h3    3             Begin, Completed, Task
#>         h4    3             Begin, Incorrect, Task
#>         h5    3       GiveUp, Incorrect, Reattempt
#>         h6    4 GiveUp, Incorrect, Reattempt, Task
#>         h7    3            GiveUp, Reattempt, Task
#>         h8    3              GiveUp, Stopped, Task
#>         h9    3            GiveUp, Incorrect, Task
#>        h10    3          Begin, Completed, Correct
#> ... 391 more rows
```

The cliques of six event types are the largest that `max_size = 6`
admits, and the network also holds cliques of seven. The figure shows
the cliques of six on their own, because the regions of all the cliques
together cover one another.

``` r

cliques_of_six <- hg_subset(clique_hg, size = 6)
cliques_of_six
#> Hypergraph: 12 nodes, 26 hyperedges (sizes 6: 26)
#> Source: network cliques (p = 1.00, include_pairwise = FALSE, max_size = 6)
#>  hyperedge size                                                  members
#>       h113    6     Completed, Correct, Order, Question, Reattempt, Task
#>       h115    6     Correct, Incorrect, Order, Question, Reattempt, Task
#>       h125    6      GiveUp, Incorrect, Order, Question, Reattempt, Task
#>       h176    6      Completed, Correct, Order, Reattempt, Reflect, Task
#>       h178    6      Correct, Incorrect, Order, Reattempt, Reflect, Task
#>       h188    6       GiveUp, Incorrect, Order, Reattempt, Reflect, Task
#>       h239    6 Completed, Correct, Guidance, Order, Question, Reattempt
#>       h240    6 Correct, Guidance, Incorrect, Order, Question, Reattempt
#>       h241    6      Correct, Guidance, Order, Question, Reattempt, Task
#>       h243    6      Completed, Correct, Guidance, Order, Question, Task
#> ... 16 more rows
```

``` r

plot(cliques_of_six)
```

![](hypergraphs_files/figure-html/project-back-plot-1.png)

The projected network has 68 connected pairs and 401 cliques of sizes
three to 6. The trial data contain 54 distinct sets of at least three
event types, of which 54 are recovered among these cliques. A further
347 cliques have no matching observed set. A clique without an exact
observed match can be contained in a larger observed set or can combine
pairwise connections from different trials. Pairwise connectivity
therefore does not establish that a clique occurred as a complete trial
event set.

## Node measures

The incidence matrix has one row per event type and one column per
trial. A cell is one when the event type occurs in the trial and zero
otherwise. From this matrix,
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
reports the hyperdegree (number of incident trials), strength (sum of
the sizes of incident trials), and number of neighbors (distinct other
event types sharing a trial). The strength definition is specific to
this structural summary and should not be confused with event frequency.

``` r

node_measures <- hg_measures(trial_hg)
node_measures
#>         node hyperdegree strength max_edge_size n_neighbors
#> 1    Attempt       13309    52549             5           5
#> 2      Begin        3148    14837             5           5
#> 3    Comfort         666     2063             5           5
#> 4  Completed       12637    54166             6          10
#> 5    Correct       12725    54527             6          11
#> 6     GiveUp         728     2220             5          10
#> 7   Guidance        3353    13409             6          10
#> 8  Incorrect        7317    24199             5          12
#> 9      Order        1324     5568             6          10
#> 10  Question        3482    14180             6           9
#> 11 Reattempt        6645    25816             6          11
#> 12   Reflect         318     1108             5           8
#> 13    Refute         333     1561             6           8
#> 14   Stopped         672     1992             4           8
#> 15      Task       13700    54418             6          14
trial_summary <- hg_measures(trial_hg, what = "summary")
trial_summary
#>   n_nodes n_hyperedges   density avg_edge_size pairwise_participation
#> 1      15        20626 0.2597272      3.895908               0.647619
```

`Attempt` occurs in 13,309 trials and shares those trials with 5 other
event types. Hyperdegree measures participation across trials, whereas
the number of neighbors measures the range of co-occurring events.
Pairwise participation is the proportion of all event-type pairs
observed together at least once. Its value is 0.65, meaning that 35% of
possible pairs never share a trial.

## Centrality

Clique-motif eigenvector centrality assigns larger scores to event types
connected to other high-scoring event types. It is computed from the
binary-membership clique projection, whose weights count shared
hyperedges (Benson 2019). The ranking is inspected with
`sort_by = "clique"`.

``` r

event_centrality <- hg_centrality(trial_hg, sort_by = "clique")
event_centrality
#>         node       clique
#> 1       Task 0.4894640054
#> 2    Attempt 0.4836827761
#> 3    Correct 0.4779506444
#> 4  Completed 0.4772478186
#> 5      Begin 0.1555411439
#> 6  Incorrect 0.1376653411
#> 7  Reattempt 0.1246067692
#> 8   Guidance 0.0750977253
#> 9   Question 0.0717345377
#> 10     Order 0.0267973779
#> 11    Refute 0.0084861320
#> 12   Reflect 0.0050667426
#> 13    GiveUp 0.0006139705
#> 14   Comfort 0.0005712919
#> 15   Stopped 0.0001368497
```

The high-ranking event types include `Task`, `Attempt`, `Correct`, and
`Completed`. Their scores reflect both frequent participation and their
connections to other high-scoring events. Centrality describes
structural position in this representation; it is not a measure of
instructional effectiveness.

Benson’s (2019) Z and H centralities use products of the scores of other
members of a hyperedge. Their definitions require a uniform hypergraph,
with a common size for all non-singleton hyperedges. The trial
hypergraph has mixed sizes, so these two methods cannot be applied to it
directly. Clique centrality and PageRank accept mixed hyperedge sizes.

Hypergraph PageRank describes a random walk with two stages, in which an
incident hyperedge is chosen and then a node within it is chosen. Edge
and incidence weights determine these probabilities. With the default
damping factor of 0.85, the walker follows this transition with
probability 0.85 and restarts uniformly with probability 0.15. The
stationary probabilities form a ranking of the nodes (Chitra and Raphael
2019).

``` r

event_pagerank <- hg_pagerank(trial_hg, sort_by = "pagerank")
event_pagerank
#>         node   pagerank
#> 1       Task 0.11935654
#> 2    Correct 0.11735411
#> 3  Completed 0.11645478
#> 4    Attempt 0.11484022
#> 5  Reattempt 0.08732223
#> 6  Incorrect 0.08570768
#> 7     GiveUp 0.05872165
#> 8    Stopped 0.05651218
#> 9    Comfort 0.05483761
#> 10  Question 0.04756710
#> 11  Guidance 0.04722743
#> 12     Begin 0.03574196
#> 13     Order 0.02586104
#> 14   Reflect 0.01687748
#> 15    Refute 0.01561799
```

The PageRank and clique rankings for `Comfort`, `GiveUp`, and `Stopped`
are compared. Their close co-occurrence creates a small region in which
the random walk can remain for several transitions. PageRank and clique
centrality weight this structure differently, so agreement between their
rankings should be examined rather than assumed.

## Communities and clusters

Community detection partitions nodes according to an optimization
criterion. The default
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
applies Infomap to the association projection and minimizes the
description length of a random walk. The following call uses 20 seeds
and reports the medoid partition: the run with the greatest total
adjusted mutual information with the other runs. This selects a
representative result from the ensemble.

``` r

event_communities <- hg_communities(trial_hg, n_runs = 20, seeds = 1:20)
event_communities
#> Hypergraph Infomap communities: 15 nodes, 2 communities
#>   (the medoid of 20 runs, run 1, seed 1)
#>       node community
#>    Attempt         1
#>      Begin         1
#>    Comfort         2
#>  Completed         1
#>    Correct         1
#>     GiveUp         2
#>   Guidance         1
#>  Incorrect         1
#>      Order         1
#>   Question         1
#> ... 5 more rows
```

Spectral clustering instead embeds nodes in eigenvectors of the
normalized hypergraph Laplacian and partitions the embedding by k-means.
The analyst specifies `k`, here three clusters. The seed makes the
random initialization of k-means reproducible. It does not establish
that three clusters are the appropriate resolution.

``` r

event_clusters <- hg_cluster(trial_hg, k = 3, seed = 1)
event_clusters
#>         node   cluster
#> 1    Attempt Cluster 1
#> 2      Begin Cluster 1
#> 3    Comfort Cluster 2
#> 4  Completed Cluster 1
#> 5    Correct Cluster 1
#> 6     GiveUp Cluster 2
#> 7   Guidance Cluster 3
#> 8  Incorrect Cluster 3
#> 9      Order Cluster 3
#> 10  Question Cluster 3
#> 11 Reattempt Cluster 3
#> 12   Reflect Cluster 3
#> 13    Refute Cluster 3
#> 14   Stopped Cluster 2
#> 15      Task Cluster 1
```

The three clusters group the events associated with termination
(Comfort, GiveUp and Stopped), completion (Attempt, Begin, Completed,
Correct and Task), and tutor feedback or reattempts (Guidance,
Incorrect, Order, Question, Reattempt, Reflect and Refute). The adjusted
Rand index compares these groups with the Infomap partition. This index
equals one for identical partitions and has an expected value near zero
under its chance model. It can also be negative.

``` r

partition_agreement <- hg_agreement(event_communities, event_clusters)
partition_agreement
#>    n agreement aligned      ari
#> 1 15         0      10 0.399804
partition_table <- hg_agreement(event_communities, event_clusters,
                                what = "table")
partition_table
#>   label_x   label_y n
#> 1       1 Cluster 1 5
#> 2       1 Cluster 3 7
#> 3       2 Cluster 2 3
```

The adjusted Rand index between the two fitted partitions is 0.40. Use
the cross-tabulation to identify event groups that remain together or
are divided differently under the two objectives.

## Null models

Assessing a structural statistic requires a reference distribution. The
swap null model used here preserves each node’s hyperdegree and each
hyperedge’s size while changing their memberships. It generates
successive randomized incidence matrices through checkerboard swaps. The
example uses trials from stopped steps and compares their pairwise
participation, mean Jaccard overlap, and number of repeated event sets
with this null distribution.

``` r

stopped_events <- subset(tutoring_events, outcome == "stopped")
stopped_hg <- hypergraph(stopped_events, action = "event", session = "trial")
plot(stopped_hg)
```

![](hypergraphs_files/figure-html/null-1.png)

``` r

stopped_null <- hg_null_test(stopped_hg, n = 19, seed = 1,
                          statistic = c("pairwise_participation",
                                        "avg_jaccard", "repeated_edges"))
stopped_null
#>                statistic     observed    null_mean      null_lo      null_hi
#> 1 pairwise_participation    0.5824176    0.9664546    0.9439560    0.9840659
#> 2            avg_jaccard    0.3553698    0.3094399    0.3090679    0.3097490
#> 3         repeated_edges 3398.0000000 3003.3684211 2990.2500000 3014.0000000
#>           z p_value  n method
#> 1 -34.06248    0.05 19   swap
#> 2 231.45132    0.05 19   swap
#> 3  57.27856    0.05 19   swap
```

Observed pairwise participation is 58%, compared with a null mean of
96.6%. In the data, 3,398 trials repeat the set of an earlier trial,
compared with a null mean of 3,003. Mean Jaccard overlap is 0.36 in the
data and 0.31 under the null. These comparisons quantify structure
beyond the preserved degrees and hyperedge sizes. They remain
conditional on this particular randomization model.

Only 19 draws are used to keep this example short. The smallest
attainable Monte Carlo p-value is 1/20 = 0.05; the reported value for
pairwise participation is 0.05. A larger number of draws, such as 999 or
more, is needed to estimate smaller tail probabilities. The standardized
deviations are -34.1 for pairwise participation and 57.3 for repeated
sets. These z-scores summarize distance from the null mean and do not
assume that the null distribution is normal.

## Other higher-order structures

The package also supports related representations.
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
constructs relations between documents and words.
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
estimates memory networks in which transition probabilities can depend
on previous states.
[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
constructs complexes that include every subset of each simplex. These
representations encode different assumptions about the observations. The
help page
[`?hypergraphs`](https://pak.dynasite.org/hypergraphs/reference/hypergraphs-package.md)
contains their definitions and entry points.

## References

Benson, A. R. (2019). Three hypergraph eigenvector centralities. *SIAM
Journal on Mathematics of Data Science*, 1(2), 293–312.
<https://doi.org/10.1137/18M1203031>

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *Proceedings of ICML*, PMLR 97,
1172–1181. <https://proceedings.mlr.press/v97/chitra19a.html>

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *Proceedings of CIKM*,
495–504. <https://doi.org/10.1145/3340531.3412034>

Zhou, D., Huang, J., & Schölkopf, B. (2006). Learning with hypergraphs:
Clustering, classification, and embedding. *Advances in Neural
Information Processing Systems*, 19, 1601–1608.
