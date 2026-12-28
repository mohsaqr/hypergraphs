# Constructing hypergraphs

A hyperedge binds a set of nodes that belong together, and what counts
as belonging together is decided when the hypergraph is constructed. A
group recorded in the data, such as a problem step, binds the states
that occurred in it. A window of consecutive events binds the states
that occurred close together in a sequence. A time on each group places
the hyperedges on a clock, so the hypergraph can be read at any moment
or over any period. The cliques of a pairwise network bind the nodes
whose every pair is connected. Each construction answers a different
question about the same data, and the hyperedges of one construction can
differ from those of another in number, size and meaning (Battiston et
al. 2020).

This document builds the four constructions from one event log and
compares what each one records.

## Data

The examples use `tutor_events`, a simulated event log of 200 children
working through mathematics skills with an AI tutor. Each row is one
event. A child attempts an answer, the platform marks it right or wrong,
and the tutor responds with praise, a hint, a question, an order, a
disproof or reassurance. The events of one problem step share a `step`
identifier, the steps of one sitting share a `session` identifier,
`order` numbers the events of a child, and `time` records when each
event occurred.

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

## Groups recorded in the data

Membership data name the group each node belongs to. Each problem step
is a group, and its hyperedge holds the distinct states of the step.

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

The summary counts the hyperedges and the distinct sets of states among
them. The 7,350 steps hold 37 distinct sets, so many steps repeat the
same set. The degree of a state is the number of steps that hold it.

``` r

summary(steps)
#> Hypergraph summary
#>   Nodes:         11
#>   Hyperedges:    7350
#>   Distinct sets: 37
#>   Mean size:     3.86
#>   Max size:      9
```

The figure plots the step hypergraph. Steps with the same set of states
are plotted once, as one region around the states of the set, colored by
the number of steps that hold it. Each state is a dot sized by the
number of steps in which it occurs.

``` r

plot(steps)
```

![](hypergraph-constructions_files/figure-html/steps-plot-1.png)

A larger group gives larger hyperedges. Event data with a `session` make
each session one hyperedge, which holds every state of every step of
that session.

``` r

sessions <- hypergraph(tutor_events, action = "event", actor = "child",
                       session = "session")
sessions
#> Hypergraph: 11 nodes, 1769 hyperedges
#>   (sizes 3: 532, 5: 291, 6: 550, 7: 96, 8: 20, 9: 130, 10: 146, 11: 4)
#> Source: group membership (node = event, hyperedge = session)
#>  hyperedge size
#>       1-01    6
#>       1-02   10
#>       1-03    6
#>       1-04   10
#>       1-05   10
#>       1-06    3
#>       1-07   10
#>       1-08    7
#>       1-09    6
#>       1-10    7
#>                                                                          members
#>                                   Attempt, Order, Praise, Question, Right, Wrong
#>  Attempt, Hint, Order, Praise, Question, Quit, Reassure, Right, SkipOffer, Wrong
#>                                   Attempt, Order, Praise, Question, Right, Wrong
#>  Attempt, Hint, Order, Praise, Question, Quit, Reassure, Right, SkipOffer, Wrong
#>  Attempt, Hint, Order, Praise, Question, Quit, Reassure, Right, SkipOffer, Wrong
#>                                                           Attempt, Praise, Right
#>  Attempt, Hint, Order, Praise, Question, Quit, Reassure, Right, SkipOffer, Wrong
#>                             Attempt, Hint, Order, Praise, Question, Right, Wrong
#>                                   Attempt, Order, Praise, Question, Right, Wrong
#>                             Attempt, Hint, Order, Praise, Question, Right, Wrong
#> ... 1759 more rows
```

A session holds 5.6 states on average and up to all eleven, so the
session hypergraph separates the states less than the step hypergraph
does. The size of the group sets the scale of co-occurrence that the
hypergraph records.

``` r

plot(sessions)
```

![](hypergraph-constructions_files/figure-html/sessions-plot-1.png)

The regions of the sessions are larger than those of the steps and
overlap more. Every region holds `Attempt`. `Quit`, `SkipOffer`,
`Reassure` and `Disprove` lie only in large sets that few sessions hold.

## Windows of consecutive events

A window hypergraph reads the events of each session as a sequence and
binds the distinct states of every window of `window` consecutive
events. The window moves one event at a time. Identical sets are
collapsed into one hyperedge whose weight is the number of windows that
held it. The unit of co-occurrence is then a span of the sequence, set
by the analyst, and it can cross the boundary between two steps of a
session (Siebert-Evenstone et al. 2017; Ding et al. 2020).

``` r

windows <- hypergraph(tutor_events, type = "window", action = "event",
                      actor = "child", session = "session", time = "order",
                      window = 3)
windows
#> Hypergraph: 11 nodes, 60 hyperedges (sizes 1: 2, 2: 19, 3: 39)
#> Source: windowed sequences, window = 3, step = 1
#>   (36535 windows from 1769 sequences)
#>  hyperedge size                  members weight
#>         h1    2        Attempt, Disprove     23
#>         h2    3  Attempt, Disprove, Hint    137
#>         h3    3 Attempt, Disprove, Right     63
#>         h4    3 Attempt, Disprove, Wrong    194
#>         h5    2            Attempt, Hint    115
#>         h6    3     Attempt, Hint, Order      6
#>         h7    3  Attempt, Hint, Question    575
#>         h8    3      Attempt, Hint, Quit      1
#>         h9    3     Attempt, Hint, Right    596
#>        h10    3     Attempt, Hint, Wrong   3254
#> ... 50 more rows
```

The 36,535 windows of three events hold 60 distinct sets. A window of
three events holds at most three states, so the hyperedges are smaller
than those of the steps. The weight records how often each set occurred,
and `min_weight` keeps the sets that occurred at least that many times.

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

The figure plots the five sets held by at least 1,000 windows. Every one
holds `Attempt`. The most frequent is the set of `Attempt`, `Right` and
`Praise`, the events of a step solved at the first attempt, and 20,026
windows hold it. The other four hold a wrong answer, three of them with
the tutor’s hint, order or question. The four states that belong to no
frequent set are plotted apart.

``` r

plot(frequent_windows)
```

![](hypergraph-constructions_files/figure-html/window-plot-1.png)

## Hyperedges with a time span

A temporal hypergraph gives each hyperedge a time span. Each hyperedge
has an interval, a start and an end, and it is active during that
interval. The hypergraph at a moment holds the hyperedges active at that
moment, and the hypergraph over a period holds the hyperedges active at
any time within it.

The interval can be recorded in the data, with one column for the start
and one for the end, as for a meeting that begins and ends at known
times. The event log records one time per event and no end. Each event
is then a membership that holds at the time of the event, and the
interval of a step runs from its first event to its last. A step whose
events share one timestamp has an interval of length zero. A step with
events at two times has its first states at the first time and its later
states at the second, and no state in between. At an instant, or in a
window of time, the step is counted with the states whose events fall
there.

``` r

timed_steps <- hypergraph(tutor_events, type = "temporal", node = "event",
                          hyperedge = "step", time = "time")
timed_steps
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

The header gives the clock. Times are counted in days from the first
event of the log, at 15:12:53 on 15 September 2025, and the observation
runs to the last event, on 16 October. The table lists one row per step,
with the start and end of its interval and its states in the order they
occurred. Step `1-01-01` was solved at the first attempt, and its
attempt, right answer and praise share one timestamp, so it starts and
ends at 14:09:40. Step `1-01-02` starts with a wrong answer at 14:09:49
and ends with a right answer and praise at 14:10:01, twelve seconds
later.

The hyperedge table holds the same intervals on the clock, in days from
the first event, together with the attributes that are constant within a
step.

``` r

step_intervals <- hg_get(timed_steps, what = "edges")
head(step_intervals)
#>      edge    start      end child session vocabulary age
#> 1 1-01-01 14.95609 14.95609     1    1-01        low   7
#> 2 1-01-02 14.95620 14.95634     1    1-01        low   7
#> 3 1-01-03 14.95644 14.95644     1    1-01        low   7
#> 4 1-01-04 14.95652 14.95652     1    1-01        low   7
#> 5 1-01-05 14.95660 14.95660     1    1-01        low   7
#> 6 1-02-01 14.95938 14.95938     1    1-02        low   7
```

The value 14.95609 is 30 September at 14:09:40. The column `session`
names the sitting that holds the step. A temporal hypergraph built with
`hyperedge = "session"` would make each sitting one hyperedge, active
from its first event to its last.

The growth of the hypergraph counts the hyperedges active in each
period. With a step and a window of one day, each row covers 24 hours
counted from the first event of the log, at 15:12:53. Each row gives the
steps with an event in those 24 hours, the distinct sets among them and
the running totals.

``` r

daily_steps <- hg_growth(timed_steps, step = 1, window = 1)
head(daily_steps)
#>   time n_nodes n_edges n_edges_distinct n_memberships n_nodes_cumulative
#> 1    0      11     244               15          1418                 11
#> 2    1      11     358               11          1763                 11
#> 3    2      11     350               17          2056                 11
#> 4    3      11     425               16          2272                 11
#> 5    4      11     422               18          2438                 11
#> 6    5      11     235               11          1217                 11
#>   n_edges_cumulative n_edges_distinct_cumulative
#> 1                244                          15
#> 2                602                          16
#> 3                952                          22
#> 4               1377                          26
#> 5               1799                          29
#> 6               2034                          30
```

``` r

plot(daily_steps)
```

![](hypergraph-constructions_files/figure-html/growth-plot-1.png)

The steps fall in the first twenty of these periods, the last of which
ends at 15:12:53 on 5 October, with between 115 and 636 steps in a
period. A further 17 steps fall in the last period, which begins on 16
October, the last day of observation.

The remaining figures use the steps of the first child.

``` r

first_child <- subset(tutor_events, child == 1)
child_steps <- hypergraph(first_child, type = "temporal", node = "event",
                          hyperedge = "step", time = "time")
```

The hypergraph over the whole period of observation holds every step of
the child. The figure plots these 37 steps as regions around their
states, with steps that hold the same set plotted once.

``` r

plot(child_steps)
```

![](hypergraph-constructions_files/figure-html/first-child-plot-1.png)

The regions show which states the steps bind and leave out when each
step occurred. The storyline keeps the order.

A storyline plots the hyperedges of a short period in time order
(Tanahashi and Ma 2012). Each column is one step, and each line follows
one state through the steps that hold it. The figure plots the steps of
the child in the first hour of work.

``` r

plot(child_steps, type = "storyline", start = "2025-09-30 14:00",
     end = "2025-09-30 15:00")
```

![](hypergraph-constructions_files/figure-html/storyline-1.png)

The lines of `Attempt`, `Right` and `Praise` run through most steps. The
lines of `Wrong` and `Question` join the steps that went wrong, and
`Quit` appears in four steps.

## Cliques of a pairwise network

A network can also be turned into a hypergraph. Each clique of the
network, a set of nodes whose every pair is connected, becomes a
hyperedge (Burgio et al. 2020). The pairwise network of the steps
connects two states when a step holds both. With `threshold` the network
keeps the pairs that share at least that many steps, and
`include_pairwise = FALSE` keeps the cliques of three nodes or more.

``` r

state_network <- pairwise_network(steps)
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

Five of the six cliques are nested. The set `Attempt`, `Praise`,
`Right`, `Wrong` is a clique because each of its six pairs shares at
least 1,500 steps. Each of its four subsets of three states is a clique
as well, and each becomes a hyperedge of its own. A clique holds a set
of states whose pairs co-occur, and the steps record which sets occurred
together. The two can differ, because three states can share steps
pairwise without ever occurring in one step.

``` r

plot(state_cliques)
```

![](hypergraph-constructions_files/figure-html/cliques-plot-1.png)

## Comparing the constructions

The summaries of the four hypergraphs count their hyperedges and give
their mean size. The steps have the most hyperedges, since every step is
kept. The windows have the smallest hyperedges, since a window holds at
most three states. The sessions have the largest.

``` r

step_summary <- hg_measures(steps, what = "summary")
session_summary <- hg_measures(sessions, what = "summary")
window_summary <- hg_measures(windows, what = "summary")
clique_summary <- hg_measures(state_cliques, what = "summary")
```

The summary of a hypergraph is one row, so the four rows form one table.

``` r

construction_summary <- rbind(step_summary, session_summary, window_summary,
                              clique_summary)
rownames(construction_summary) <- c("steps", "sessions", "windows", "cliques")
construction_summary
#>          n_nodes n_hyperedges   density avg_edge_size pairwise_participation
#> steps         11         7350 0.3509709      3.860680              0.9636364
#> sessions      11         1769 0.5065522      5.572075              1.0000000
#> windows       11           60 0.2378788      2.616667              0.7090909
#> cliques       11            6 0.2878788      3.166667              0.1454545
```

The step hypergraph records the sets of states the platform defined as
one unit of work. The session hypergraph records a coarser unit, and the
window hypergraph records closeness in the sequence regardless of the
step. The temporal hypergraph adds when each step occurred, and the
clique hypergraph records which sets of states are pairwise connected in
the network of the steps.

## References

Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M.,
Patania, A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
interactions: Structure and dynamics. *Physics Reports*, 874, 1–92.

Burgio, G., Matamalas, J. T., Gómez, S., & Arenas, A. (2020). Evolution
of cooperation in the presence of higher-order interactions: From
networks to hypergraphs. *Entropy*, 22(7), 744.

Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
Hypergraph attention networks for inductive text classification.
*Proceedings of EMNLP 2020*, 4927–4936.

Siebert-Evenstone, A. L., Arastoopour Irgens, G., Collier, W., Swiecki,
Z., Ruis, A. R., & Williamson Shaffer, D. (2017). In search of
conversational grain size: Modelling semantic structure using moving
stanza windows. *Journal of Learning Analytics*, 4(3), 123–139.

Tanahashi, Y., & Ma, K.-L. (2012). Design considerations for optimizing
storyline visualizations. *IEEE Transactions on Visualization and
Computer Graphics*, 18(12), 2679–2688.
