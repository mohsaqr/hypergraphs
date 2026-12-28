# Memory networks

Higher-order network models extend pairwise networks in two directions.
One represents interactions among groups of nodes with hypergraphs and
simplicial complexes. The other represents memory in paths, and this
document covers the second. A memory network is estimated from observed
paths, sequences of states visited in order. Its nodes are states paired
with the states visited just before them, so the probability of the next
step can depend on the path by which the current state was reached. A
first-order network, such as a transition network, assumes that the next
step depends on the current state alone. A memory network tests that
assumption and keeps the longer paths where the data contradict it.

## Data

The examples use `tutor_events`, a simulated event log of 200 children
working through mathematics skills with an AI tutor, in long format with
one row per event. A child attempts an answer, the platform marks it
right or wrong, and the tutor responds with praise, a hint, a question,
an order, a disproof or reassurance. The events of one sitting share a
`session` identifier, and `order` numbers the events of a child. The
sequence of events in each session is one path.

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

## How much memory the paths need

A Markov chain of order k predicts the next state from the last k
states. The test of Markov order fits chains of increasing order and
compares each with the order below by a likelihood-ratio statistic. The
null distribution of the statistic comes from permutations that shuffle
the next states within each context of the lower order (Anderson and
Goodman 1957, Good 2005). Consecutive windows overlap, so the
permutation p-values are approximate. The same child can also contribute
several sessions.

``` r

order_test <- markov_order(tutor_events, action = "event", actor = "child",
                           session = "session", time = "order",
                           max_order = 3, n_perm = 99, seed = 1)
order_test
#> Markov order test: order 3 selected (1769 sequences, 99 permutations)
#>  order log_likelihood       aic       bic  df         g2 p_value p_asymptotic
#>      0      -74522.51 149065.01 149151.00  NA         NA      NA           NA
#>      1      -22212.96  44511.91  44881.65 100 104430.835    0.01            0
#>      2      -20196.12  40706.24  42056.20  76   4030.091    0.01            0
#>      3      -18401.90  38051.79  43417.23 143   3552.098    0.01            0
#>  significant
#>           NA
#>         TRUE
#>         TRUE
#>         TRUE
```

``` r

plot(order_test)
```

![](memory-networks_files/figure-html/markov-order-plot-1.png)

For these 1,769 sessions the test selects order 3, the highest order
tried. Each p-value is 1/100, the smallest possible with 99
permutations. The AIC falls from 44,512 at order 1 to 38,052 at order 3.
BIC favors order 2. Both criteria suggest that the immediately preceding
event alone misses some of the structure in these paths.

A chain of order 2 conditions the next state on the two states before
it, so each prediction rests on three consecutive events. The sets of
states held by windows of three events show which states that memory
brings together. The weight of a set is the number of windows that hold
it, and `min_weight` keeps the sets held by at least that many windows.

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

``` r

plot(frequent_windows)
```

![](memory-networks_files/figure-html/windows-plot-1.png)

Each region is one set of states. Every set held by at least 1,000
windows contains `Attempt`. The set of `Attempt`, `Praise` and `Right`
is the most frequent, and the other four hold a wrong answer. The
hyperedges record which states occur together within three events, and
the order of the events is the subject of the sections that follow.

## The higher-order network

A higher-order network adds a memory node for each path whose next step
differs from the next step of the state alone (Xu et al. 2016). The node
`Hint -> Attempt` is the state `Attempt` reached from `Hint`, and its
outgoing edges give the next state after that path. A path becomes a
memory node only when its distribution of next states differs from that
of the shorter path, and `min_freq` sets the number of times a
transition must occur to count.

``` r

memory_network <- hon(tutor_events, action = "event", actor = "child",
                      session = "session", time = "order",
                      max_order = 3, min_freq = 30)
memory_network
#> Higher-order network: 11 states, 45 nodes, 92 rules
#>   (highest order 3, min_freq 30, 1769 sequences)
#>                                     path                         from       to
#>                         Attempt -> Right                      Attempt    Right
#>                         Attempt -> Wrong                      Attempt    Wrong
#>                      Disprove -> Attempt                     Disprove  Attempt
#>                     Disprove -> Disprove                     Disprove Disprove
#>                         Disprove -> Hint                     Disprove     Hint
#>             Disprove -> Disprove -> Hint         Disprove -> Disprove     Hint
#>  Disprove -> Disprove -> Hint -> Attempt Disprove -> Disprove -> Hint  Attempt
#>             Disprove -> Hint -> Disprove             Disprove -> Hint Disprove
#>              Disprove -> Hint -> Attempt             Disprove -> Hint  Attempt
#>                 Disprove -> Hint -> Hint             Disprove -> Hint     Hint
#>  count probability from_order to_order
#>   8244   0.6701349          1        1
#>   4058   0.3298651          1        1
#>    113   0.3729373          1        1
#>     55   0.1815182          1        2
#>    135   0.4455446          1        2
#>     32   1.0000000          2        3
#>     32   1.0000000          3        2
#>     34   0.2537313          2        3
#>     70   0.5223881          2        2
#>     30   0.2238806          2        2
#> ... 82 more rows
```

The network holds the 11 states as first-order nodes, 20 memory nodes
with one earlier state and 14 with two, and 92 rules. After
`Disprove -> Disprove -> Hint`, only `Attempt` reaches the cutoff of 30
observations. Its 32 occurrences receive all the probability in that
row.

The figure plots the probability of each next state from each memory
node of `Attempt` and `Wrong`. Each row is one memory node, and rows
that end in the same state differ where the path to that state changes
the next step.

``` r

plot(memory_network, state = c("Attempt", "Wrong"))
```

![](memory-networks_files/figure-html/hon-plot-attempt-1.png)

After `Attempt` alone, the answer is right with probability 0.67. After
`Praise -> Attempt` the probability rises to 0.77, after
`Hint -> Attempt` it falls to 0.49 and after `Order -> Attempt` to 0.43.
For attempts following `SkipOffer`, two questions or a question after
reassurance, only `Wrong` survives the frequency cutoff. For attempts
following `Wrong -> Order` only `Right` survives. A probability of one
here describes the retained transitions. Rarer alternatives can still
occur in the event log. The response of the tutor to a wrong answer
depends on the path as well. After `Wrong` alone the tutor gives a hint
with probability 0.41, after `Praise -> Attempt -> Wrong` with
probability 0.65, and after `Hint -> Attempt -> Wrong` the tutor asks a
question with probability 0.61.

The full network holds one row for each of its memory nodes.

``` r

plot(memory_network)
```

![](memory-networks_files/figure-html/hon-plot-1.png)

## Paths that occur more or less often than chance

HYPA compares the number of times each path occurs with the number a
random model expects from the transitions of the paths one step shorter
(LaRock et al. 2020). The fitted model preserves shorter-path strengths
in expectation. Benjamini–Hochberg adjustment is applied within each
tail because many paths are examined at once. HYPA uses the probability
of strictly exceeding the observed count for the upper tail. This can
flag too many paths at small counts, even with adjustment. The results
are leads for inspection.

``` r

anomalous_paths <- hypa(tutor_events, action = "event", actor = "child",
                        session = "session", time = "order", order = 2,
                        p_adjust = "BH")
anomalous_paths
#> Path anomalies (HYPA, order 2): 62 of 152 paths anomalous at alpha = 0.05
#>   (26 over, 36 under; p-values adjusted by BH)
#>                               path count  expected      ratio        p_adj
#>     Wrong -> Reassure -> SkipOffer     2  188.7468 0.01059621 1.804561e-76
#>   Reassure -> Reassure -> Reassure     0  163.8926 0.00000000 3.483837e-70
#>          Wrong -> Order -> Attempt    75  338.1157 0.22181758 6.929602e-66
#>         Praise -> Attempt -> Wrong  1558 2264.2560 0.68808475 1.479194e-57
#>         Order -> Order -> Question     0  116.1194 0.00000000 9.372570e-50
#>          Order -> Order -> Attempt   373  156.7164 2.38009524 3.394275e-47
#>  Reassure -> Reassure -> SkipOffer   358  164.8082 2.17222222 1.567692e-37
#>            Order -> Order -> Order    17  119.4030 0.14237500 2.035843e-30
#>       Question -> Attempt -> Wrong   884  592.1327 1.49290853 3.341916e-28
#>         Praise -> Attempt -> Right  5130 4423.7440 1.15965118 2.059034e-27
#>  direction
#>      under
#>      under
#>      under
#>      under
#>      under
#>       over
#>       over
#>      under
#>       over
#>       over
#> ... 52 more rows
```

``` r

plot(anomalous_paths)
```

![](memory-networks_files/figure-html/hypa-plot-1.png)

Of the 152 possible paths of three events, 62 meet the adjusted
threshold, 26 more often than expected and 36 less often. The path
`Wrong -> Reassure -> SkipOffer` occurs twice where 189 are expected,
and `Reassure -> Reassure -> Reassure` never occurs where 164 are
expected. `Order -> Order -> Attempt` occurs 373 times against 157
expected. The path `Praise -> Attempt -> Wrong` occurs 1,558 times
against 2,264 expected, so a child who has just been praised answers
wrongly less often than the transitions of shorter paths predict.

## Where memory changes the next step

The memory of a context measures how much the state before the current
state changes the distribution of the next state. For each context of
two states, the Kullback-Leibler divergence between the next-state
distribution after the context and after its last state alone is the
information the earlier state adds (Cover and Thomas 2006). A context
flips when its most likely next state differs from that of its last
state.

``` r

path_memory <- memory(tutor_events, action = "event", actor = "child",
                      session = "session", time = "order", order = 2)
path_memory
#> Memory of order 2: 36 contexts, 11 of them change the most likely next state
#>               context count entropy_first_order entropy_order_k entropy_drop
#>     Order -> Reassure    13           1.3863796       0.0000000  1.386379565
#>     Question -> Order    74           1.7056112       0.0000000  1.705611199
#>  Reassure -> Reassure   358           1.3863796       0.0000000  1.386379565
#>        Order -> Order   400           1.7056112       0.4207136  1.284897555
#>     Wrong -> Reassure   410           1.3863796       0.5785073  0.807872289
#>      Question -> Hint   122           1.5595953       0.7912028  0.768392563
#>      Disprove -> Hint   135           1.5595953       1.5269618  0.032633547
#>  SkipOffer -> Attempt    82           0.9147884       0.7363230  0.178465421
#>        Wrong -> Order   863           1.7056112       1.4641872  0.241423971
#>      Wrong -> Attempt    34           0.9147884       0.9081783  0.006610101
#>         kl top_first_order top_order_k flips
#>  5.9105851       SkipOffer     Attempt  TRUE
#>  1.3518437         Attempt     Attempt FALSE
#>  1.1191717       SkipOffer   SkipOffer FALSE
#>  1.0906597         Attempt     Attempt FALSE
#>  0.8915150       SkipOffer    Reassure  TRUE
#>  0.8382612         Attempt    Question  TRUE
#>  0.7422367         Attempt     Attempt FALSE
#>  0.6517317           Right       Wrong  TRUE
#>  0.3630176         Attempt    Question  TRUE
#>  0.3610405           Right       Wrong  TRUE
#> ... 26 more rows
```

``` r

plot(path_memory)
```

![](memory-networks_files/figure-html/memory-plot-1.png)

Of the 36 contexts of two events, 11 change the most likely next state.
After `Reassure` alone the most likely next event is `SkipOffer`, and
after `Order -> Reassure` it is `Attempt`, a divergence of 5.91 bits
from 13 cases. After `Wrong -> Reassure`, in 410 cases, the tutor most
often reassures again. Six contexts that end in `Attempt` turn the most
likely answer from right to wrong, among them `Question -> Attempt` in
1,749 cases and `Hint -> Attempt` in 1,208.

## Choosing the order of a generative model

A multi-order generative model combines chains of every order up to k
into one model of the paths and selects k by an information criterion
(Scholtes 2017; Gote et al. 2023).

``` r

order_model <- mogen(tutor_events, action = "event", actor = "child",
                     session = "session", time = "order", max_order = 3)
order_model
#> Multi-order generative model: order 3 selected by AIC
#>   (orders 0 to 3, 1769 paths)
#>  order log_likelihood       aic       bic  df layer_df p_value optimal
#>      0      -74522.51 149065.01 149151.00  10       10      NA   FALSE
#>      1      -22212.96  44511.91  44881.65  43       33      NA   FALSE
#>      2      -20196.12  40706.24  42056.20 157      114       0   FALSE
#>      3      -18401.90  38051.79  43417.23 624      467       0    TRUE
```

``` r

plot(order_model)
```

![](memory-networks_files/figure-html/mogen-plot-1.png)

The AIC selects order 3. The likelihood-ratio tests for adding layers 2
and 3 both give p-values below 0.001. The BIC, which penalizes the 467
parameters of the third layer more heavily, is lowest at order 2. Both
criteria place the order of the paths above one, in agreement with the
permutation test.

## Uncertainty of the rules

A child can return for several sessions. To resample children, we make
one sequence per child and insert a missing value at each session
boundary. This keeps sessions together in each bootstrap draw and
prevents transitions across sessions. The percentile interval describes
uncertainty in a rule’s probability. Support is the fraction of
resamples in which the model selects its context (Efron and Tibshirani
1993).

``` r

by_child <- lapply(split(tutor_events, tutor_events$child), function(d) {
  d <- d[order(d$order), ]
  sessions <- split(as.character(d$event), d$session)
  unlist(lapply(sessions, function(x) c(x, NA_character_)), use.names = FALSE)
})
rule_intervals <- hg_bootstrap(by_child, max_order = 3, min_freq = 30,
                               n_boot = 100, seed = 1)
rule_intervals
#> Memory-network bootstrap: 92 rule edges (61 higher-order) from 200 sequences
#>   100 replicates, 95% percentile CIs
#>   Higher-order rule support: min 0.39, median 1.00, max 1.00
#>      from       to order count probability   ci_lower   ci_upper support
#>   Attempt    Right     1  8244  0.67013494 0.64572609 0.69011462       1
#>   Attempt    Wrong     1  4058  0.32986506 0.30988538 0.35427391       1
#>  Disprove  Attempt     1   113  0.37293729 0.32732243 0.44535247       1
#>  Disprove Disprove     1    55  0.18151815 0.13869048 0.21351515       1
#>  Disprove     Hint     1   135  0.44554455 0.37607792 0.50720587       1
#>      Hint  Attempt     1  1208  0.57826711 0.54350968 0.61100886       1
#>      Hint Disprove     1   127  0.06079464 0.04952104 0.07822476       1
#>      Hint     Hint     1   188  0.08999521 0.07355924 0.10536755       1
#>      Hint Question     1   566  0.27094303 0.24809706 0.29812048       1
#>     Order  Attempt     1   525  0.39954338 0.37715636 0.42469531       1
#>  n_boot_used
#>          100
#>          100
#>          100
#>          100
#>          100
#>          100
#>          100
#>          100
#>          100
#>          100
#> ... 82 more rows
rules <- hg_get(rule_intervals)
right <- subset(rules, from == "Attempt" & to == "Right")
rare <- subset(rules, from == "Disprove -> Disprove -> Hint" & to == "Attempt")
```

``` r

plot(rule_intervals)
```

![](memory-networks_files/figure-html/bootstrap-plot-1.png)

For `Attempt -> Right` the fitted probability is 0.67 with a 95%
interval from 0.65 to 0.69. The context `Disprove -> Disprove -> Hint`
is selected in 42% of resamples. Its single retained transition has
probability one in the original network, yet the context is sensitive to
which children enter the sample.

## Communities of the memory network

A random walk on the memory network moves between memory nodes, and the
map equation finds the communities that compress the description of that
walk (Rosvall et al. 2014). A state belongs to the community of its
memory nodes, so a state reached by different paths can belong to more
than one community.

``` r

memory_communities <- hg_communities(memory_network, seed = 1)
memory_communities
#> Memory-network communities (map equation)
#>   Memory nodes: 45 | states: 11 | communities: 3
#>   States in more than one community: 1
#>   Codelength memory:      2.7205 bits (one module 2.9416)
#>   Codelength first-order: 2.7752 bits (one module 2.8911; communities: 2)
#>   Runs: 10 (teleportation 0.15, seed 1)
#>                          node    state community         flow
#>                       Attempt  Attempt         1 0.0106630914
#>                      Disprove Disprove         1 0.0000000000
#>          Disprove -> Disprove Disprove         1 0.0021455822
#>  Disprove -> Disprove -> Hint     Hint         1 0.0051570782
#>              Disprove -> Hint     Hint         1 0.0014851485
#>  Disprove -> Hint -> Disprove Disprove         1 0.0043716702
#>                          Hint     Hint         1 0.0000000000
#>               Hint -> Attempt  Attempt         1 0.0522379138
#>      Hint -> Attempt -> Wrong    Wrong         1 0.0242629420
#>              Hint -> Disprove Disprove         1 0.0002026488
#> ... 35 more rows
```

``` r

plot(memory_communities)
```

![](memory-networks_files/figure-html/communities-plot-1.png)

The memory network divides into three communities. The first holds
`Attempt`, `Disprove`, `Hint`, `Wrong`, `Order` and `Question` and
carries half of the flow (0.50). The second holds `Praise`, `Attempt`
and `Right` (0.42), and the third holds `Quit`, `Reassure` and
`SkipOffer` (0.08). `Attempt` belongs to the second community when it
follows praise or an order after a wrong answer, the two paths after
which the answer is most often right. It belongs to the first community
after every other path. The attempts that lead to success and the
attempts that lead to further help form separate cycles. The memory
network describes the walk in 2.72 bits per step, and the first-order
network, with two communities, in 2.78.

By default, PageRank divides each memory node’s score equally among the
positions in its path. Betweenness and harmonic closeness use shortest
paths between states implied by the memory network (Scholtes et
al. 2016).

``` r

hg_centrality(memory_network)
#>        state   pagerank betweenness closeness
#> 1    Attempt 0.16946449        77.5  9.000000
#> 2   Disprove 0.04817540         5.0  4.366667
#> 3       Hint 0.10010251        12.0  5.500000
#> 4      Order 0.07365699         0.0  4.700000
#> 5     Praise 0.12782538         9.0  3.950000
#> 6   Question 0.15888478         8.0  6.000000
#> 7       Quit 0.02440786         4.0  4.152778
#> 8   Reassure 0.04996876        22.0  3.642857
#> 9      Right 0.09091322         9.0  5.083333
#> 10 SkipOffer 0.02445778         8.0  2.744444
#> 11     Wrong 0.13214284        58.5  5.166667
```

`Attempt` has the highest PageRank (0.17) and betweenness (77.5), and
`Wrong` has the second highest betweenness (58.5). These scores describe
the fitted network. They do not measure how often children used a path.

## Comparing groups

The simulator used wrong answers to generate the vocabulary labels in
`tutor_events`. Comparing those groups on wrong answers would largely
recover the simulation rule. Instead, the simulation generates one
independent path per child and assigns a group before generating the
answer. The probability of a correct answer is 0.8 in group A and 0.4 in
group B.

``` r

set.seed(42)
group <- rep(c("A", "B"), each = 100)
paths <- lapply(group, function(g) {
  probability <- if (g == "A") 0.8 else 0.4
  success <- runif(1) < probability
  c("Hint", "Attempt", if (success) "Right" else "Wrong")
})
networks <- hon(paths, group = group, max_order = 2)
difference <- hg_compare(networks, n_perm = 499, seed = 1)
difference
#> Memory-network comparison: A (100 sequences) vs B (100 sequences)
#>   3 pooled rule edges, 499 permutations
#>   Global weighted |diff|: 0.2050, p = 0.002 (3 of 3 rules comparable)
#>   Significant edges (BH, alpha = 0.05): 2
#>     from      to order count count_A count_B probability_A probability_B  diff
#>  Attempt   Right     1   113      77      36          0.77          0.36  0.41
#>  Attempt   Wrong     1    87      23      64          0.23          0.64 -0.41
#>     Hint Attempt     1   200     100     100          1.00          1.00  0.00
#>  p_value p_adj significant n_perm_used
#>    0.002 0.003        TRUE         499
#>    0.002 0.003        TRUE         499
#>    1.000 1.000       FALSE         499
```

``` r

plot(difference)
```

![](memory-networks_files/figure-html/groups-plot-1.png)

The test permutes labels across entire paths. The observed proportions
of correct answers are 0.77 and 0.36. The difference of 0.41 is close to
the 0.40 built into the simulation. The rule for a wrong answer has the
opposite difference because the two outcomes exhaust the possibilities.
The table reports adjusted p-values across rules (Benjamini and Hochberg
1995).

## References

Anderson, T. W., & Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
rate: A practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society: Series B*, 57(1), 289–300.

Cover, T. M., & Thomas, J. A. (2006). *Elements of information theory*
(2nd ed.). Wiley.

Efron, B., & Tibshirani, R. J. (1993). *An introduction to the
bootstrap*. Chapman & Hall.

Good, P. (2005). *Permutation, parametric and bootstrap tests of
hypotheses* (3rd ed.). Springer.

Gote, C., Casiraghi, G., Schweitzer, F., & Scholtes, I. (2023).
Predicting variable-length paths in networked systems using multi-order
generative models. *Applied Network Science*, 8, 68.

LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
& Schweitzer, F. (2020). HYPA: Efficient detection of path anomalies in
time series data on networks. *Proceedings of the 2020 SIAM
International Conference on Data Mining*, 460–468.

Rosvall, M., Esquivel, A. V., Lancichinetti, A., West, J. D., &
Lambiotte, R. (2014). Memory in network flows and its effects on
spreading dynamics and community detection. *Nature Communications*, 5,
4630.

Scholtes, I., Wider, N., & Garas, A. (2016). Higher-order aggregate
networks in the analysis of temporal networks: path structures and
centralities. *The European Physical Journal B*, 89, 61.

Scholtes, I. (2017). When is a network a network? Multi-order graphical
model selection in pathways and temporal networks. *Proceedings of the
23rd ACM SIGKDD International Conference on Knowledge Discovery and Data
Mining*, 1037–1046.

Xu, J., Wickramarathne, T. L., & Chawla, N. V. (2016). Representing
higher-order dependencies in networks. *Science Advances*, 2(5),
e1600028.
