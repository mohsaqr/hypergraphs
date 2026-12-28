# Simplicial complexes

A simplicial complex is a set of simplices closed under taking subsets.
A simplex of k + 1 nodes has dimension k, so a node is a 0-simplex, a
pair a 1-simplex and a triangle a 2-simplex. Every subset of a simplex
is a simplex of the complex. The closure gives a complex a shape that a
network lacks. A complex can hold components, loops that no triangle
fills and voids that no tetrahedron fills, and the numbers of these
holes in each dimension are its Betti numbers (Hatcher 2002). A
hypergraph keeps each set of nodes as it was observed, and a simplicial
complex adds every subset of each set, which suits relations whose
subsets hold whenever the whole set holds (Giusti et al. 2016; Battiston
et al. 2020).

This document builds complexes from the sets of states observed in the
data. The simplicial closure of a hypergraph fills every set of nodes
held by a hyperedge. The window complex of a set of sequences fills
every set of states that occur together within a window of consecutive
events. Each simplex of these complexes is a set that occurred, or a
subset of one.

## Data

The examples use `tutor_events`, a simulated event log of 200 children
working through mathematics skills with an AI tutor, in long format with
one row per event. A child attempts an answer, the platform marks it
right or wrong, and the tutor responds with praise, a hint, a question,
an order, a disproof or reassurance. The events of one problem step
share a `step` identifier, the events of one sitting share a `session`
identifier, and `order` numbers the events of a child.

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

## The closure of the problem steps

Each problem step holds the set of states that occurred in it, so the
steps form a hypergraph with one hyperedge per step. The 7,350 steps
hold 37 distinct sets of states. The closure makes each set a simplex
with all its subsets, and `min_count` keeps the sets that at least that
many steps hold exactly.

``` r

steps <- hypergraph(tutor_events, type = "membership", node = "event",
                    hyperedge = "step")
step_complex <- simplicial(steps, min_count = 200)
step_complex
#> Simplicial closure of a hypergraph (min_count = 200)
#>   11 nodes, 99 simplices, dimension 5; f-vector (11, 20, 30, 25, 11, 2); Betti
#>     (5, 0, 0, 0, 0, 0)
#>  simplex dimension size        members
#>        1         0    1        Attempt
#>        2         0    1          Wrong
#>        3         0    1           Hint
#>        4         0    1          Order
#>        5         0    1         Praise
#>        6         0    1       Question
#>        7         0    1          Right
#>        8         1    2 Attempt, Wrong
#>        9         1    2  Attempt, Hint
#>       10         1    2 Attempt, Order
#> ... 89 more rows
```

Four sets occur in 200 steps or more. `Attempt`, `Praise` and `Right`, a
step answered correctly at the first attempt, occur in 5,230 steps.
`Attempt`, `Hint`, `Praise`, `Question`, `Right` and `Wrong` occur in
549, the same states without `Question` in 483, and the six states with
`Order` in place of `Hint` in 294. The third set is a face of the
second, so the complex has two maximal simplices of six states. Of the
11 vertices, seven belong to these two simplices, as do all 20 edges, 30
triangles, 25 tetrahedra and 11 five-state faces. The Betti numbers
count five components and no holes, so `Disprove`, `Quit`, `Reassure`
and `SkipOffer` stand apart as isolated vertices and the other seven
states form one solid block.

``` r

plot(step_complex, dismantled = TRUE)
```

![](simplicial-complexes_files/figure-html/closure-plot-1.png)

## Connectivity at each dimension

Q-analysis asks how the maximal simplices connect through their shared
faces (Atkin 1974). Two simplices are q-connected when a chain of
simplices links them, each sharing a face of dimension q or more with
the next. The q-vector counts the components at each level q, and the
structure vector gives the highest dimension of a simplex that holds
each node.

``` r

step_structure <- hg_qanalysis(step_complex)
step_structure
#> Q-analysis: highest q = 5
#>  q components
#>  5          2
#>  4          1
#>  3          1
#>  2          1
#>  1          1
#>  0          5
```

``` r

if (requireNamespace("gridExtra", quietly = TRUE)) {
  plot(step_structure)
} else {
  invisible(lapply(plot(step_structure, combined = FALSE), print))
}
```

![](simplicial-complexes_files/figure-html/qanalysis-plot-1.png)

At q = 5 the two maximal simplices are separate components, and from q =
4 down they form one component, since they share a face of five states.
At q = 0 the four isolated states add four components. The seven
connected states each lie in a simplex of dimension 5.

The simplicial degree of a node counts the simplices that hold it, in
each dimension (Serrano and Gómez 2020).

``` r

hg_degree(step_complex)
#>         node d0 d1 d2 d3 d4 d5 total
#> 1    Attempt  1  6 14 16  9  2    47
#> 2     Praise  1  6 14 16  9  2    47
#> 3   Question  1  6 14 16  9  2    47
#> 4      Right  1  6 14 16  9  2    47
#> 5      Wrong  1  6 14 16  9  2    47
#> 6       Hint  1  5 10 10  5  1    31
#> 7      Order  1  5 10 10  5  1    31
#> 8   Disprove  1  0  0  0  0  0     0
#> 9       Quit  1  0  0  0  0  0     0
#> 10  Reassure  1  0  0  0  0  0     0
#> 11 SkipOffer  1  0  0  0  0  0     0
```

`Attempt`, `Praise`, `Question`, `Right` and `Wrong` lie in both maximal
simplices and in 47 simplices of two or more states each. `Hint` and
`Order` lie in one maximal simplex and in 31.

## The window complex of sequences

A window complex reads the events of each session as a sequence. Every
window of `window` consecutive events adds the set of distinct states it
holds, with all its subsets. `min_count` selects exact sets before their
subsets are added (Salnikov et al. 2018; Ding et al. 2020).

``` r

window_complex <- simplicial(tutor_events, type = "window", action = "event",
                             actor = "child", session = "session",
                             time = "order", window = 3, min_count = 500)
window_complex
#> Window co-occurrence complex (window = 3, min_count = 500)
#>   11 nodes, 34 simplices, dimension 2; f-vector (11, 14, 9); Betti (5, 0, 1)
#>  simplex dimension size        members
#>        1         0    1        Attempt
#>        2         0    1          Wrong
#>        3         0    1           Hint
#>        4         0    1          Order
#>        5         0    1         Praise
#>        6         0    1       Question
#>        7         0    1          Right
#>        8         1    2 Attempt, Wrong
#>        9         1    2  Attempt, Hint
#>       10         1    2 Attempt, Order
#> ... 24 more rows
```

Nine triangles occur in 500 windows or more. Each holds `Attempt` or
`Wrong`, and four hold both.

``` r

plot(window_complex, dismantled = TRUE)
```

![](simplicial-complexes_files/figure-html/window-plot-1.png)

``` r

hg_betti(window_complex)
#> b0 b1 b2 
#>  5  0  1
hg_euler(window_complex)
#> [1] 6
```

The complex has five components and one void. The void is the hollow
tetrahedron of `Attempt`, `Hint`, `Question` and `Wrong`, whose four
triangles all occur in 500 windows or more. A window of three events
holds at most three states, so the tetrahedron itself can never be
filled. The Euler characteristic, the alternating sum of the face counts
11 - 14 + 9 = 6, equals the alternating sum of the Betti numbers 5 - 0 +
1.

## Persistence over the counts

A single cutoff such as `min_count = 500` is one choice among many.
Persistent homology follows the holes over every cutoff (Edelsbrunner et
al. 2002). Lowering the count from the largest to one adds the sets in
order of their frequency. Each hole is born at the count where it
appears and dies at the count where a filling simplex closes it (Petri
et al. 2013). The barcode plots one bar per hole from its birth to its
death (Ghrist 2008), and the horizontal scale is logarithmic. An arrow
marks a feature that survives to the last cutoff. A point marks one born
there.

``` r

window_complex_all <- simplicial(tutor_events, type = "window",
                                 action = "event", actor = "child",
                                 session = "session", time = "order",
                                 window = 3)
window_persistence <- hg_homology(window_complex_all)
window_persistence
#> Persistent homology: 22 features in dimensions 0, 1, 2
#>  dimension birth death persistence
#>          0 20026     0       20026
#>          0 20026   194       19832
#>          0 20026   275       19751
#>          0 20026   362       19664
#>          0 20026   415       19611
#>          0 20026  1235       18791
#>          0 20026  2517       17509
#>          0 20026  3254       16772
#>          0 20026  3254       16772
#>          2   543     0         543
#> ... 12 more rows
```

``` r

plot(window_persistence)
```

![](simplicial-complexes_files/figure-html/homology-plot-1.png)

The components merge as the count falls from 20,026 to 194, and one
remains to the end. Three loops appear and close again, between 176 and
139 windows, between 119 and 81, and between 10 and 6. Ten voids appear
between 543 windows and one, and none of them closes, since a window of
three can never hold the four states of a tetrahedron.

A persistence landscape turns the bars of one dimension into functions
on the filtration, which can be averaged and compared (Bubenik 2015).
The first landscape traces the loops of dimension 1.

``` r

loop_landscape <- hg_landscape(window_persistence, dimension = 1)
```

``` r

plot(loop_landscape)
```

![](simplicial-complexes_files/figure-html/landscape-plot-1.png)

## Sensitivity to the window

A window of four events can hold the four states of a tetrahedron, so
the voids of the window of three may close. The distance between two
persistence diagrams measures how far the holes of one complex lie from
those of the other. The bottleneck distance is the largest shift needed
to match the features of the two diagrams (Cohen-Steiner et al. 2007).
The Wasserstein distance of order one is the sum of the shifts (Kerber
et al. 2017).

``` r

window_complex_four <- simplicial(tutor_events, type = "window",
                                  action = "event", actor = "child",
                                  session = "session", time = "order",
                                  window = 4)
window_complex_four
#> Window co-occurrence complex (window = 4, min_count = 1)
#>   11 nodes, 211 simplices, dimension 3; f-vector (11, 55, 95, 50); Betti
#>     (1, 0, 0, 0)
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
#> ... 201 more rows
window_persistence_four <- hg_homology(window_complex_four)
```

``` r

plot(window_persistence_four)
```

![](simplicial-complexes_files/figure-html/window-four-plot-1.png)

``` r

hg_bottleneck(window_persistence, window_persistence_four)
#> dim_0 dim_1 dim_2 
#>  3077    19   Inf
hg_wasserstein(window_persistence, window_persistence_four)
#>   dim_0   dim_1   dim_2 
#> 27693.0    39.5     Inf
```

The window of four fills every void and every loop, and its Betti
numbers are (1, 0, 0, 0). The bottleneck distance in dimension 1 is 19,
half the persistence of the longest loop, which matches to the diagonal.
In dimension 2 the distance is infinite, since the window of three
leaves ten voids that never close and the window of four leaves none.
The holes of the window complex depend on the window, and the voids of
the window of three record the size of the window more than the order of
the events.

## References

Atkin, R. H. (1974). *Mathematical structure in human affairs*.
Heinemann.

Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M.,
Patania, A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
interactions: Structure and dynamics. *Physics Reports*, 874, 1–92.

Bubenik, P. (2015). Statistical topological data analysis using
persistence landscapes. *Journal of Machine Learning Research*, 16,
77–102.

Cohen-Steiner, D., Edelsbrunner, H., & Harer, J. (2007). Stability of
persistence diagrams. *Discrete & Computational Geometry*, 37, 103–120.

Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
Hypergraph attention networks for inductive text classification.
*Proceedings of EMNLP 2020*, 4927–4936.

Edelsbrunner, H., Letscher, D., & Zomorodian, A. (2002). Topological
persistence and simplification. *Discrete & Computational Geometry*, 28,
511–533.

Ghrist, R. (2008). Barcodes: The persistent topology of data. *Bulletin
of the American Mathematical Society*, 45(1), 61–75.

Giusti, C., Ghrist, R., & Bassett, D. S. (2016). Two’s company, three
(or more) is a simplex. *Journal of Computational Neuroscience*, 41,
1–14.

Hatcher, A. (2002). *Algebraic topology*. Cambridge University Press.

Kerber, M., Morozov, D., & Nigmetov, A. (2017). Geometry helps to
compare persistence diagrams. *Journal of Experimental Algorithmics*,
22, 1–20.

Petri, G., Scolamiero, M., Donato, I., & Vaccarino, F. (2013).
Topological strata of weighted complex networks. *PLoS ONE*, 8(6),
e66506.

Salnikov, V., Cassese, D., Lambiotte, R., & Jones, N. S. (2018).
Co-occurrence simplicial complexes in mathematics: Identifying the holes
of knowledge. *Applied Network Science*, 3, 37.

Serrano, D. H., & Gómez, D. S. (2020). Centrality measures in simplicial
complexes: Applications of topological data analysis to network science.
*Applied Mathematics and Computation*, 382, 125331.
