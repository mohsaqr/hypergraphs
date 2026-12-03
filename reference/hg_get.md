# Read a table from any hypergraphs object

`hg_get()` reads the tables of every object the package returns: a
hypergraph, a memory network, a simplicial complex, an inference result
or a community result. `what` selects the table, and `what = NULL` (the
default) returns the object's primary table. Filters, orderings and
`top` are named arguments of the method for the object's class.

## Usage

``` r
hg_get(x, what = NULL, ...)

# Default S3 method
hg_get(x, what = NULL, ...)

# S3 method for class 'net_hg_pairwise'
hg_get(x, what = c("edges", "nodes"), ..., sort_by = NULL, top = NULL)
```

## Arguments

- x:

  A hypergraphs object.

- what:

  `NULL` (default) for the object's primary table, or the name of one of
  its tables (see *Tables by class*).

- ...:

  Arguments of the method for `class(x)`: filters (`order_min`,
  `min_count`, `dim`, `k`, `dimension`, `significant`, ...), `sort_by`,
  and `top` (the first `top` rows, applied last).

- sort_by:

  Ordering supported by the selected object's method.

- top:

  Number of rows to return, applied after filters and ordering as
  described by the selected object's method.

## Value

A base `data.frame`, one row per observation of the selected table. An
object of a class without a method raises `hypergraphs_bad_input`,
naming the class.

## Tables by class

The first table listed is the default.

- `net_hg` (hypergraphs):

  `"edges"`, `"nodes"`, `"memberships"`, `"sets"`, `"state_counts"`,
  `"edge_data"`; see
  [`hg_get.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hg.md).

- `text_hypergraph`:

  `"weights"`, `"documents"`, `"vocabulary"`, `"sentences"`; see
  [`hg_get.text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.text_hypergraph.md).

- `net_temporal_hypergraph`:

  `"memberships"`, `"edges"`, `"nodes"`.

- `net_hg_pairwise`
  ([`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)):

  `"edges"`, `"nodes"`.

- `net_hg_topics`
  ([`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)):

  `"topics"`, `"shares"`, `"words"`, `"documents"`, `"restarts"`,
  `"prevalence"`.

- `net_hg_mmsbm`
  ([`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md)):

  `"membership"`, `"nodes"`, `"affinity"`, `"restarts"`.

- `hg_classification`
  ([`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with `holdout`):

  `"predictions"`, `"accuracy"`, `"classes"`, `"confusion"`.

- `hg_communities`
  ([`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  on a hypergraph):

  `"medoid"`, `"partitions"`, `"runs"`, `"sizes"`, `"ami"`, `"ari"`,
  `"nmi"`, `"weights"`; see
  [`hg_get.hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hg_communities.md).

- `hypergraphs_community_comparison`
  ([`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md)):

  `"summary"`, `"similarity"`, `"sizes"`, `"quality"`.

- `hypergraphs_motifs`
  ([`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md)):

  `"test"`, `"draws"`.

- `net_hon`
  ([`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)):

  `"rules"`, `"nodes"`, `"pathways"`.

- `net_honem`
  ([`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md)):

  `"embeddings"`, `"variance"`.

- `net_hypa`
  ([`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) on
  sequences):

  `"anomalies"`, `"scores"`, `"over"`, `"under"`, `"pathways"`.

- `net_mogen`
  ([`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)):

  `"orders"`, `"transitions"`, `"paths"`, `"pathways"`.

- `net_markov_order` and `net_markov_order_group`
  ([`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)):

  `"orders"`, `"null"`.

- `net_path_dependence`
  ([`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)):

  `"contexts"`.

- `net_markov_stability`
  ([`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)):

  `"states"`, `"passage_time"`, `"stationary"`.

- `hypergraphs_bootstrap`
  ([`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)):

  `"edges"`.

- `hypergraphs_comparison`
  ([`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)):

  `"edges"`, `"global"`.

- `hypergraphs_memory_communities`
  ([`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  on a memory network):

  `"states"`, `"physical"`, `"modules"`, `"trials"`, `"first_order"`,
  `"codelength"`.

- `hypergraphs_summary`
  ([`summary()`](https://rdrr.io/r/base/summary.html) of a result):

  one table per part of the summary, named as printed.

- `simplicial_complex`
  ([`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)):

  `"simplices"`, `"f_vector"`, `"betti"`, `"degree"`, `"validation"`.

- `q_analysis`
  ([`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md)):

  `"q_levels"`, `"nodes"`.

- `persistent_homology`
  ([`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)):

  `"persistence"`, `"betti"`.

- `persistence_landscape`
  ([`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md)):

  `"landscape"`.

## Examples

``` r
hg <- hypergraph_window(list(s1 = c("a", "b", "a", "c")), window = 2L)
hg_get(hg)
#>   hyperedge size members weight
#> 1        h1    2    a, b      2
#> 2        h2    2    a, c      1
hg_get(hg, what = "nodes")
#>   node degree
#> 1    a      2
#> 2    b      1
#> 3    c      1

seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
hg_get(hon(seqs, max_order = 2), what = "nodes")
#>   id node
#> 1  1    a
#> 2  2    b
#> 3  3    c
#> 4  4    d
#> 5  5    x
```
