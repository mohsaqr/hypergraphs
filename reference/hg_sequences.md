# Construct actor-level state sequences from documents

Convert document-level state assignments into a long-format event table
suitable for memory-network analysis. States can be obtained from a
clustering, a mixed-membership topic model or an existing column of the
documents table.

## Usage

``` r
hg_sequences(hg, clusters = NULL, actor, order_by, state = NULL, topics = NULL)
```

## Arguments

- hg:

  A
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  object, or any `net_hg` object with a documents table accessible
  through `hg_get(hg, what = "documents")`.

- clusters:

  A partition of the documents, such as that returned by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md):
  a `data.frame` with one row per node, a `node` column containing
  document identifiers and a state column. The state column is named
  `"cluster"` by default or specified by `state`. If `NULL` (the
  default), states are taken from the documents table unless `topics` is
  supplied. When using the documents table, `state` must be specified.

- actor:

  Name of the column in the documents table that identifies sequences,
  such as an author, participant, course or year. One sequence is
  constructed for each distinct value.

- order_by:

  Name of the column in the documents table that determines the order of
  documents within each sequence, such as a turn number, index, date or
  timestamp. Any values that
  [`order()`](https://rdrr.io/r/base/order.html) can sort are accepted.
  The original values are retained in the `time` column.

- state:

  Name of the column containing document states. If `clusters` is
  supplied, this refers to a column of `clusters` and defaults to
  `"cluster"`. If states are taken from the documents table, this refers
  to a column of that table and has no default.

- topics:

  A mixed-membership topic model of `hg` fitted by
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md).
  Each document is assigned its main topic, defined as the topic with
  the largest share in `hg_get(topics, what = "documents")`. Supply
  `topics` instead of `clusters` and `state`. A model fitted to a
  different corpus raises `hypergraphs_bad_input`.

## Value

A base `data.frame` with one row per document of `hg`, sorted by `actor`
and then by `time`, with the following columns:

- actor:

  Character. Sequence identifier obtained from the column specified by
  `actor`.

- time:

  Value of the column specified by `order_by`, preserving its original
  type. For example, numeric values remain numeric and `Date` values
  remain dates.

- action:

  Character. Document state obtained from the supplied partition, the
  main topic of the supplied topic model or the specified column of the
  documents table.

## Details

`hg_sequences()` combines state assignments with document metadata,
groups documents by actor and orders them within each group. The result
contains one row per document and three columns: `actor`, `time` and
`action`.

The resulting table can be used directly with
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md),
[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
and
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md).
For example:

    seqs <- hg_sequences(hg, topics, actor = "student", order_by = "turn")
    hon(seqs, action = "action", actor = "actor", time = "time")

The output column names are fixed. When passing the table to these
functions, specify the `action`, `actor` and `time` arguments
explicitly. Column roles are not inferred from their names. Omitting
`actor = "actor"` combines documents from all actors into a single
sequence.

This function provides a direct way to use document states in
memory-network analysis without manually constructing a sequence table.
Pathway tables extracted with `hg_get(x, what = "pathways")` connect
memory-network representations to other hypergraph representations,
while
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
constructs hypergraphs from sequences.

## Conditions

A `hypergraphs_bad_input` error is raised if:

- `hg` is not a hypergraph or has no documents table.

- `actor`, `order_by` or `state` identifies a nonexistent column in the
  corresponding table.

- `clusters` has no `node` column or assigns more than one state to a
  document.

- Any document in `hg` has no corresponding row in `clusters`.

- Any actor, time or state value is `NA`. Missing values are rejected to
  prevent sequences from being silently shortened.

- `topics` was fitted to a different corpus.

## See also

[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
for obtaining document partitions,
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) and
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
for analyzing state sequences, and
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
for constructing hypergraphs from sequences.

## Examples

``` r
posts <- data.frame(
  student = rep(c("ana", "bo"), each = 4),
  turn = rep(1:4, times = 2),
  phase = rep(c("early", "early", "late", "late"), times = 2),
  text = c(
    "simmer the soup with onions and carrots",
    "this soup recipe needs salt on a cold night",
    "the telescope revealed a distant galaxy and stars",
    "astronomers aimed the telescope at the stars all night",
    "a galaxy of stars seen through the telescope",
    "salt and onions make the soup",
    "the soup simmered all night with carrots",
    "astronomers watched the distant galaxy"
  ),
  stringsAsFactors = FALSE
)
hg <- text_hypergraph(posts, column = "text",
                      stop_words = c("the", "with", "and", "a", "this",
                                     "at", "on", "all", "of", "through"))
topics <- hg_cluster(hg, k = 2, seed = 1)
hg_sequences(hg, topics, actor = "student", order_by = "turn")
#>   actor time    action
#> 1   ana    1 Cluster 1
#> 2   ana    2 Cluster 1
#> 3   ana    3 Cluster 2
#> 4   ana    4 Cluster 2
#> 5    bo    1 Cluster 2
#> 6    bo    2 Cluster 1
#> 7    bo    3 Cluster 1
#> 8    bo    4 Cluster 2

# A state that is already a column of the corpus needs no clustering.
hg_sequences(hg, actor = "student", order_by = "turn", state = "phase")
#>   actor time action
#> 1   ana    1  early
#> 2   ana    2  early
#> 3   ana    3   late
#> 4   ana    4   late
#> 5    bo    1  early
#> 6    bo    2  early
#> 7    bo    3   late
#> 8    bo    4   late

# Into the memory family: every memory verb reads the long table.
seqs <- hg_sequences(hg, topics, actor = "student", order_by = "turn")
hon(seqs, action = "action", actor = "actor", time = "time", max_order = 2L)
#> Higher-order network: 2 states, 2 nodes, 4 rules
#>   (highest order 1, min_freq 1, 2 sequences)
#>                    path      from        to count probability from_order
#>  Cluster 1 -> Cluster 1 Cluster 1 Cluster 1     2         0.5          1
#>  Cluster 1 -> Cluster 2 Cluster 1 Cluster 2     2         0.5          1
#>  Cluster 2 -> Cluster 1 Cluster 2 Cluster 1     1         0.5          1
#>  Cluster 2 -> Cluster 2 Cluster 2 Cluster 2     1         0.5          1
#>  to_order
#>         1
#>         1
#>         1
#>         1
```
