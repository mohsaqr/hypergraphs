# Transductive label spreading on a hypergraph

Performs semi-supervised classification of hypergraph nodes by
propagating known class labels through the hypergraph. Given labels for
a subset of nodes, the regularized label-spreading method computes the
class scores `F = (1 - xi) * (I - xi * S)^{-1} Y`, where `S = I - L` is
the normalized similarity operator derived from the chosen Laplacian and
`Y` is the label indicator matrix. Each node is assigned the class with
the highest score.

## Usage

``` r
hg_classify(
  hg,
  labels,
  xi = 0.99,
  type = c("zhou", "random_walk"),
  normalization = c("none", "class_mass"),
  edge_weights = NULL,
  holdout = NULL,
  seed = NULL
)
```

## Arguments

- hg:

  A hypergraph created with
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  or any `net_hg` object from the hypergraphs package.

- labels:

  Known class labels, specified in one of the following forms:

  - A named character vector whose names are node identifiers (document
    identifiers when `nodes = "doc"`) and whose values are class labels.
    A name that is no node of the hypergraph raises
    `hypergraphs_bad_input`.

  - An unnamed vector with one label per node, in the order of the
    nodes, with `NA` for a node whose label is unknown.

  - A tidy `data.frame` with a `node` column and a `label`, `cluster` or
    `predicted` column containing class labels.

  - The name of a column in the hypergraph's document table.
    [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
    populates this table with additional columns from the input,
    allowing labels to be specified, for example, as
    `labels = "period"`.

- xi:

  Numeric value in `(0, 1)` specifying the label-spreading coefficient.
  Defaults to `0.99`. Larger values give greater weight to the
  hypergraph structure relative to the initial labels.

- type:

  Character string specifying the Laplacian formulation. Either `"zhou"`
  (default) for the normalized Laplacian based on binary incidence, or
  `"random_walk"` for the random-walk Laplacian based on edge-dependent
  vertex weights.

- normalization:

  Decision rule used to assign class labels from the propagated scores:

  - `"none"` (the default): assign each node the class with the highest
    unadjusted score.

  - `"class_mass"`: divide the scores for each class by their total
    across all nodes before assigning the class with the highest
    adjusted score.

  The `"class_mass"` method assumes equal class priors and computes
  class score totals over all nodes, rather than weighting classes by
  their prior probabilities and computing totals over unlabeled nodes
  only. This option is useful when the known labels are unevenly
  distributed across classes, as the unadjusted decision rule may
  otherwise assign every node to the majority class.

- edge_weights:

  A positive number (recycled across hyperedges), a numeric vector of
  positive hyperedge weights of length `hg$n_hyperedges`, or `NULL`
  (default). For hypergraphs constructed with
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  the window counts are used by default for both formulations.
  Otherwise, the default depends on `type`: for `"zhou"`, all weights
  are one; for `"random_walk"`, each weight is one plus the population
  standard deviation of the nonzero vertex weights within the
  corresponding hyperedge. For binary incidence, this also gives unit
  weights.

- holdout:

  Proportion of known labels to withhold for evaluation. If `NULL` (the
  default), all supplied labels are used and the predictions are
  returned. A numeric value in `(0, 1)` withholds that proportion of
  labels within each class and predicts them using the remaining labels.
  The number withheld in a class is `round(holdout * n)` of its `n`
  labels, at least one and at most `n - 1`, so in a small class the
  share withheld differs from `holdout`, and a class with one label
  keeps it; the printed output gives the share that was withheld. The
  result is an
  [hg_classification](https://pak.dynasite.org/hypergraphs/reference/hg_get.hg_classification.md)
  object whose printed output includes held-out accuracy and balanced
  accuracy.

- seed:

  A whole number that seeds the selection of held-out labels, or `NULL`
  (the default) to draw that number from the current random number
  stream, so that a session seeded with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) withholds the same
  labels each time. Used only with `holdout`. With a seed supplied, the
  caller's random number stream is restored after sampling. With `NULL`
  it moves on by one draw.

## Value

A base `data.frame` with one row per node and columns `node`, `label`
(the given class label, or `NA` if unknown), `predicted`, `score` and
`margin`.

If `holdout` is supplied, an `hg_classification` object containing the
same table, with the true labels in `label` and additional columns
`split` and `correct`. `split` is `"train"` for a label used in the fit,
`"test"` for a withheld label and `"unlabeled"` for a node without a
label. `correct` indicates whether the prediction for a withheld label
is right, and is `NA` in the other rows. Evaluation results can be
retrieved with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
using `what = "accuracy"`, `"classes"` or `"confusion"`.

## Details

In a text hypergraph, documents can be represented as hyperedges
connecting words, or words as hyperedges connecting documents. In either
representation, label spreading can classify unlabeled nodes using
labels supplied for a small subset of nodes.

The result contains one row per node, with its given and predicted class
labels.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
hg_classify(hg, labels = c(cooking_1 = "cooking", space_1 = "space"))
#>        node   label predicted     score      margin
#> 1 cooking_1 cooking   cooking 0.2665654 0.082276891
#> 2 cooking_2    <NA>   cooking 0.2538871 0.009941802
#> 3   space_1   space     space 0.3016056 0.117317071
#> 4   space_2    <NA>     space 0.2663331 0.072737125
```
