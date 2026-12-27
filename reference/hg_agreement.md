# Measure agreement between two labelings of the same nodes

Compares two labelings, such as partitions returned by
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
or predictions returned by
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).
Labels are matched by node name, and only nodes present in both
labelings are compared.

## Usage

``` r
hg_agreement(
  x,
  y,
  what = c("summary", "table", "mapping"),
  method = "ari",
  node = NULL,
  label = NULL
)
```

## Arguments

- x, y:

  Labelings supplied as data frames with one row per node, a node
  identifier column (`node`, or `doc` in document tables) and a label
  column. By default, the first available label column is selected from
  `predicted`, `cluster`, `community`, `topic`, `block` and `label`, in
  that order. Nodes are matched by name, and nodes present in only one
  labeling are omitted.

  Fitted objects can also be supplied. The following tables are used to
  obtain a single label per node or document:

  - [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
    fitted to a hypergraph: the medoid partition (`what = "medoid"`).

  - [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md):
    the strongest community membership of each node (`what = "nodes"`).

  - [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md):
    the dominant topic of each document (`what = "documents"`).

  - [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md):
    the document table, with a corpus column selected using `label`.

- what:

  Type of result to return:

  `"summary"`

  :   A one-row summary of agreement (default).

  `"table"`

  :   A contingency table of the matched labels in long format.

  `"mapping"`

  :   For each label in `x`, identifies the label in `y` with which it
      shares the most nodes. This is useful for examining how individual
      groups or topics change after reweighting or changing the
      estimation method.

- method:

  Character vector specifying one or more measures of agreement that are
  invariant to permutations of the labels: `"ari"` (default), `"ami"` or
  `"nmi"`. Ignored when `what = "table"`.

- node, label:

  Character vectors specifying the node identifier and label columns,
  respectively. Supply a single column name if both labelings use the
  same name, or two column names corresponding to `x` and `y`, in that
  order.

  If `node = NULL` (default), the `node` column is used if available,
  otherwise `doc`. If `label = NULL` (default), the label column is
  selected using the order described above.

  For example,
  `hg_agreement(predictions, corpus, label = c("predicted", "year"))`
  compares predicted labels with the `year` column of the corpus.

## Value

A base `data.frame` whose columns depend on `what`.

For `what = "summary"`, a single row with the following columns:

- `n`:

  Number of nodes compared.

- `agreement`:

  Proportion of nodes with exactly matching labels.

- `aligned`:

  Number of nodes assigned to the most frequent label in `y` within
  their respective group in `x`. This is the sum of the `overlap` column
  returned by `what = "mapping"` and measures how many nodes remain with
  the best-matching group, regardless of label names.

- `ari`, `ami`, `nmi`:

  The agreement measures selected by `method`. If the labelings have
  only one node in common, these measures are undefined because they
  compare pairs of nodes. In this case, `NA` is returned for the
  requested measures and a `hypergraphs_undefined_statistic` warning is
  issued.

For `what = "table"`, one row per label pair, with columns:

- `label_x`:

  Label in `x`.

- `label_y`:

  Label in `y`.

- `n`:

  Number of nodes with this pair of labels.

For `what = "mapping"`, one row per label in `x`, in the natural order
of `label_x`, with columns:

- `label_x`:

  Label in `x`.

- `n`:

  Number of matched nodes with this label in `x`.

- `label_y`:

  Label in `y` sharing the most nodes with `label_x`.

- `overlap`:

  Number of nodes shared by the two labels.

- `share`:

  Proportion of nodes with `label_x` assigned to the best-matching label
  in `y`, calculated as `overlap / n`.

## Details

The agreement proportion (`agreement`) measures the fraction of nodes
with exactly matching labels. It is meaningful when both labelings use
the same set of labels, for example when comparing classifier
predictions with the clustering used to obtain its seed labels.

The adjusted Rand index (`ari`), adjusted mutual information (`ami`) and
normalized mutual information (`nmi`) measure agreement independently of
label names. These measures are appropriate when comparing labelings
with arbitrary labels, such as two independently obtained clusterings.
The legal-hypergraphs workflow uses AMI to select the medoid of repeated
Infomap partitions.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
topics <- hg_cluster(hg, k = 2, seed = 1)
fit <- hg_classify(hg, labels = c(cooking_1 = "Cluster 1",
                                  space_1 = "Cluster 2"))
hg_agreement(fit, topics)
#>   n agreement aligned ari
#> 1 4         1       4   1
hg_agreement(fit, topics, what = "table")
#>     label_x   label_y n
#> 1 Cluster 1 Cluster 1 2
#> 2 Cluster 2 Cluster 2 2
hg_agreement(fit, topics, what = "mapping")
#>     label_x n   label_y overlap share
#> 1 Cluster 1 2 Cluster 1       2     1
#> 2 Cluster 2 2 Cluster 2       2     1
# a labeling read from any table: name its label column
known <- data.frame(doc = c("cooking_1", "space_2"),
                    theme = c("cooking", "space"))
hg_agreement(topics, known, label = c("cluster", "theme"), what = "table")
#>     label_x label_y n
#> 1 Cluster 1 cooking 1
#> 2 Cluster 2   space 1
```
