# Select labeled seed nodes from hypergraph clusters

Select the `n` nodes with the highest stationary probability (`pi`)
under the hypergraph random walk in each cluster. These are the nodes
most frequently visited by the walk at stationarity. Ties are resolved
alphabetically by node name.

## Usage

``` r
hg_seeds(embedding, n = 5L)
```

## Arguments

- embedding:

  A data frame returned by `hg_cluster(what = "embedding")`, containing
  the columns `node`, `cluster` and `pi`.

- n:

  The number of seed nodes to select per cluster (default `5L`).
  Clusters with fewer than `n` nodes contribute all their nodes.

## Value

A named character vector of cluster labels, with the names identifying
the selected seed nodes. The vector can be passed directly to the
`labels` argument of
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).

## Details

The selected nodes can be used as labeled examples for label propagation
or classifier training with
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
pool <- hg_cluster(hg, k = 2, seed = 1, what = "embedding")
hg_seeds(pool, n = 1)
#>   cooking_2     space_1 
#> "Cluster 1" "Cluster 2" 
```
