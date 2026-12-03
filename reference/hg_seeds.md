# Seed labels from a clustering, for spreading or training

The seeds of a cluster are its `n` nodes with the highest stationary
probability `pi` under the hypergraph random walk (Zhou et al. 2007;
Hayashi et al. 2020), the members the walk visits most often. Ties are
broken alphabetically by node name. The seeds serve as the labeled
examples that
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
takes.

## Usage

``` r
hg_seeds(embedding, n = 5L)
```

## Arguments

- embedding:

  The data.frame from `hg_cluster(what = "embedding")`, with columns
  `node`, `cluster` and `pi`.

- n:

  Seeds per cluster (default `5L`); clusters smaller than `n` contribute
  all their nodes.

## Value

A named character vector, the cluster label of each seed named by the
seed node, in the form the `labels` argument of
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
takes.

## References

Zhou, D., Huang, J., & Scholkopf, B. (2007). Learning with hypergraphs:
Clustering, classification, and embedding. *NeurIPS 19*.
[doi:10.7551/mitpress/7503.003.0205](https://doi.org/10.7551/mitpress/7503.003.0205)

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *CIKM 2020*, 495-504.
[doi:10.1145/3340531.3412034](https://doi.org/10.1145/3340531.3412034)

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
