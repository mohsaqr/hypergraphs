# Random hypergraphs

Samples a hypergraph from one of four random models, chosen with `type`.

## Usage

``` r
random_hypergraph(
  type = c("uniform", "regular", "gnp", "sbm"),
  ...,
  seed = NULL
)
```

## Arguments

- type:

  The model: `"uniform"` (default), `"regular"`, `"gnp"` or `"sbm"`.

- ...:

  Supply arguments by name for the chosen model.

  **Fixed hyperedge size or fixed node degree**

  `n`

  :   Number of nodes, at least 1.

  `m`

  :   Number of hyperedges. The minimum is 0 for `"uniform"` and 1 for
      `"regular"`.

  `k`

  :   For `"uniform"`, nodes per edge (0 to `n`). For `"regular"`, edges
      per node (0 to `m`).

  `prob`

  :   Nonnegative sampling weights, one per node for `"uniform"` or per
      edge for `"regular"`. At least `k` weights must be positive.
      Weights must have a positive sum. `NULL` gives equal weights.

  **Independent incidences with `type = "gnp"`**

  `n`

  :   Number of nodes, at least 1.

  `p`

  :   Probability of each incidence, from 0 to 1.

  `m`

  :   Fixed number of hyperedges, at least 0. With `NULL` (default),
      draw this count from a Poisson distribution.

  `lambda`

  :   Nonnegative Poisson mean when `m` is omitted. `NULL` uses `n * p`.

  **Block model with `type = "sbm"`**

  `block_sizes`

  :   Positive integers giving the number of nodes per block.

  `n`

  :   Total nodes, at least 2. Must equal `sum(block_sizes)`, which is
      the default.

  `P`

  :   Symmetric matrix of pair probabilities between 0 and 1, with one
      row and column per block.

  `d`

  :   Hyperedge sizes of at least 2, recycled across sampled pairs. For
      variable sizes, supply nonnegative Poisson means instead.

  `variable_size`

  :   Keep fixed sizes (`FALSE`, default) or draw sizes as 2 plus a
      Poisson count with mean `d` (`TRUE`).

  `impurity`

  :   Number of added members to replace (default `0`).

  `absolute_purity`

  :   Restrict replacements to nodes outside the pair's blocks (`TRUE`,
      default).

- seed:

  Optional seed; the random number state of the caller is restored on
  exit.

## Value

A `net_hg` with binary incidence. For `"sbm"`,
`hg_get(x, what = "nodes")` has a `block` column with the planted block
of each node.

## Details

`"gnp"` is the Erdos–Renyi-style model: `n` nodes and `m` hyperedges,
with every incidence drawn independently as Bernoulli(`p`). If `m` is
omitted it is Poisson with mean `lambda`, or `n * p` when `lambda` is
also omitted. Empty and singleton hyperedges are retained, since they
are outcomes of the model.

`"uniform"` makes every hyperedge contain exactly `k` distinct nodes,
and `"regular"` makes every node belong to exactly `k` distinct
hyperedges. Sampling weights `prob` can be unequal.

`"sbm"` samples a graph stochastic block model and extends every sampled
pair of nodes to a hyperedge with further members from the blocks of the
pair; `impurity` of the added members can then be replaced by nodes
outside those blocks.

Each type takes its own arguments, given by name; an argument that the
chosen type does not take is an error.

## Conditions

`hypergraphs_bad_input` for an argument the chosen type does not take, a
required argument of the type left out, an argument given without a
name, or a count (`n`, `m`, `k`, `impurity`, `seed`) that is not one
whole number in range – fractions, `NA`, `Inf` and values beyond the
integer range are refused, never truncated.

## References

Marchette, D. J. (2021). HyperG: Hypergraphs in R. R package version
1.0.0.

## Examples

``` r
uniform <- random_hypergraph("uniform", n = 20, m = 8, k = 3, seed = 1)
hg_measures(uniform, what = "distribution", measure = "size")
#>   value n proportion ccdf
#> 1     3 8          1    1
regular <- random_hypergraph("regular", n = 20, m = 8, k = 2, seed = 1)
hg_measures(regular, what = "distribution", measure = "hyperdegree")
#>   value  n proportion ccdf
#> 1     2 20          1    1
bernoulli <- random_hypergraph("gnp", n = 20, m = 8, p = 0.2, seed = 1)
bernoulli
#> Hypergraph: 20 nodes, 8 hyperedges (sizes 1: 1, 2: 1, 3: 4, 4: 1, 5: 1)
#> Source: random gnp model
#>  hyperedge size              members
#>         h1    2              V6, V16
#>         h2    1                   V3
#>         h3    3         V5, V13, V18
#>         h4    3          V1, V7, V10
#>         h5    5 V3, V4, V8, V10, V14
#>         h6    4     V1, V9, V12, V19
#>         h7    3         V1, V14, V17
#>         h8    3         V9, V10, V13
blocks <- matrix(c(0.5, 0.05, 0.05, 0.5), 2, 2)
planted <- random_hypergraph("sbm", P = blocks, block_sizes = c(10, 10),
                             d = 3, seed = 1)
hg_get(planted, what = "nodes")
#>    node degree block
#> 1    V1      9     1
#> 2    V2      9     1
#> 3    V3     12     1
#> 4    V4      5     1
#> 5    V5      5     1
#> 6    V6      5     1
#> 7    V7      8     1
#> 8    V8      6     1
#> 9    V9      8     1
#> 10  V10      5     1
#> 11  V11      5     2
#> 12  V12      5     2
#> 13  V13      6     2
#> 14  V14     10     2
#> 15  V15     11     2
#> 16  V16     11     2
#> 17  V17      9     2
#> 18  V18      7     2
#> 19  V19     10     2
#> 20  V20     10     2
```
