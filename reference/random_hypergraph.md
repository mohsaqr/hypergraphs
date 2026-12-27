# Generate random hypergraphs

Generates a random hypergraph using one of four models, selected by
`type`.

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

  Random hypergraph model. One of `"uniform"` (default), `"regular"`,
  `"gnp"` or `"sbm"`.

- ...:

  Named arguments for the selected model, as described below.

  **Fixed hyperedge size or fixed node degree (`"uniform"` and
  `"regular"`)**

  `n`

  :   Number of nodes, at least 1.

  `m`

  :   Number of hyperedges, at least 0 for `"uniform"` and at least 1
      for `"regular"`.

  `k`

  :   Number of nodes per hyperedge for `"uniform"` (0 to `n`), or
      number of hyperedges per node for `"regular"` (0 to `m`).

  `prob`

  :   Nonnegative sampling weights, one per node for `"uniform"` or one
      per hyperedge for `"regular"`. At least `k` weights must be
      positive, and their sum must be positive. Use `NULL` for equal
      sampling weights.

  **Independent incidences (`"gnp"`)**

  `n`

  :   Number of nodes, at least 1.

  `p`

  :   Probability of each node-hyperedge incidence, between 0 and 1.

  `m`

  :   Fixed number of hyperedges, at least 0. If `NULL` (default), the
      number is drawn from a Poisson distribution.

  `lambda`

  :   Nonnegative mean of the Poisson distribution used when `m` is
      omitted. If `NULL`, the mean is `n * p`.

  **Stochastic block model (`"sbm"`)**

  `block_sizes`

  :   Positive integers specifying the number of nodes in each block.

  `n`

  :   Total number of nodes, at least 2. Must equal `sum(block_sizes)`,
      which is also the default.

  `P`

  :   Symmetric matrix of pair-sampling probabilities between 0 and 1,
      with one row and column per block.

  `d`

  :   Hyperedge sizes of at least 2, recycled across sampled pairs. If
      `variable_size = TRUE`, specifies nonnegative Poisson means
      instead.

  `variable_size`

  :   Logical. If `FALSE` (default), use the fixed hyperedge sizes
      specified by `d`. If `TRUE`, draw each hyperedge size as 2 plus a
      Poisson random variable with mean `d`.

  `impurity`

  :   Number of additional hyperedge members to replace. Defaults to
      `0`.

  `absolute_purity`

  :   Logical. If `TRUE` (default), replacement nodes must belong to
      blocks other than those of the original pair.

- seed:

  Optional random seed. The caller's random number generator state is
  restored on exit.

## Value

A hypergraph of class `net_hg` with binary incidence. For the `"sbm"`
model, the node data returned by `hg_get(x, what = "nodes")` include a
`block` column identifying the planted block of each node.

## Details

The `"uniform"` model generates hyperedges containing exactly `k`
distinct nodes. The `"regular"` model assigns each node to exactly `k`
distinct hyperedges. Both models support unequal sampling weights
through `prob`.

The `"gnp"` model is an Erdos–Renyi-style model with `n` nodes and `m`
hyperedges. Each possible node-hyperedge incidence is sampled
independently with probability `p`. If `m` is omitted, the number of
hyperedges is drawn from a Poisson distribution with mean `lambda`,
which defaults to `n * p`. Empty and singleton hyperedges are retained
as valid outcomes of the model.

The `"sbm"` model first generates a graph using a stochastic block
model. Each sampled pair of nodes is then extended to a hyperedge by
adding nodes from the blocks to which the pair belongs. The `impurity`
argument controls how many of these additional nodes are replaced,
allowing the inclusion of nodes from outside those blocks.

Each model accepts its own set of named arguments. Arguments that are
not supported by the selected model cause an error.

## Conditions

An error of class `hypergraphs_bad_input` is raised if an argument is
unsupported by the selected model, a required argument is missing, or an
argument is supplied without a name.

The integer-valued arguments `n`, `m`, `k`, `impurity` and `seed` must
each be a single whole number within the permitted range. Fractional
values, `NA`, `Inf` and values outside the integer range are rejected
rather than truncated.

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
