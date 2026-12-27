# Construct a hypergraph from network cliques

`hypergraph(type = "cliques")` and its shorthand,
`hypergraph_cliques()`, construct a hypergraph from a pairwise network
by converting cliques of size k, with k \>= 3, into hyperedges of size
k. Each clique is included independently with probability `p`. The
original pairwise edges can also be retained as hyperedges of size 2.
The resulting hypergraph can be used for higher-order network analysis.

## Usage

``` r
hypergraph_cliques(
  net,
  p = 1,
  type = c("clique", "vr", "rips"),
  include_pairwise = TRUE,
  max_size = 3L,
  threshold = 0,
  seed = NULL
)

# S3 method for class 'net_hg'
print(x, n = 10L, ...)

# S3 method for class 'net_hg'
summary(object, ...)
```

## Arguments

- net:

  An object of class `netobject`, `cograph_network`, `tna`, or
  `simplicial_complex`, or a numeric adjacency or weight matrix (either
  dense or a sparse `Matrix` object). Directed networks are symmetrized
  during clique enumeration.

- p:

  Probability that a clique of size k \>= 3 is included as a hyperedge
  of size k. Must be between 0 and 1, inclusive. Default `1`, which
  includes every enumerated clique.

- type:

  Method for enumerating hyperedges. The default, `"clique"`, converts
  cliques in the binarized adjacency matrix into hyperedges. Metric
  Vietoris-Rips construction is **not implemented**. Although `"vr"` and
  `"rips"` are accepted by
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html), both raise an
  error rather than falling back to `"clique"`.

- include_pairwise:

  Logical. Whether to retain the original pairwise edges as hyperedges
  of size 2. Default `TRUE`. Set to `FALSE` to construct a hypergraph
  containing only higher-order hyperedges of size 3 or greater.

- max_size:

  A single whole number greater than or equal to 2 specifying the
  maximum hyperedge size. Default `3L`, which includes only triangles as
  higher-order hyperedges. A value of `4L` also includes cliques of size
  4, and so on. Fractional values are rejected rather than truncated.

- threshold:

  Numeric edge weight cutoff used to binarize the adjacency matrix
  before enumerating cliques. Default `0`, which treats any non-zero
  weight as an edge.

- seed:

  Optional integer seed for reproducible Bernoulli sampling when
  `0 < p < 1`.

- x:

  A `net_hg` object (for `print`).

- n:

  Number of rows of the default table to print. Default `10`.

- ...:

  Additional arguments (ignored).

- object:

  A `net_hg` object (for `summary`).

## Value

An object of class `net_hg` with
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods. An
out-of-range argument or an unsupported input class raises a
`hypergraphs_bad_input` error.

By default,
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns one row per hyperedge, with hyperedges named `h1`, `h2`, and so
on. Use `what = "nodes"` to retrieve the nodes or `what = "memberships"`
to retrieve the node-hyperedge pairs. Use
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
to obtain the distribution of hyperedge sizes.

The input `x` invisibly.

A data.frame, one row per node: `node`, `degree` (the number of
hyperedges the node belongs to), returned invisibly. The printed summary
gives the number of nodes, of hyperedges and of distinct sets of nodes
among them, and the mean and largest size: `summary(x)` prints the
summary and nothing else; assign the result to keep the table.

## Details

Cliques of size 3 or greater are enumerated using
[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).
For each clique, an independent Bernoulli trial with probability `p`
determines whether it is included as a hyperedge of the same size. When
`include_pairwise = TRUE`, all original pairwise edges are retained,
regardless of `p`. The resulting hypergraph therefore combines the
original pairwise structure with the sampled higher-order interactions.

Two limiting cases are:

- `p = 0` and `include_pairwise = TRUE` reproduce the original pairwise
  network as a hypergraph containing only hyperedges of size 2.

- `p = 1` and `include_pairwise = FALSE` produce a hypergraph containing
  all enumerated cliques of size 3 or greater, without any hyperedges of
  size 2.

## See also

[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
for the underlying clique enumeration.

## Examples

``` r
set.seed(1)
people <- c("A", "B", "C", "D", "E", "F", "G", "H")
adj <- matrix(stats::rbinom(64, 1, 0.5), 8, 8,
              dimnames = list(people, people))
diag(adj) <- 0
adj <- (adj + t(adj)) > 0
hg <- hypergraph_cliques(adj, p = 1, max_size = 3L)
print(hg)
#> Hypergraph: 8 nodes, 51 hyperedges (sizes 2: 23, 3: 28)
#> Source: network cliques (p = 1.00, include_pairwise = TRUE, max_size = 3)
#>  hyperedge size members
#>         h1    2    C, E
#>         h2    2    A, C
#>         h3    2    A, D
#>         h4    2    D, E
#>         h5    2    C, D
#>         h6    2    A, B
#>         h7    2    B, E
#>         h8    2    B, C
#>         h9    2    B, H
#>        h10    2    D, H
#> ... 41 more rows
summary(hg)
#> Hypergraph summary
#>   Nodes:         8
#>   Hyperedges:    51
#>   Distinct sets: 51
#>   Mean size:     2.55
#>   Max size:      3
```
