# Extract tidy tables from a temporal hypergraph

Extract tidy tables from a temporal hypergraph

## Usage

``` r
# S3 method for class 'net_temporal_hypergraph'
hg_get(x, what = c("memberships", "edges", "nodes"), ..., top = NULL)
```

## Arguments

- x:

  A temporal hypergraph created by
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- what:

  Character string specifying the table to extract:

  `"memberships"`

  :   One row per node membership spell in a hyperedge, with columns
      `node`, `edge`, `start`, `end`, and `weight`. This is the default.

  `"edges"`

  :   One row per hyperedge, including its temporal information and
      attributes (`edge`, `start`, `end`, and any additional attribute
      columns).

  `"nodes"`

  :   One row per node in the node universe, with its entry time (`node`
      and `start`).

  All times are expressed on the hypergraph's time scale.

- ...:

  Must be empty. Unrecognized arguments raise a `hypergraphs_bad_input`
  error.

- top:

  Integer specifying the maximum number of rows to return. The default,
  `NULL`, returns all rows.

## Value

A base R `data.frame`.

## Examples

``` r
seats <- data.frame(
  case = c("A", "A", "A", "B", "B", "B"),
  arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
  constituted = c(1, 1, 1, 2, 2, 2), concluded = c(4, 4, 4, 5, 5, 5)
)
thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                           start = "constituted", end = "concluded")
hg_get(thg)
#>   node edge start end weight
#> 1   p1    A     1   4      1
#> 2   a1    A     1   4      1
#> 3   a2    A     1   4      1
#> 4   p2    B     2   5      1
#> 5   a1    B     2   5      1
#> 6   a3    B     2   5      1
hg_get(thg, what = "edges")
#>   edge start end
#> 1    A     1   4
#> 2    B     2   5
```
