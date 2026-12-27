# Extract tables from a q-analysis

Extract tables from a q-analysis

## Usage

``` r
# S3 method for class 'q_analysis'
hg_get(x, what = c("q_levels", "nodes"), ..., top = NULL)
```

## Arguments

- x:

  A `q_analysis` object returned by
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md).

- what:

  Character string specifying the table to return: `"q_levels"`
  (default) for the number of q-connected components at each q-level, or
  `"nodes"` for the highest q-level associated with each node.

- ...:

  Unused. Unrecognized arguments raise an error of class
  `hypergraphs_bad_input`.

- top:

  Integer or `NULL`. Maximum number of rows to return. Defaults to
  `NULL`, which returns all rows.

## Value

A data frame. For `what = "q_levels"`, returns one row per q-level, with
columns `q` and `components`. For `what = "nodes"`, returns one row per
node, with columns `node` and `max_q`.

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
qa <- hg_qanalysis(simplicial(adj, type = "clique"))
hg_get(qa)
#>   q components
#> 1 2          2
#> 2 1          1
#> 3 0          1
hg_get(qa, what = "nodes")
#>   node max_q
#> 1    a     2
#> 2    b     2
#> 3    c     2
#> 4    d     2
```
