# Simplicial degree of nodes

Count the number of simplices of each dimension that contain each node
of a simplicial complex.

## Usage

``` r
hg_degree(sc, normalized = FALSE)
```

## Arguments

- sc:

  A `simplicial_complex` object returned by
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).

- normalized:

  Logical. If `TRUE`, divide each count by its maximum possible value.
  Defaults to `FALSE`.

## Value

A base `data.frame` with one row per node, ordered by decreasing
connectivity. The columns are `node`, one column for each simplex
dimension (`d0`, `d1`, ...), and `total`, which counts simplices of
dimension one or higher. The same table can be obtained with
`hg_get(sc, what = "degree")`.

## See also

[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
hg_degree(simplicial(adj))
#>   node d0 d1 d2 total
#> 1    b  1  3  2     5
#> 2    c  1  3  2     5
#> 3    a  1  2  1     3
#> 4    d  1  2  1     3
```
