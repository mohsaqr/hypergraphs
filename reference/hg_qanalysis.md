# Q-analysis of a simplicial complex

Examines the connectivity of a simplicial complex at different
q-connectivity levels. Two maximal simplices are directly q-connected if
they share a face of dimension at least q. The analysis determines the
number of q-connected components at each level and the highest level
attained by each node.

## Usage

``` r
hg_qanalysis(sc)
```

## Arguments

- sc:

  A `simplicial_complex` object returned by
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).

## Value

A `q_analysis` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the number of q-connected components at each level
(`what = "q_levels"`, the default) or the highest q-connectivity level
of each node (`what = "nodes"`).

## See also

[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
hg_get(hg_qanalysis(simplicial(adj)))
#>   q components
#> 1 2          2
#> 2 1          1
#> 3 0          1
```
