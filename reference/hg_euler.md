# Euler characteristic of a simplicial complex

Computes the Euler characteristic as the alternating sum of the numbers
of simplices in each dimension: \\\chi = \sum_k (-1)^k f_k\\, where
\\f_k\\ is the number of k-dimensional simplices. By the Euler-Poincare
theorem, this is also equal to the alternating sum of the Betti numbers.

## Usage

``` r
hg_euler(sc)
```

## Arguments

- sc:

  A `simplicial_complex` object returned by
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).

## Value

A single integer giving the Euler characteristic.

## See also

[`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md)

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
hg_euler(simplicial(adj))
#> [1] 1
```
