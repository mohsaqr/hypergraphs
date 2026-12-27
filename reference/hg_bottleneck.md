# Bottleneck distance between persistence diagrams

Computes the bottleneck distance between two persistence diagrams. The
distance is the minimum possible maximum displacement among all
matchings between the diagrams, allowing points to be matched to the
diagonal. Essential classes can be matched only to other essential
classes. The distance is `Inf` in any dimension in which the diagrams
contain different numbers of essential classes.

## Usage

``` r
hg_bottleneck(d1, d2, dimension = NULL, tol = .Machine$double.eps^0.5)
```

## Arguments

- d1, d2:

  Objects returned by
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
  or data frames with columns `dimension`, `birth`, and `death`. Other
  inputs raise a `hypergraphs_bad_input` error.

- dimension:

  Integer vector specifying the homology dimensions to compare. If
  `NULL`, all dimensions present in either diagram are compared.

- tol:

  Binary search tolerance, relative to the largest finite birth or death
  value in either diagram. Defaults to `.Machine$double.eps^0.5`.

## Value

A named numeric vector containing one bottleneck distance per homology
dimension. Each element is named `"dim_<k>"`, where `k` is the
dimension.

## Details

A class is treated as essential if its death value is `Inf` or `0`,
regardless of whether the input is an object returned by
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
or a data frame. In contrast,
[`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md)
treats only `death = Inf` as essential in data frame inputs and
interprets `death = 0` as a finite death. The two functions may
therefore treat classes with zero death values differently when given
data frames.

## See also

[`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md)

## Examples

``` r
d1 <- data.frame(dimension = 0L, birth = 0, death = 2)
d2 <- data.frame(dimension = 0L, birth = 0, death = 3)
hg_bottleneck(d1, d2)
#> dim_0 
#>     1 
```
