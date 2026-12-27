# Wasserstein distance between persistence diagrams

Computes the finite-order Wasserstein distance between persistence
diagrams. For order \\q\\, the distance is the \\q\\-th root of the
minimum sum of matching costs raised to the power \\q\\, taken over all
bijections between diagram points augmented with copies of the diagonal.
Point-to-point costs are measured using an \\L_p\\ ground metric. The
default, `internal_p = Inf`, corresponds to the \\L\_\infty\\ convention
used by GUDHI.

## Usage

``` r
hg_wasserstein(d1, d2, dimension = NULL, order = 1, internal_p = Inf)
```

## Arguments

- d1, d2:

  `persistent_homology` objects returned by
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
  or data frames with columns `dimension`, `birth`, and `death`. Birth
  values must be finite; death values may be finite or `Inf`. Invalid
  diagrams raise `hypergraphs_bad_input`.

- dimension:

  Integer vector specifying the homological dimensions to compare. The
  default, `NULL`, compares all dimensions present in either diagram.

- order:

  Finite numeric value greater than or equal to one, specifying the
  Wasserstein order. Common choices are `1` and `2`.

- internal_p:

  Numeric value greater than or equal to one, specifying the order of
  the ground metric. The default is `Inf`.

## Value

A named numeric vector containing one distance per requested dimension,
with names of the form `"dim_<k>"`.

## Details

Finite points can be matched to the diagonal, whereas essential classes
can only be matched to other essential classes. If the diagrams contain
different numbers of essential classes in a given dimension, the
distance for that dimension is `Inf`.

Objects returned by
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
identify essential classes internally: `death = Inf` in Vietoris–Rips
mode and `death = 0` in clique mode or for a window complex. In a data
frame, essential classes must have `death = Inf`; a death value of zero
is treated as finite.

The finite assignment problem is solved exactly using a native
implementation of the Hungarian algorithm. No optional optimization
package is required. Coordinates are rescaled before computing distances
to prevent overflow for large orders or wide coordinate ranges.

## Examples

``` r
d1 <- data.frame(dimension = 0L, birth = 0, death = 2)
d2 <- data.frame(dimension = 0L, birth = 0, death = 3)
hg_wasserstein(d1, d2)
#> dim_0 
#>     1 
```
