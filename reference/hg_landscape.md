# Persistence landscape of a persistence diagram

Computes the persistence landscape for a selected homology dimension.
Each birth-death pair \\(b, d)\\ defines a tent function \\\max(0,
\min(t - b, d - t))\\. At each filtration value \\t\\, the k-th
landscape level is the k-th largest value of these functions. Essential
classes (those that never die) are excluded.

## Usage

``` r
hg_landscape(ph, k_max = 5L, dimension = 1L, t_grid = NULL)
```

## Arguments

- ph:

  An object returned by
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
  or a data frame with columns `dimension`, `birth`, and `death`.

- k_max:

  Maximum landscape level to compute. Defaults to `5`.

- dimension:

  Homology dimension to use. Defaults to `1`.

- t_grid:

  Numeric vector of evaluation points. If `NULL`, a grid of 200 points
  spanning the birth-death pairs is used.

## Value

A `persistence_landscape` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
with `what = "landscape"` to extract the landscape, with one row per
landscape level and grid point.

## See also

[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)

## Examples

``` r
set.seed(1)
w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
w <- (w + t(w)) / 2
diag(w) <- 0
pl <- hg_landscape(hg_homology(w, n_steps = 10), dimension = 0)
hg_get(pl, k = 1, top = 5)
#>   k         t        value
#> 1 1 0.5838612 0.0000000000
#> 2 1 0.5846595 0.0007983042
#> 3 1 0.5854578 0.0015966085
#> 4 1 0.5862561 0.0023949127
#> 5 1 0.5870544 0.0031932170
```
