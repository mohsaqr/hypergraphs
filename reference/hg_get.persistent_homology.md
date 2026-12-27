# Extract tables from a persistent homology result

Extract tables from a persistent homology result

## Usage

``` r
# S3 method for class 'persistent_homology'
hg_get(
  x,
  what = c("persistence", "betti"),
  ...,
  dimension = NULL,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `persistent_homology` object returned by
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md).

- what:

  The table to extract: `"persistence"` (the default) for the
  persistence diagram, or `"betti"` for the Betti curves across the
  filtration.

- ...:

  Unused. Unknown arguments raise `hypergraphs_bad_input`.

- dimension:

  Integer specifying the homological dimension to retain, or `NULL` to
  retain all dimensions.

- sort_by:

  The order of features in the persistence diagram. The default, `NULL`,
  preserves the construction order. Use `"persistence"` to place the
  longest-lived features first. Only applicable when
  `what = "persistence"`.

- top:

  Integer specifying the maximum number of rows to return. Applied after
  filtering and sorting, so it can be combined with `sort_by` to select
  the longest-lived features. The default, `NULL`, returns all remaining
  rows.

## Value

A data frame whose structure depends on `what`:

- `"persistence"`:

  One row per feature, with columns `dimension`, `birth`, `death`, and
  `persistence`.

- `"betti"`:

  One row per filtration threshold and homological dimension, with
  columns `threshold`, `dimension`, and `betti`.

## Examples

``` r
set.seed(1)
w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
w <- (w + t(w)) / 2
diag(w) <- 0
ph <- hg_homology(w, n_steps = 10)
hg_get(ph, sort_by = "persistence")
#>   dimension     birth     death persistence
#> 1         0 0.7427237 0.0000000  0.74272370
#> 2         0 0.7427237 0.5838612  0.15886254
#> 3         1 0.5170309 0.3655044  0.15152644
#> 4         0 0.7427237 0.6583996  0.08432412
#> 5         0 0.7427237 0.6902349  0.05248880
#> 6         0 0.7427237 0.7162022  0.02652146
#> 7         1 0.6441215 0.6299381  0.01418338
hg_get(ph, what = "betti", dimension = 0)
#>      threshold dimension betti
#> 1  0.742723701         0     5
#> 2  0.661024094         0     3
#> 3  0.579324487         0     1
#> 4  0.497624880         0     1
#> 5  0.415925273         0     1
#> 6  0.334225665         0     1
#> 7  0.252526058         0     1
#> 8  0.170826451         0     1
#> 9  0.089126844         0     1
#> 10 0.007427237         0     1
```
