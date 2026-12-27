# Extract tables from a simplicial complex

Extract tables from a simplicial complex

## Usage

``` r
# S3 method for class 'simplicial_complex'
hg_get(
  x,
  what = c("simplices", "f_vector", "betti", "degree", "validation"),
  ...,
  dimension = NULL,
  normalized = FALSE,
  top = NULL
)
```

## Arguments

- x:

  A `simplicial_complex` object returned by
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).

- what:

  Character string specifying the table to return:

  - `"simplices"` (default): individual simplices.

  - `"f_vector"`: face counts by dimension.

  - `"betti"`: Betti numbers by dimension.

  - `"degree"`: simplicial degrees for each node, as returned by
    [`hg_degree()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree.md).

  - `"validation"`: validation tests for a window complex constructed
    with `validate = TRUE`.

- ...:

  Unused. Unrecognized arguments raise an error of class
  `hypergraphs_bad_input`.

- dimension:

  Integer or `NULL`. For `what = "simplices"`, restricts the results to
  simplices of the specified dimension (`0` for vertices, `1` for edges,
  and `2` for triangles). For `what = "validation"`, restricts the
  results to sets of `dimension + 1` actions. Specifying a dimension for
  any other table raises an error of class `hypergraphs_bad_input`.

- normalized:

  Logical. For `what = "degree"`, whether to divide each count by its
  maximum possible value. Defaults to `FALSE`. Setting this argument to
  `TRUE` for any other table raises an error of class
  `hypergraphs_bad_input`.

- top:

  Integer or `NULL`. Maximum number of rows to return, applied after
  filtering by `dimension`. Defaults to `NULL`, which returns all rows.

## Value

A data frame whose rows and columns depend on `what`:

- `"simplices"`: one row per simplex, with columns `simplex` (simplex
  identifier), `dimension`, `size`, and `members` (comma-separated node
  names).

- `"f_vector"`: one row per dimension, with columns `dimension` and
  `count`.

- `"betti"`: one row per dimension, with columns `dimension` and
  `betti`. The Betti numbers count connected components, loops, voids,
  and their higher-dimensional counterparts.

- `"degree"`: one row per node, sorted by decreasing connectivity, with
  columns `node`, `d0`, `d1`, and so on, and `total`.

- `"validation"`: one row per tested set of actions, sorted by size,
  p-value, and then `z`. The columns are `members` (comma-separated
  action names), `size`, `count` (number of windows containing exactly
  these actions), `n_windows` (number of windows containing this many
  distinct actions), `expected` (mean count under the null model), `z`
  (difference between the observed and expected counts, expressed in
  null standard deviations), `p_value`, `p_adj` (p-value adjusted using
  the Benjamini-Hochberg procedure across `n_tests` possible sets),
  `n_tests`, and `significant`.

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
sc <- simplicial(adj, type = "clique")
hg_get(sc)
#>    simplex dimension size members
#> 1        1         0    1       c
#> 2        2         0    1       b
#> 3        3         1    2    b, c
#> 4        4         0    1       d
#> 5        5         1    2    b, d
#> 6        6         2    3 b, c, d
#> 7        7         1    2    c, d
#> 8        8         0    1       a
#> 9        9         1    2    a, b
#> 10      10         2    3 a, b, c
#> 11      11         1    2    a, c
hg_get(sc, what = "f_vector")
#>   dimension count
#> 1         0     4
#> 2         1     5
#> 3         2     2
```
