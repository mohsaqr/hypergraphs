# Persistent homology of a weighted network or distance matrix

Computes persistent homology for a weighted clique filtration of a
similarity matrix (`type = "clique"`), adding the strongest edges first,
or a Vietoris-Rips filtration of a distance matrix (`type = "vr"`).
Homology classes, such as connected components, loops, and voids, are
tracked throughout the filtration. Birth and death simplices are paired
by exact boundary matrix reduction over Z/2.

## Usage

``` r
hg_homology(x, n_steps = 20L, max_dim = 3L, type = "clique", max_scale = NULL)
```

## Arguments

- x:

  A square matrix; a network object containing such a matrix
  (`netobject` or `tna`); a set of points for `type = "vr"` (see
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md));
  a `simplicial_complex` constructed with `type = "vr"`; a window
  complex constructed with `simplicial(type = "window")`; or the
  simplicial closure of a hypergraph constructed with
  `simplicial(type = "hypergraph")`. For a Vietoris-Rips complex, the
  stored filtration is used unchanged.

  For a window complex, a count filtration is used. At threshold `t`,
  the complex contains all sets of actions observed in at least `t`
  windows and their faces. A homology class is born at the count at
  which it first appears and dies at a lower count. The `birth` and
  `death` values in the persistence diagram and the `threshold` values
  in the Betti curves are therefore counts. The `n_steps` argument is
  ignored because every observed count is used as a threshold. As in
  clique mode, essential classes (those that never die) have `death = 0`
  and `persistence = birth`. Every row of the Betti curve, including the
  last, counts the homology classes over Z/2 that are alive at the
  corresponding threshold in the complex truncated at `max_dim`.

  The count filtration for a hypergraph closure is defined in the same
  way, using hyperedge counts instead of window counts.

- n_steps:

  Number of grid points used to report the Betti curves. Defaults to
  `20`. The persistence diagram is computed exactly, independently of
  this argument.

- max_dim:

  Maximum simplex dimension to include. Defaults to `3`.

- type:

  Filtration type: `"clique"` (the default) or `"vr"` (equivalently,
  `"rips"`).

- max_scale:

  Maximum edge length admitted to the Vietoris-Rips filtration
  (`type = "vr"`). If `NULL`, the largest distance is used.

## Value

A `persistent_homology` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the persistence diagram (`what = "persistence"`, the default)
or the Betti curves (`what = "betti"`).

## See also

[`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md),
[`hg_bottleneck()`](https://pak.dynasite.org/hypergraphs/reference/hg_bottleneck.md),
[`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md)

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
```
