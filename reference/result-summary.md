# Summarize estimator results

Collects all available tables from a result into a single summary
object. The tables are named using the corresponding `what` values of
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
and can be retrieved in the same way as from the original result. For
example, `hg_get(summary(x), what = "validation")` returns the same data
frame as `hg_get(x, what = "validation")`.

## Usage

``` r
# S3 method for class 'hypergraphs_summary'
hg_get(x, what = names(x)[1L], ..., top = NULL)

# S3 method for class 'hypergraphs_summary'
print(x, n = 5L, ...)

# S3 method for class 'hypergraphs_result'
summary(object, ...)

# S3 method for class 'hypergraphs_hypa'
summary(object, ...)

# S3 method for class 'hypergraphs_community_comparison'
summary(object, ...)

# S3 method for class 'hg_communities'
summary(object, ...)

# S3 method for class 'hypergraphs_hg_comparison'
summary(object, ...)

# S3 method for class 'net_hg_mmsbm'
summary(object, ...)

# S3 method for class 'hypergraphs_motifs'
summary(object, ...)

# S3 method for class 'hypergraphs_memory_communities'
summary(object, ...)

# S3 method for class 'hypergraphs_bootstrap_group'
summary(object, ...)

# S3 method for class 'hypergraphs_memory_group'
summary(object, ...)

# S3 method for class 'hypergraphs_bootstrap'
summary(object, ...)

# S3 method for class 'hypergraphs_comparison'
summary(object, ...)

# S3 method for class 'hypergraphs_simplicial'
summary(object, ...)

# S3 method for class 'net_hg_topics'
summary(object, ...)
```

## Arguments

- x:

  A `hypergraphs_summary`.

- what:

  For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on a summary: the name of one of its tables. Default: the first.

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html). Leave empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

- top:

  For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on a summary: the first `top` rows of the table. `NULL` (default)
  returns every row.

- n:

  For [`print()`](https://rdrr.io/r/base/print.html): number of rows of
  each table to show. Default `5`.

- object:

  A result returned by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md),
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
  applied to sequences,
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md),
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md),
  [`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md),
  [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md),
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md),
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md),
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
  [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md)
  or
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md).

## Value

A `hypergraphs_summary` object containing data frames accessible through
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
Its print method displays the first rows of each table.

## Details

Overall statistics, where available, are included as additional tables
with one row overall or one row per group. Tables that are not available
for the supplied result are omitted. The original result is unchanged.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
fit_summary <- summary(memory(seqs, order = 2, min_count = 1))
fit_summary
#> Memory of order 2: 6 contexts, 1 of them changes the most likely next state
#> Tables: contexts, overall
#> 
#> contexts (6 rows)
#>  context count entropy_first_order entropy_order_k entropy_drop kl
#>   a -> b     4                   1               0            1  1
#>   x -> b     4                   1               0            1  1
#>   b -> c     2                   0               0            0  0
#>   b -> d     2                   0               0            0  0
#>   c -> a     2                   0               0            0  0
#>  top_first_order top_order_k flips
#>                c           c FALSE
#>                c           d  TRUE
#>                a           a FALSE
#>                x           x FALSE
#>                b           b FALSE
#> 
#> overall (1 row)
#>  n_contexts n_flips kl_weighted entropy_drop_weighted
#>           6       1         0.5                   0.5
hg_get(fit_summary, what = "contexts")
#>   context count entropy_first_order entropy_order_k entropy_drop kl
#> 1  a -> b     4                   1               0            1  1
#> 2  x -> b     4                   1               0            1  1
#> 3  b -> c     2                   0               0            0  0
#> 4  b -> d     2                   0               0            0  0
#> 5  c -> a     2                   0               0            0  0
#> 6  d -> x     2                   0               0            0  0
#>   top_first_order top_order_k flips
#> 1               c           c FALSE
#> 2               c           d  TRUE
#> 3               a           a FALSE
#> 4               x           x FALSE
#> 5               b           b FALSE
#> 6               b           b FALSE
```
