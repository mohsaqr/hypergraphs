# Compare higher-order rules between two groups

Tests whether the conditional probabilities of higher-order rules differ
between two groups of sequences. Rules are extracted from the pooled
data. For each rule, the test statistic is the absolute difference
between the conditional probabilities in the two groups. The null
distribution is obtained by permuting group labels across sequences.
Rule-level p-values are adjusted using the Benjamini-Hochberg procedure.
A global test combines the absolute differences, weighted by pooled rule
counts.

## Usage

``` r
# S3 method for class 'hypergraphs_memory_group'
hg_compare(
  x,
  groups = NULL,
  n_perm = 1000L,
  alpha = 0.05,
  parallel = FALSE,
  n_cores = 2L,
  seed = NULL,
  ...
)
```

## Arguments

- x:

  A grouped model created by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  the `group` argument. The estimation settings (`max_order`,
  `min_freq`, `collapse_repeats`) and the data for each group are
  obtained from this model.

- groups:

  Character vector of length two specifying the groups to compare. May
  be omitted if the model contains exactly two groups.

- n_perm:

  Integer of at least 2 specifying the number of label permutations.
  Defaults to `1000`.

- alpha:

  Significance level used to determine the `significant` flag from the
  adjusted p-values. Defaults to `0.05`.

- parallel:

  Logical. If `TRUE`, process bootstrap replicates using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  (not available on Windows). Results are identical to those obtained by
  serial execution with the same random seed.

- n_cores:

  Integer. Number of cores to use when `parallel = TRUE`.

- seed:

  Optional integer random seed. The caller's random-number stream is
  restored on exit.

- ...:

  Must be empty. Arguments specific to the hypergraph method
  ([`hg_compare.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.net_hg.md))
  cause a `hypergraphs_bad_input` error.

## Value

An object of class `hypergraphs_comparison`, with `print`, `summary` and
`plot` methods.
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns a rule table with one row per pooled rule and columns `from`,
`to`, `order`, `count`, group-specific counts and probabilities (with
column names derived from the group names), `diff` (the probability in
the first group minus that in the second), `p_value`, `p_adj`
(Benjamini-Hochberg adjusted p-value), `significant` and `n_perm_used`.
Use `significant = TRUE` to return only significant rules. Calling
`hg_get(comparison, what = "global")` on the comparison object returns
the global test, whose `statistic` is the pooled-count-weighted mean
absolute probability difference across rules estimated in both groups.

## Details

If the context of a rule is not observed in one group, its probability
difference (`diff`) is undefined (`NA`) rather than zero. The global
statistic is the pooled-count-weighted mean absolute difference across
comparable rules, defined as rules whose context is observed in both
groups. In each permutation, comparable rules whose context is absent
from either permuted group are excluded from the mean. If the groups
share no contexts, the global statistic and its p-value are `NA`, and a
`hypergraphs_undefined_statistic` warning is issued.

The permutation test assumes that sequences are exchangeable. If a
person contributes multiple sessions, those sessions may be assigned to
different groups during permutation. For a person-level comparison, use
one independent sequence per person.

Counts are computed once for each sequence and combined by weighted
aggregation in each permutation. Permutations are generated before
parallel processing, so `parallel = TRUE` produces the same results as
serial processing with the same `seed`. For each rule, only permutations
in which its context is observed in both groups are used. The number of
valid permutations is recorded in `n_perm_used`.

## See also

[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)

## Examples

``` r
set.seed(1)
first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
                         simplify = FALSE)
second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
                          simplify = FALSE)
by_group <- hon(c(first_order, second_order),
                group = rep(c("first", "second"), each = 6), max_order = 2)
comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
comparison
#> Memory-network comparison: first (6 sequences) vs second (6 sequences)
#>   12 pooled rule edges, 99 permutations
#>   Global weighted |diff|: 0.4814, p = 0.01 (12 of 12 rules comparable)
#>   Significant edges (BH, alpha = 0.05): 11
#>    from to order count count_first count_second probability_first
#>       a  a     1     7           7            0         0.3500000
#>       a  b     1    23           5           18         0.2500000
#>       a  c     1     8           8            0         0.4000000
#>       b  a     1    18           6           12         0.2307692
#>       b  b     1    14          14            0         0.5384615
#>       b  c     1    24           6           18         0.2307692
#>       c  a     1     6           6            0         0.3000000
#>       c  b     1    26           8           18         0.4000000
#>       c  c     1     6           6            0         0.3000000
#>  c -> b  a     2    14           2           12         0.3333333
#>  probability_second       diff p_value      p_adj significant n_perm_used
#>                 0.0  0.3500000    0.02 0.02400000        TRUE          99
#>                 1.0 -0.7500000    0.01 0.01333333        TRUE          99
#>                 0.0  0.4000000    0.01 0.01333333        TRUE          99
#>                 0.4 -0.1692308    0.07 0.07000000       FALSE          99
#>                 0.0  0.5384615    0.01 0.01333333        TRUE          99
#>                 0.6 -0.3692308    0.01 0.01333333        TRUE          99
#>                 0.0  0.3000000    0.01 0.01333333        TRUE          99
#>                 1.0 -0.6000000    0.01 0.01333333        TRUE          99
#>                 0.0  0.3000000    0.01 0.01333333        TRUE          99
#>                 1.0 -0.6666667    0.01 0.01333333        TRUE          99
#> ... 2 more rows
hg_get(comparison, sort_by = "p_adj", top = 6)
#>   from to order count count_first count_second probability_first
#> 1    a  b     1    23           5           18         0.2500000
#> 2    a  c     1     8           8            0         0.4000000
#> 3    b  b     1    14          14            0         0.5384615
#> 4    b  c     1    24           6           18         0.2307692
#> 5    c  a     1     6           6            0         0.3000000
#> 6    c  b     1    26           8           18         0.4000000
#>   probability_second       diff p_value      p_adj significant n_perm_used
#> 1                1.0 -0.7500000    0.01 0.01333333        TRUE          99
#> 2                0.0  0.4000000    0.01 0.01333333        TRUE          99
#> 3                0.0  0.5384615    0.01 0.01333333        TRUE          99
#> 4                0.6 -0.3692308    0.01 0.01333333        TRUE          99
#> 5                0.0  0.3000000    0.01 0.01333333        TRUE          99
#> 6                1.0 -0.6000000    0.01 0.01333333        TRUE          99
```
