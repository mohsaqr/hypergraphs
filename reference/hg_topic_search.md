# Compare topic models by coherence and exclusivity

Fits a topic model with
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
for each number of topics in `k`. Models are evaluated by their mean
semantic coherence (UMass) and mean exclusivity (FREX), computed by
[`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md)
using the `n` most probable words in each topic. This is the same
diagnostic used by `stm::searchK()`.

## Usage

``` r
hg_topic_search(
  hg,
  k,
  nstart = 1L,
  n = 10L,
  frexw = 0.7,
  max_iter = 1000L,
  tol = 1e-05,
  seed = NULL,
  parallel = FALSE,
  n_cores = 2L
)

# S3 method for class 'hypergraphs_topic_search'
plot(x, ...)
```

## Arguments

- hg:

  A `net_hg` or `text_hypergraph` object.

- k:

  Numeric vector of at least two whole numbers specifying the numbers of
  topics to compare.

- nstart:

  Number of random starts for each number of topics. Defaults to `1`.

- n:

  Number of most probable words per topic used to compute coherence and
  exclusivity. Defaults to `10`.

- frexw:

  Weight assigned to exclusivity in the FREX measure. Must be strictly
  between 0 and 1. Defaults to `0.7`.

- max_iter:

  Maximum number of multiplicative updates per start (default `1000`).

- tol:

  Relative convergence tolerance for the divergence (default `1e-5`).
  Convergence is reached when the relative change in divergence between
  successive checks, performed every ten updates, falls below this
  value. Set to `0` to run every start for `max_iter` updates.

- seed:

  A whole number that seeds the starts of every fit, or `NULL` (the
  default) to draw that number from the current random number stream, so
  that a session seeded with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) gives the same
  table each time. Every number of topics is fitted from the same seed.
  With a seed supplied, the caller's random number stream is restored on
  exit. With `NULL` it moves on by one draw.

- parallel:

  Logical indicating whether to fit models for different numbers of
  topics in parallel using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html).
  Parallel execution is not supported on Windows. Each fit sets its own
  random seed, ensuring identical results in serial and parallel
  execution. Defaults to `FALSE`.

- n_cores:

  Number of cores to use when `parallel = TRUE`. Defaults to `2`.

- x:

  A table returned by the verb.

- ...:

  Unused.

## Value

A base `data.frame` of class `hypergraphs_topic_search` with one row per
number of topics and the following columns:

- `k`:

  Number of topics.

- `coherence`:

  Mean semantic coherence across topics.

- `exclusivity`:

  Mean exclusivity across topics.

- `divergence`:

  Divergence of the retained fit.

- `agreement`:

  Mean topic agreement across random starts. `NA` if `nstart = 1`.

- `converged`:

  Whether the retained fit converged.

- `frontier`:

  Whether the model lies on the coherence-exclusivity frontier.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
plots exclusivity against coherence, with one labeled point per number
of topics. Points on the frontier are filled and connected by a line.

The function signals the same conditions as
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md).
If any retained fits fail to converge, a single
`hypergraphs_no_converge` warning identifies the affected values of `k`,
regardless of whether parallel execution is used.

## Details

Increasing the number of topics generally improves exclusivity at the
expense of coherence, so there is no single optimal number of topics. To
help choose among candidate models, the function identifies those on the
frontier of the two measures. A model is on the frontier if no other
model has both a higher mean coherence and a higher mean exclusivity.

## See also

[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
[`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md).

## Examples

``` r
corpus <- c(
  a = "soup salt onion soup broth", b = "salt soup broth onion",
  c = "stars sky moon night", d = "sky stars night moon moon",
  e = "soup stars salt sky night broth", f = "onion salt stars broth")
search <- hg_topic_search(text_hypergraph(corpus), k = 2:3, nstart = 2,
                          n = 4, seed = 1)
search
#>   k  coherence exclusivity divergence agreement converged frontier
#> 1 2 -0.4887538    3.240670   4.241503 0.5833333      TRUE     TRUE
#> 2 3 -1.3415043    3.242266   1.927450 0.6888889      TRUE     TRUE
```
