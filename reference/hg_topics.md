# Fit a mixed-membership topic model to a hypergraph

Fits a topic model in which each document is represented as a mixture of
topics and each topic as a probability distribution over words.

## Usage

``` r
hg_topics(
  hg,
  k,
  nstart = 10L,
  max_iter = 1000L,
  tol = 1e-05,
  depth = 10L,
  seed = NULL,
  parallel = FALSE,
  n_cores = 2L
)

# S3 method for class 'net_hg_topics'
hg_get(
  x,
  what = c("topics", "shares", "words", "documents", "restarts", "prevalence"),
  ...,
  n = 10L,
  topic = NULL,
  group = NULL,
  top = NULL
)

# S3 method for class 'net_hg_topics'
print(x, n = 10L, ...)

# S3 method for class 'net_hg_topics'
plot(x, y, n = 8L, type = c("words", "prevalence"), group = NULL, ...)
```

## Arguments

- hg:

  A `net_hg` or `text_hypergraph` object.

- k:

  Number of topics. A whole number of at least 2 and strictly less than
  both the number of documents and the number of words.

- nstart:

  Number of random starts (default `10`).

- max_iter:

  Maximum number of multiplicative updates per start (default `1000`).

- tol:

  Relative convergence tolerance for the divergence (default `1e-5`).
  Convergence is reached when the relative change in divergence between
  successive checks, performed every ten updates, falls below this
  value. Set to `0` to run every start for `max_iter` updates.

- depth:

  Number of top-ranked words per topic to compare across random starts
  (default `10`).

- seed:

  A whole number that seeds the first start, or `NULL` (the default) to
  draw that number from the current random number stream, so that a
  session seeded with [`set.seed()`](https://rdrr.io/r/base/Random.html)
  gives the same fit each time. Start `r` uses `seed + r - 1`, which
  must not pass the largest integer. With a seed supplied, the caller's
  random number stream is restored on exit. With `NULL` it moves on by
  one draw. The seed that was used is stored in the result.

- parallel:

  Logical. If `TRUE`, run the starts in parallel using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  (not available on Windows). Each start uses its own seed, so parallel
  and serial execution give identical results. Default `FALSE`.

- n_cores:

  Number of cores to use when `parallel = TRUE` (default `2`).

- x:

  A `net_hg_topics` object.

- what:

  Table to return: `"topics"` (default), `"shares"`, `"words"`,
  `"documents"`, `"restarts"` or `"prevalence"`. The prevalence table
  gives the mean topic shares within the document groups specified by
  `group`.

- ...:

  Additional arguments. Must be empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md);
  unknown arguments raise `hypergraphs_bad_input`. Other methods
  documented on this page ignore additional arguments.

- n:

  Number of words per topic for `hg_get(what = "words")` (default `10`),
  number of rows to display for
  [`print()`](https://rdrr.io/r/base/print.html) (default `10`), or
  number of words to display per topic for `plot(type = "words")`
  (default `8`).

- topic:

  Topic labels to retain, such as `"Topic 3"`. Applicable only when
  `what` is `"shares"`, `"words"` or `"prevalence"`. Using `topic` with
  any other value of `what` raises `hypergraphs_bad_input`.

- group:

  Document grouping for `what = "prevalence"`. Specify groups as the
  name of a column in the document table of the modeled text hypergraph
  (e.g. `group = "period"`), a named character vector whose names are
  document IDs, or a data frame containing a `node` column and a
  `label`, `cluster`, `community` or `predicted` column. Documents
  without an assigned group are excluded.

- top:

  Maximum number of rows to return, retaining the first `top` rows of
  the table.

- y:

  Unused.

- type:

  Plot type: `"words"` (default) displays the `n` most probable words of
  each topic, and `"prevalence"` displays the mean share of each topic
  within the document groups specified by `group`.

## Value

A `net_hg_topics` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the following tables by specifying `what`:

- `"topics"` (default):

  One row per topic, with columns `topic`, `prevalence` (mean topic
  share across documents), `documents` (sum of topic shares,
  representing the expected number of documents), `agreement` (mean
  matched average Jaccard coefficient across the other starts) and
  `top_words`.

- `"shares"`:

  One row per document and topic, with columns `node`, `topic` and
  `share`. Shares sum to one within each document.

- `"words"`:

  One row per topic and word, with columns `topic`, `rank`, `word` and
  `probability`. Returns the `n` highest-ranked words per topic.

- `"documents"`:

  One row per document, identifying the topic with the largest share.
  Columns are `node`, `topic` and `share`.

- `"restarts"`:

  One row per random start, with columns `run`, `divergence`,
  `iterations`, `converged`, `best` and `agreement`.

- `"prevalence"`:

  Requires `group`. Returns one row per topic and document group, with
  columns `topic`, `group`, `prevalence` (mean topic share within the
  group), `documents` (sum of topic shares within the group), `n`
  (number of documents in the group) and `top_words`. This table
  describes topic prevalence by a grouping covariate.

The [`print()`](https://rdrr.io/r/base/print.html) method displays the
topics, [`summary()`](https://rdrr.io/r/base/summary.html) displays all
tables, and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
displays the top words of each topic by default.

A start that reaches `max_iter` without converging issues a
`hypergraphs_no_converge` warning.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
returns a ggplot object. With `type = "words"`, the plot shows the `n`
most probable words of each topic in a separate panel. With
`type = "prevalence"`, the plot shows one bar per topic and document
group, with topics labeled by their top words.

## Details

The document-word count matrix \\X\\ is approximated by the product \\W
H\\, where \\W\\ is a non-negative document-by-topic matrix and \\H\\ is
a non-negative topic-by-word matrix. Multiplicative updates minimize the
generalized Kullback-Leibler divergence between \\X\\ and \\W H\\. This
formulation corresponds to maximum-likelihood estimation in
probabilistic latent semantic analysis.

To obtain the document-specific topic shares \\P(z \mid d)\\, each
column of \\W\\ is multiplied by the corresponding topic's total word
mass \\\sum_w H\_{zw}\\, and the resulting rows are normalized to sum to
one. Normalizing the rows of \\H\\ gives the topic-specific word
probabilities \\P(w \mid z)\\. Unlike this model, latent Dirichlet
allocation (LDA) places Dirichlet priors on these distributions.

Because the fit depends on its random initialization, the model is
fitted from `nstart` random starts. The fit with the lowest divergence
is retained. The topics from each remaining fit are matched one-to-one
to those of the retained fit using the Hungarian method, with the
average Jaccard coefficient over the ranked lists of the top `depth`
words as the similarity measure. The coefficients of the matched topics
are averaged to measure agreement between fits. A high topic `agreement`
indicates that similar topics were recovered across random starts.

For text hypergraphs created by
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
the model uses document-word counts regardless of node orientation or
incidence weighting. For sentence hypergraphs, sentence-level counts are
aggregated by document. Window and kNN text hypergraphs do not retain
document-word counts and raise `hypergraphs_bad_input`. For other
hypergraphs, the model uses the incidence matrix, treating nodes as
documents and hyperedges as words.

## Conditions

`hypergraphs_bad_input` is raised if `hg` is not a hypergraph, `k` is
outside the permitted range, or any control argument is invalid.

## See also

[`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md)
for evaluating topic quality based on topic words, and
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
for partitioning documents into clusters.

## Examples

``` r
corpus <- c(
  a = "soup salt onion soup broth", b = "salt soup broth onion",
  c = "stars sky moon night", d = "sky stars night moon moon",
  e = "soup stars salt sky night broth")
fit <- hg_topics(text_hypergraph(corpus), k = 2, nstart = 3, seed = 1)
fit
#> Topic model (KL factorization): 2 topics, 5 documents, 8 words; best of 3 starts
#>   (divergence 1.92745, converged)
#>    topic prevalence documents agreement                      top_words
#>  Topic 1        0.5       2.5 0.8809524  soup, salt, broth, onion, sky
#>  Topic 2        0.5       2.5 0.8020833 moon, night, stars, sky, broth
shares <- hg_get(fit, what = "shares")
shares$share <- round(shares$share, 3)
shares
#>    node   topic share
#> 1     a Topic 1   1.0
#> 2     a Topic 2   0.0
#> 3     b Topic 1   1.0
#> 4     b Topic 2   0.0
#> 5     c Topic 1   0.0
#> 6     c Topic 2   1.0
#> 7     d Topic 1   0.0
#> 8     d Topic 2   1.0
#> 9     e Topic 1   0.5
#> 10    e Topic 2   0.5
hg_get(fit, what = "words", n = 4)
#>     topic rank  word probability
#> 1 Topic 1    1  soup   0.3333333
#> 2 Topic 1    2  salt   0.2500000
#> 3 Topic 1    3 broth   0.2500000
#> 4 Topic 1    4 onion   0.1666667
#> 5 Topic 2    1  moon   0.2500000
#> 6 Topic 2    2 night   0.2500000
#> 7 Topic 2    3 stars   0.2500000
#> 8 Topic 2    4   sky   0.2500000
```
