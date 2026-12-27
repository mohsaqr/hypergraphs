# Mixed-membership community detection in hypergraphs (Hy-MMSBM)

Fits a hypergraph mixed-membership stochastic block model (Hy-MMSBM).
Each node is assigned a vector of memberships in `k` communities,
estimated from a likelihood model of the entire hypergraph.

## Usage

``` r
hg_mmsbm(
  hg,
  k,
  assortative = FALSE,
  nstart = 10L,
  max_iter = 5000L,
  tol = 1e-05,
  check_every = 10L,
  criterion = c("membership", "parameters"),
  w_prior = 1,
  u_prior = 0,
  max_size = NULL,
  edge_weights = NULL,
  seed = NULL,
  parallel = FALSE,
  n_cores = 2L
)

# S3 method for class 'net_hg_mmsbm'
hg_get(
  x,
  what = c("membership", "nodes", "affinity", "restarts"),
  ...,
  top = NULL
)

# S3 method for class 'net_hg_mmsbm'
print(x, n = 10L, ...)

# S3 method for class 'net_hg_mmsbm'
plot(x, type = c("membership", "affinity", "restarts"), labels = NULL, ...)
```

## Arguments

- hg:

  An object of class `net_hg`, as returned by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  or another hypergraph constructor.

- k:

  Number of communities. A whole number between 1 and the number of
  nodes, inclusive.

- assortative:

  Logical. If `TRUE`, restrict the affinity matrix `w` to be diagonal,
  allowing only within-community interactions. If `FALSE` (the default),
  estimate the full affinity matrix.

- nstart:

  Number of random starts. Defaults to `10L`. Corresponds to the
  `--training_rounds` option in the original implementation.

- max_iter:

  Maximum number of EM iterations per start. Defaults to `5000L`.

- tol:

  Convergence tolerance. Defaults to `1e-5`. The change between two
  consecutive iterations is evaluated against this tolerance every
  `check_every` iterations. A start that reaches `max_iter` before
  satisfying the convergence criterion is reported as not converged. If
  the retained fit has not converged, a `hypergraphs_no_converge`
  warning is issued.

- check_every:

  Number of iterations between convergence checks. Defaults to `10L`, as
  in the original implementation.

- criterion:

  Convergence criterion. If `"membership"` (the default), use the
  largest absolute change in any membership. If `"parameters"`, use the
  Frobenius norm of the change in each parameter matrix, divided by `k`
  for `w` and by the number of nodes for `u`.

  The likelihood is invariant to multiplying `u` by a constant \\c\\ and
  dividing `w` by \\c^2\\. With the default `w_prior` and no `u_prior`,
  the parameters keep drifting along this scaling direction (`w`
  decreases and `u` increases), even after the memberships and
  log-likelihood have stabilised. Consequently, the `"parameters"`
  criterion is rarely satisfied under these settings.

- w_prior, u_prior:

  Rates of the exponential priors on `w` and `u`, respectively, for
  maximum a posteriori (MAP) estimation. A rate of `0` disables the
  corresponding prior; setting both rates to `0` gives maximum
  likelihood estimation. The defaults, `w_prior = 1` and `u_prior = 0`,
  follow the half-Bayesian specification intended to fix the scale of
  the parameters. The prior on `w` is applied to \\C w\\, the
  parameterisation used during fitting.

- max_size:

  Maximum size of the hyperedges to include in the model. Corresponds to
  the `--max_hye_size` option in the original implementation. This value
  also defines \\D\\ in the normalisation constant \\C\\. If `NULL` (the
  default), no upper size limit is imposed and \\D\\ is the largest
  hyperedge size in the data.

- edge_weights:

  `NULL` or positive hyperedge weights \\A_e\\. Supply one weight per
  hyperedge or a single weight to be recycled. If `NULL`, use the window
  counts for a
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  object and unit weights otherwise. The incidence matrix is treated as
  binary; stored incidence weights, such as word counts or tf-idf
  values, are not used in the model.

- seed:

  `NULL` (the default) to use the current random number stream, or a
  whole number specifying the seed for the random starts. When a seed is
  supplied, the caller's random number stream is restored on exit.

- parallel:

  Logical. If `TRUE`, fit the `nstart` random starts in parallel using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html). On
  Windows, the starts are fitted serially. Defaults to `FALSE`. All
  starting values are generated in order from a single random number
  stream before fitting, so parallel and serial execution give the same
  result.

- n_cores:

  Integer. Number of cores to use when `parallel = TRUE`. Defaults to
  `2`.

- x:

  An object of class `net_hg_mmsbm`.

- what:

  Character string specifying the table to return. See the Value section
  for available tables.

- ...:

  Additional arguments. Must be empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md);
  unrecognised arguments raise a `hypergraphs_bad_input` error. Ignored
  by the other methods documented on this page.

- top:

  Number of rows to return, starting from the first row. If `NULL` (the
  default), return all rows.

- n:

  Number of rows of the default table to print. Default `10`.

- type:

  Character string specifying the type of plot:

  - `"membership"` (default): a stacked bar chart of community
    memberships for each node, with separate panels for the
    hard-assigned communities.

  - `"affinity"`: a labelled tile plot of the community affinity matrix
    `w`.

  - `"restarts"`: a plot of the log-likelihood of each random start,
    with point shapes indicating convergence status.

- labels:

  Logical. For `plot(type = "membership")`, whether to display node
  names on the axis. By default, labels are displayed when there are at
  most 40 nodes.

## Value

An object of class `net_hg_mmsbm`, stored as a list. Tables can be
extracted using
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
with the following values of `what`:

- `"membership"` (default): one row per node and community, with columns
  `node`, `community`, `membership` (normalised membership, summing to
  one across communities for each node with defined memberships) and
  `membership_weight` (the fitted, unnormalised membership parameter
  \\u\\).

- `"nodes"`: one row per node, with columns `node`, `community` (the
  community with the largest membership) and `membership` (the
  corresponding membership value).

- `"affinity"`: one row per community pair with `from <= to`, with
  columns `from`, `to` and `affinity` (the fitted affinity parameter
  \\w\\).

- `"restarts"`: one row per random start, with columns `run`,
  `log_likelihood`, `iterations`, `converged`, `best` and `ari_to_best`
  (the adjusted Rand index comparing the hard partition of that start
  with the retained partition).

The [`print()`](https://rdrr.io/r/base/print.html) method displays the
model fit. The [`summary()`](https://rdrr.io/r/base/summary.html) method
returns one row per community, with columns `community`, `size` (number
of hard-assigned nodes), `mass` (total membership), `mean_membership`
(mean membership among hard-assigned nodes) and `w_within`
(within-community affinity). The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
visualises the memberships, community affinities or random starts.

A `hypergraphs_bad_input` error is raised if `hg` is not a hypergraph,
an argument is invalid, or no hyperedge of size two or more remains.

## Details

The weight \\A_e\\ of a hyperedge \\e\\ follows a Poisson distribution
with mean \\\lambda_e / \kappa\_{\|e\|}\\, where \$\$\lambda_e =
\sum\_{i \< j \in e} u_i^\top w\\ u_j,\$\$ \\u\\ is the non-negative \\N
\times k\\ membership matrix, \\w\\ is the symmetric, non-negative \\k
\times k\\ community affinity matrix, and \\\kappa_n =
\frac{n(n-1)}{2}\binom{N-2}{n-2}\\ normalises the contribution of a
hyperedge of size \\n\\. Here, \\N\\ is the number of nodes and \\D\\ is
the maximum hyperedge size.

Summing over all possible hyperedges of sizes 2 through \\D\\ gives the
normalisation constant \\C = \sum\_{n=2}^{D} 2 / (n(n-1)) = 2(1 -
1/D)\\. The resulting log-likelihood, up to additive constants
independent of \\u\\ and \\w\\, is \$\$\mathcal{L} = -C \sum\_{i\<j}
u_i^\top w\\ u_j + \sum_e A_e \log \lambda_e.\$\$

The model is fitted by expectation-maximisation (EM), with optional
exponential priors on the model parameters. The algorithm is ported from
the original implementation. Each iteration updates \\w\\ followed by
\\u\\. The constant \\C\\ is absorbed into \\w\\ during fitting and
divided out before returning the fitted parameters.

The calculations use the identity \$\$\lambda_e = (s_e^\top w s_e -
\sum\_{i\in e} u_i^\top w u_i)/2,\$\$ where \\s_e = \sum\_{i \in e}
u_i\\, together with sparse matrix products involving the incidence
matrix. Each iteration therefore has computational complexity
\\O(\mathrm{nnz}\\k + E k^2)\\, where \\\mathrm{nnz}\\ is the number of
non-zero incidence entries and \\E\\ is the number of hyperedges.
Hyperedges of any size are handled exactly, including those representing
words that occur in every document.

Because EM is only guaranteed to find a local optimum, the model is
fitted from `nstart` random starting points. The fit with the highest
log-likelihood is retained. The restarts table helps assess solution
stability by reporting the log-likelihood, number of iterations,
convergence status and adjusted Rand index of each start relative to the
hard partition of the retained fit.

Hyperedges of size one contain no node pairs and have \\\lambda_e = 0\\.
They are therefore excluded from the model and counted separately.
Larger hyperedges can optionally be excluded using `max_size`; by
default, all hyperedges of size two or more are included.

Nodes that belong to no retained hyperedge have \\u_i = 0\\ after the
first EM iteration. Their memberships are reported as `NA`, and a
`hypergraphs_isolated_nodes` warning is issued.

Nodes belonging to retained hyperedges may also have their membership
weights reduced to zero, or to subnormal values, by the multiplicative
EM updates. If the sum of a row of \\u\\ falls below the numerical
precision of the largest row total, its memberships are reported as `NA`
rather than normalising numerical remnants into apparently valid
memberships. Such nodes are reported with a
`hypergraphs_collapsed_membership` warning.

Membership collapse is a property of the model rather than a failure of
the fitting algorithm. Because \\\lambda_e\\ is a sum over node pairs, a
hyperedge containing three or more nodes can be explained entirely by
pairs that exclude a particular node \\i\\. Setting \\u_i = 0\\ can
therefore leave the hyperedge's likelihood contribution unchanged while
removing the node's contribution to the penalty term \\-C \sum\_{i\<j}
u_i^\top w\\ u_j\\.

Membership collapse can be common in document hypergraphs, where word
hyperedges are predominantly of size three or more. For example, in a
legal corpus of 6,630 documents, approximately one third of the
documents have collapsed memberships when fitted with `k = 3`, both with
and without stop words and with `max_size = 25`. To estimate topic
mixtures for every document in a corpus, use
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
instead.

The membership of node \\i\\ in community \\k\\ is calculated as
\\u\_{ik} / \sum_q u\_{iq}\\. The hard community assignment is the
community with the largest membership. The magnitude of \\u_i\\ reflects
the activity of the node, whereas its direction determines its relative
community memberships. At a likelihood maximum, many membership values
are close to or exactly zero or one; intermediate values indicate mixed
membership.

Communities are numbered in decreasing order of total membership. For a
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
in which documents are nodes, communities represent topics and
memberships represent document-level topic proportions.

## See also

[`hg_membership()`](https://pak.dynasite.org/hypergraphs/reference/hg_membership.md)
for soft memberships derived from a hard spectral partition.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots and salt",
  cooking_2 = "this soup recipe needs onions, carrots and salt",
  cooking_3 = "carrots and onions make a sweet soup",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars",
  space_3 = "a distant galaxy full of stars",
  both = "astronomers eat soup with carrots under the stars"
), stop_words = c("the", "with", "and", "a", "this", "at", "of", "under"))
fit <- hg_mmsbm(hg, k = 2, seed = 1)
fit
#> Hy-MMSBM mixed-membership communities (full affinity), k = 2
#>   Nodes: 7 | Hyperedges fitted: 9 (left out: 9 of size 1, 0 above max_size) | D = 4
#>   Log-likelihood: -5.43538 | Starts: 10 (10 converged) | Kept start: 1, 31 steps, converged
#>       node   community    membership membership_weight
#>       both Community 1  9.999990e-01      1.406661e+00
#>       both Community 2  9.776189e-07      1.375179e-06
#>  cooking_1 Community 1  9.889336e-39      7.809211e-38
#>  cooking_1 Community 2  1.000000e+00      7.896598e+00
#>  cooking_2 Community 1  9.296310e-39      7.361566e-38
#>  cooking_2 Community 2  1.000000e+00      7.918805e+00
#>  cooking_3 Community 1  1.643378e-34      4.208042e-38
#>  cooking_3 Community 2  1.000000e+00      2.560604e-04
#>    space_1 Community 1  1.000000e+00      7.461251e+00
#>    space_1 Community 2 7.973192e-100      5.948999e-99
#> ... 4 more rows
hg_get(fit, what = "nodes")
#>        node   community membership
#> 1      both Community 1   0.999999
#> 2 cooking_1 Community 2   1.000000
#> 3 cooking_2 Community 2   1.000000
#> 4 cooking_3 Community 2   1.000000
#> 5   space_1 Community 1   1.000000
#> 6   space_2 Community 1   1.000000
#> 7   space_3 Community 1   1.000000
hg_get(fit, what = "restarts")
#>    run log_likelihood iterations converged  best ari_to_best
#> 1    1      -5.435376         31      TRUE  TRUE   1.0000000
#> 2    2      -9.516172        121      TRUE FALSE  -0.1666667
#> 3    3      -9.516174        121      TRUE FALSE  -0.2162162
#> 4    4      -5.435588         31      TRUE FALSE   1.0000000
#> 5    5      -9.516228         91      TRUE FALSE  -0.1666667
#> 6    6      -5.435951         31      TRUE FALSE   1.0000000
#> 7    7      -9.516205        101      TRUE FALSE  -0.1666667
#> 8    8      -9.516165        121      TRUE FALSE  -0.1666667
#> 9    9      -5.435666         31      TRUE FALSE   1.0000000
#> 10  10      -9.516185        111      TRUE FALSE  -0.1666667
```
