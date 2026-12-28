# Changelog

## hypergraphs 0.9.3

Documentation. No function, argument, value or result changes.

- The help pages of
  [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md),
  of the package, of the sequence input and of the plot of a
  distribution table are rewritten in the wording of the other help
  pages.
- The help page of the package pointed to a list of references. The page
  has none, and the sentence is removed.
- The help pages of `icsid_tribunals`, `gfcc_decisions` and
  `gfcc_citations` name the license of their source as CC BY 4.0. They
  named CC BY-NC 4.0.
- The vignette states that the complex of the steps has no holes because
  `Attempt` belongs to every step, and it says when a component and a
  hole disappear in the persistence table. Its wording is revised
  throughout.
- The articles on the package website are corrected where a sentence
  disagreed with the output beside it, and their wording is revised.

## hypergraphs 0.9.2

Results that change.

- The backbone returned by
  [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)
  is a sub-hypergraph of its input. Each of its hyperedges is the first
  hyperedge of the input with those members, with its membership weights
  unchanged. The weights of hyperedges with the same members were
  averaged before, so the incidence matrix of the backbone of a text
  hypergraph differed from its table of weights. The parents, the roles
  and the description lengths are as before.
- The multiplicity of a hyperedge of the backbone, and its window count,
  is the sum over the hyperedges of the input with its members. A
  snapshot built with `multiedges = FALSE` lost its multiplicities in
  the backbone, and windows kept one by one (`collapse = FALSE`) kept
  the count of the first copy.
- [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  on a hypergraph takes the precision of a degree share from the share
  itself. It was taken from the largest share of any node, so a small
  difference in the degree of a rare node could be set to 0 in a
  hypergraph with thousands of nodes.
- A seed a rounding error below a whole number, such as `-1e-9`, gave
  the first two runs of
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
  `hg_cluster(algorithm = "symnmf")` and
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md)
  the same seed. The seed is rounded.

Fixes.

- [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)
  refuses a weight above the largest integer, and a sum of the weights
  of hyperedges with the same members above it. Under the Poisson prior
  a mean weight above ten billion gave a description length that was
  wrong by many orders of magnitude.
- [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)
  raises `hypergraphs_bad_input` for a `prior` of length zero or of
  several values, which raised an error without a class.
- [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on a backbone reads `"roles"` and `"summary"` when `what` is a named
  value; a named `"summary"` returned the table of roles.
- `hg_subset(component = "largest")` on a connected backbone returns a
  plain hypergraph, as every other subset of a backbone does.
- The help page of
  [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)
  said that a nested hyperedge always saves bits and gave the largest
  excess over the shortest description as 5 and 7 percent. A hyperedge
  nested in one that holds most of the nodes saves nothing, and single
  small cases were up to 11 percent longer than the shortest
  description. The page states both.
- `hg_compare(type = "pagerank")` refuses a `damping` above `0.9998`.
  Closer to 1 the precision of the scores passed every difference
  between two groups, and all nodes were reported as equal.
- A time grid whose `start`, `end` and `step` are whole numbers of
  integer type no longer overflows to `NA` when a grid time passes the
  largest integer.
- `hypergraph_window(collapse = FALSE)` raises
  `hypergraphs_dense_too_large` for an incidence matrix of more cells
  than can be addressed, as the collapsed construction does.
- `hg_topic_search(parallel = TRUE)` raises `hypergraphs_bad_input` for
  a seed too large for its starts, in place of
  `hypergraphs_parallel_failed`.
- `hg_subset(drop_isolated = FALSE)` on a text hypergraph keeps the row
  of a document whose words were all removed, with 0 tokens.
- [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on a hypergraph refuses `sort_by` for `"sets"`, `"state_counts"` and
  `"edge_data"`, which have one order. It was ignored.
- A printed line that holds a character two columns wide just past the
  console width is printed as it is. Breaking it did not end.
- The vignette no longer shows the startup message of a dependency, and
  it leaves out the text on the communities when `igraph` is not
  installed. Its statements on the steps of the event log follow the
  sets of states and not the order of the events.
- The examples of `tutor_events` and `gfcc_citations` end with a whole
  step and a whole citation block.

## hypergraphs 0.9.1

- The package installs one vignette, “Hypergraph analysis”
  ([`vignette("hypergraph-membership")`](https://pak.dynasite.org/hypergraphs/articles/hypergraph-membership.md)).
  It is the membership guide with a general introduction and a new
  section that builds hypergraphs of the same data from windows and from
  cliques. The other four vignettes are articles on the package website,
  at the same addresses as before, and the README links to them.
- The examples that used a whole bundled dataset run on its first rows:
  the examples of
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md),
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  [`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
  and of the datasets `tutoring_events`, `tutor_events`, `covid_sample`,
  `covid_abstracts`, `gfcc_citations` and `human_long`. The run time of
  all examples falls by about a third.

## hypergraphs 0.9.0

- [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)
  finds the backbone of a hypergraph by minimum description length
  (Kirkley, Felippe, Malizia and Battiston 2026,
  <doi:10.48550/arXiv.2606.00893>). The backbone is the set of
  hyperedges from which the remaining hyperedges are described with few
  bits, each from one hyperedge of the backbone that it overlaps. The
  result is a hypergraph of class `net_hg_backbone`, and it is analyzed
  and plotted as any other hypergraph. `hg_get(x, what = "summary")`
  gives the two description lengths and their ratio, and
  `hg_get(x, what = "roles")` gives the role of every distinct
  hyperedge, the hyperedge a child is described from and the bits saved.
  With `edge_weights` a hyperedge that occurs often is kept in the
  backbone, under a geometric or a Poisson prior on the weights. The
  search is the greedy search over pairs of overlapping hyperedges of
  the method’s authors, and equal savings are taken in the order of the
  node names.

## hypergraphs 0.8.2

Results that change.

- [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  on a hypergraph sets a difference to 0 and labels it `"equal"` when it
  lies within the numerical precision of the measure. For the degree and
  the clique centrality the precision is the rounding error of a value
  of that size, and for PageRank it is the error left by the iteration.
  A fixed tolerance of `1.5e-8` was applied to every measure, so that
  two degree shares of `1/10000` and `1/10001` were reported as equal.
  PageRank is iterated to `1e-12` within the comparison, and its values
  agree with those of
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  to about seven decimals.
- [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with `holdout` checks the labels before the split. A label whose name
  is no node of the hypergraph raises `hypergraphs_bad_input` on every
  seed. The check covered the training part only, so the same call
  stopped on some seeds and ran on others.
- A snapshot with `multiedges = FALSE` keeps the membership weights. A
  hyperedge without a copy keeps its weights, and a hyperedge that
  replaces several copies has the mean of their weights. Every weight
  was set to 1. The number of hyperedges that a hyperedge replaces is
  the new column `multiplicity` of `hg_get(snapshot, what = "edges")`.
- The times of a temporal hypergraph are compared exactly when they are
  whole numbers, and within four units of the floating-point resolution
  otherwise. The tolerance was `1e-12` times the time, which is one time
  unit at `1e12`, so that a snapshot at a timestamp in milliseconds also
  held the hyperedges of the neighboring millisecond.
- The grid of `hg_growth(step = )` covers a period that is short beside
  the size of its times, such as three microseconds counted from 1970.
  The grid held the first time only.
- `hg_growth(components = TRUE)` takes the components over the nodes
  that `n_nodes` counts, and `diameter` is the longest shortest path in
  any component. A node in no active hyperedge was counted as a
  component of its own, and the diameter was that of the largest
  component.
- [`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
  of a text hypergraph recounts the document, sentence and vocabulary
  tables of the bag and sentence constructions from the weights that
  remain. The tables kept the counts of the full corpus.
- `pairwise_network(type = "citation", duplicate_edges = "collapse")`
  gives two nodes that cite each other the weight 1 in the undirected
  network. The weight was 2.
- Spectral clustering of a sparse hypergraph into `n - 1` clusters gives
  the warning `hypergraphs_tied_spectrum` when eigenvalue `k` equals
  eigenvalue `k + 1`, as the dense computation does. The sparse solver
  returns `n - 1` eigenvalues, and the last one is taken from the trace.
- `hg_cluster(what = "eigenvalues")` returns after the eigenvalues are
  computed. It draws no random number and gives no warning about the
  partition.

Arguments.

- A `seed` whose consecutive seeds would pass the largest integer raises
  `hypergraphs_bad_input` in
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
  [`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md),
  `hg_cluster(algorithm = "symnmf")` and
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md)
  on a temporal hypergraph. The call stopped with an error of base R.
- `hg_stability(resample = "seeds")` takes two distinct whole numbers
  and compares them exactly. The seeds `1e9` and `1e9 + 1` were refused
  as equal.
- [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  raises `hypergraphs_dense_too_large` when the dense incidence matrix
  would hold more cells than the largest integer.
- The argument checks that stopped with a plain error raise
  `hypergraphs_bad_input`. Their messages are unchanged.
- `print(x, n = )` refuses an `n` that is no whole number.

Printed output.

- The width of a printed line is counted in display columns, so that a
  header with wide characters stays within the console. A word longer
  than the console is broken.
- The header of [`summary()`](https://rdrr.io/r/base/summary.html) is
  whole when a label in it holds a line break or the header is wider
  than 10,000 columns. A line break in a label is shown as a space. The
  header ended at the break.
- [`print()`](https://rdrr.io/r/base/print.html) of the result of
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with `holdout` gives the share of the labeled nodes that was held out.
  It gave the share that was asked for.
- [`print()`](https://rdrr.io/r/base/print.html) of a text hypergraph
  without hyperedges prints `Hyperedges: 0`. The call stopped with an
  error.

Documentation.

- [`?hypergraphs`](https://pak.dynasite.org/hypergraphs/reference/hypergraphs-package.md)
  has a section on random numbers. A call with `seed` restores the
  random number stream of the session, with one limit: the spare value
  that the Box-Muller normal generator keeps is discarded.
- The vignette on constructions states that a membership holds at the
  time of its event, and reports the periods of the growth table as
  24-hour periods counted from the first event.
- The help of
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  describes the size of the held-out part and the values of `split`, and
  the help of
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
  gives the contribution of a weighted hyperedge to a pair.

Check time.

- The vignettes run their null model with 19 draws, their permutation
  tests with 99 permutations and their bootstraps with 99 or 100
  resamples. The clique figure of the overview shows the 26 cliques of
  six nodes. The five vignettes take 47 s of processor time in place of
  65 s.
- The example of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
  hypergraph has seven figures in place of eleven.
- The 63 tests that take more than 0.1 s are skipped on CRAN, which
  leaves 19 s of processor time in place of 36 s.

## hypergraphs 0.8.1

Speed. The results are identical unless stated.

- The windows of
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  are cut without a data frame for each sequence. On the 20,626 trials
  of `tutoring_events` the call takes under 1 s in place of 5 to 6 s.
- The average Jaccard index of
  [`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
  is taken over the distinct member sets, each counted with its number
  of copies. On 7,350 hyperedges that hold 37 distinct sets the test
  with 19 draws takes 1 s in place of 16 s. On a hypergraph with
  repeated hyperedges the value changes after the tenth digit and now
  equals the exact rational value. On a hypergraph without repeated
  hyperedges it is unchanged.
- The member lists of the hyperedges are sorted once for the whole
  hypergraph, and an unweighted hypergraph takes its default hyperedge
  weights of 1 without a pass over the hyperedges.
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  on 7,350 hyperedges with 199 permutations and 199 bootstrap draws
  takes 4 s in place of 22 s.
- `pairwise_network(type = "association")` and
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  scale the incidence matrix cell by cell. The earlier matrix product
  allocated a square matrix of the hyperedge count, 3.4 GB for 20,000
  hyperedges.
- [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md)
  on a temporal hypergraph with membership times sorts the memberships
  once at each time point.

Results that change.

- `hg_cluster(what = "eigenvalues")` reports a numerically zero
  eigenvalue of the Laplacian as 0. It was returned as rounding noise
  such as `-5.8e-17`.
- [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  on a hypergraph reports a difference that it labels `"equal"` as 0, in
  the `diff` column and in the bootstrap draws behind `lower` and
  `upper`. It was the rounding error of the subtraction, `-1.1e-16`.
- The summary table of `hg_measures(what = "summary")` has one row for
  the hypergraph, with the columns `n_nodes`, `n_hyperedges`, `density`,
  `avg_edge_size` and `pairwise_participation`. It had one row per
  measure in the columns `measure` and `value`, and the shared numeric
  column printed a count as `3.0000000` or, beside a small density, as
  `1.500000e+01`. The values are unchanged. A value is read as
  `tab$density`.
- The default of `seed` is `NULL` in
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
  [`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md),
  [`hg_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_stability.md),
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  and
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  on a memory network. It was `1`. With `NULL` the seed is drawn from
  the random number stream of the session, so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before the call
  reproduces the result and two calls in a row run on different seeds.
  `seed = 1` gives the result of the earlier default. The layout seed of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
  hypergraph stays at `1`, which keeps a figure in place from one call
  to the next.
- A document without a label has the `split` value `"unlabeled"` in the
  table of
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with `holdout`. The value was `"unlabelled"`.
- [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with `holdout` takes an unnamed vector of labels aligned with the
  nodes, as it does without `holdout`. The call stopped with an error of
  base R.

Printed output.

- A header line wider than the console is broken at a space and
  continued with an indent, before an opening parenthesis where the rest
  then fits on one line. In a console of 80 columns no header of the
  examples runs past the edge. The header of
  [`summary()`](https://rdrr.io/r/base/summary.html) follows the same
  rule.
- The header of
  [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md)
  is printed on five short lines.
- A count of one is printed in the singular, as in “1 hyperedge” and “1
  window from 1 sequence”.
- The header of a path anomaly result names the adjustment of the
  p-values in words, “p-values not adjusted” or “p-values adjusted by
  BH”.
- The printed table of
  [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md)
  shows the memberships to six digits. The table of
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  keeps the fitted values.
- A text hypergraph whose hyperedges share one size prints “size 3” in
  place of “sizes 3-3, median 3”.
- The plot of a distribution with one distinct value shows its point
  without a message from ggplot2.

Help pages and vignettes.

- The examples of
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md),
  [`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md),
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  on a memory network and the dataset pages are replaced where the
  output was empty, was a single community, had intervals of zero width
  or was wider than the page.
- The figures of the vignettes are stored at 80 to 90 dpi. The five
  vignettes build in 49 s in place of 240 s, and the installed
  documentation takes 4.6 MB in place of 8.3 MB.
- The `Remotes` field is removed from DESCRIPTION. The required versions
  of the dependencies are on CRAN.
- The help pages, vignettes, README and messages are in American
  spelling throughout, the spelling of the argument names
  (`n_neighbors`, `normalization`, `color_by`).
- The vignette on the constructions compares the four hypergraphs in one
  table, one row for each.

## hypergraphs 0.8.0

Help pages.

- Every help page is rewritten: what the function does, each argument
  with its default, and each column of the result. The pages carry no
  reference list and no citation in their text. The methods are cited in
  the vignettes, and the dataset pages keep their source.

Results that change. Rerun analyses that used these.

- `hg_null_test(method = "swap")`, the default, and
  `simplicial(type = "window", validate = TRUE, null = "swap")` used a
  chain that hardly moved on a sparse hypergraph: an attempt drew two
  nodes and two hyperedges, which form a checkerboard with probability
  near `2 p^2 (1 - p)^2` at fill `p`. The draws stayed close to the data
  and the p-values were too large. An attempt now draws two memberships.
  On the ICSID tribunals the null mean of repeated pairs was 355
  (observed 357, p = 0.70) and is 236 (p = 0.005), as the curveball and
  quasiswap nulls of vegan give. Seeded results differ from earlier
  versions.
- [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
  extracts rules with `method = "hon"` by default (Xu et al. 2016). The
  earlier default `"hon+"` could drop a rule that `"hon"` keeps and
  could change with the order in which the sequences were listed (25 of
  400 random sequence sets).
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  and
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  already used the `"hon"` rules, so they now agree with
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md). Pass
  `method = "hon+"` for the earlier result.
- `hg_communities(method = "citation", directed = TRUE)` returned
  igraph’s partition, which is searched on a flow with recorded
  teleportation and need not minimize the codelength in the `"runs"`
  table. Each run now improves that partition by node moves on the
  reported flow, and on a graph of up to 500 nodes also searches from
  one community per node. The reported codelength is never longer than
  before. Communities are numbered by decreasing flow.
- A network returned by
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md),
  and a `cograph_network` given as input, now carries a fill color and a
  label color for each node, so a plot of it colors the nodes by state
  without further arguments. No number changes.
- `hypergraph_membership(threshold =)` with counted sets divides by
  every hyperedge observed, also one that `threshold` left without a
  node. The share of a set was too large before.
- [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md),
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md)
  and
  [`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md)
  on a fractional time grid (`step = 0.1`, `step = 1/24`) find the
  events recorded on the grid. Floating-point error in the grid times
  dropped or doubled them.
- [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  reads a membership of weight 0 as no membership, and a node recorded
  twice in a hyperedge without a `weight` column as one membership, as
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  does.
- `text_hypergraph(construction = "window")` stores the number of
  windows of each word set as the hyperedge weight, as
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  does.
  [`hg_pagerank()`](https://pak.dynasite.org/hypergraphs/reference/hg_pagerank.md),
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md)
  and the other verbs that weigh hyperedges now give the same values on
  both.
- `clean_text(html = TRUE)` removes tags only. It used to delete the
  text between any `<` and a later `>`, such as between `p < 0.05` and
  `n > 40`. `&amp;lt;` is decoded once.
- [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  keeps a word with a decomposed accent or a vowel sign whole, and
  matches a stop word written with a typographic apostrophe.
- `hg_cluster(algorithm = "symnmf")` has `max_iter = 5000` (was 500, too
  few for an ordinary corpus) and warns with `hypergraphs_no_converge`
  when the kept start stops at `max_iter`.
- `hg_agreement(method = "ami")` of two labelings that are all
  singletons is 1. Rounding gave values from 0.78 to 1.25 for some
  sizes.
- [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md)
  no longer returns memberships or affinities slightly below zero.
- [`hg_bottleneck()`](https://pak.dynasite.org/hypergraphs/reference/hg_bottleneck.md)
  gives the same relative precision at every scale of the weights.
  Diagrams of weights near 1e-7 came out as 0.
- [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
  with `type = "over"` or `"under"` sorts by the adjusted tail it
  reports.
- `hg_classify(holdout =)` draws the same split on every machine. The
  order of the classes followed the locale.

Input that is now refused or reported.

- [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
  and
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
  read a logical adjacency matrix as a network (it was read as sequences
  of `TRUE` and `FALSE`) and refuse a missing distance or coordinate.
- A window, hypergraph or pathway complex cut by `max_dim` is marked, so
  [`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md)
  warns and [`print()`](https://rdrr.io/r/base/print.html) says so, as
  for a clique complex.
- `simplicial(type = "pathway")` refuses a
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  model that selected order 0.
- [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md)
  and
  [`hg_bottleneck()`](https://pak.dynasite.org/hypergraphs/reference/hg_bottleneck.md)
  refuse a diagram with non-numeric or missing values.
- [`hg_cocluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cocluster.md)
  warns with `hypergraphs_tied_spectrum` when the hypergraph is not
  connected or the kept singular values are tied, where the partition
  depends on the SVD routine.
- [`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md)
  returns `NA` exclusivity with a `hypergraphs_undefined_statistic`
  warning for a top word that occurs in no clustered document.
  `exclusivity = "share"` failed there.
- [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
  of a hypergraph without nodes raises `hypergraphs_empty_result`;
  [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
  keeps the columns of its tables on a hypergraph without hyperedges.
- A sequence verb refuses a network built from an edge list, whose data
  hold transitions and not sequences.
- [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  refuses an empty document id;
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md)
  refuses negative or missing weights and names the nodes of an unnamed
  matrix.

Fixed.

- [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
  and
  [`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md)
  failed on a dense hypergraph in a session where the Matrix package had
  not been loaded.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  result with six or more orders failed.

## hypergraphs 0.7.24

- Help pages now list the arguments accepted through `...` by input
  type, with defaults and runnable examples. The
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  page explains which filters and sorting options each table supports.

- Grouped memory models reject group changes within a sequence. Split
  sessions at genuine boundaries before fitting these models.

- [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
  rejects duplicate orders and prints pooled results once. Its strict
  upper tail is a screening score. Adjusting these scores does not
  guarantee false discovery rate control.

- [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  on a hypergraph now bootstraps units when `cluster` is omitted.
  Earlier intervals in this case collapsed to the observed difference.
  Rerun those comparisons to obtain corrected intervals. Single-node
  comparisons with a single measure also work.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  higher-order network from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) is a
  heatmap of the probability of each next state from each memory node,
  grouped by state (`state =` picks the states). It used to fall back to
  a generic network plot of the memory nodes.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) on
  sequences plots the most significant anomalous paths, the observed
  against the expected count (`top =`). It used to plot the De Bruijn
  graph with the internal path separator in its labels.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of persistent
  homology from
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
  is a barcode, one bar per feature and one panel per dimension, on a
  decreasing logarithmic axis for a count or weight filtration, with an
  arrow for a feature alive at the end. It used to plot the Betti curve
  on a linear threshold axis, where short features of a count filtration
  were invisible.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  simplicial complex uses pale nodes with a faint ring and dark haloed
  labels to match the pairwise network theme.

- The new “Simplicial complexes” vignette covers the closure of problem
  steps, q-analysis, simplicial degree, the window complex of sequences,
  Betti numbers and the Euler characteristic, persistence over counts as
  a barcode, landscapes, and the bottleneck and Wasserstein distances
  between windows of three and four events.

- The new “Memory networks” vignette covers Markov order, higher-order
  networks, HYPA, memory, MOGen, the bootstrap, communities and a group
  comparison on `tutor_events`, with a figure for each.

## hypergraphs 0.7.23

- `hg_measures(what = "summary")` gives the density of a hypergraph
  whose vertex count times hyperedge count passes the integer limit
  (such as 150,000 authors and 200,000 papers): the product is taken in
  double. It was `NA`, with an integer-overflow warning.

### Earlier changes in 0.7.21 and 0.7.22

- [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  takes `type =`: `"membership"`, `"temporal"`, `"window"` or
  `"cliques"`, each with its own function and help page,
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md),
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  and
  [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md).
  Without `type`, the type is read from the input and the arguments, as
  before.

- Renamed:
  [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  is
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  `temporal_hypergraph()` is
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md),
  `window_hypergraph()` is
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  and `network_hypergraph()` is
  [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md).
  `params$source` of a hypergraph names the new function.

- [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  is back, as another name for
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  (it was removed in 0.7.21, which broke scripts that used it).

- [`hg_relations()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md)
  is back, with its earlier arguments
  `(hg, clusters, similarity, what)`: it returns what
  `topic_network(hg, clusters = )` returns.

- [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  takes `threshold` on a data frame with `weight`: a (node, hyperedge)
  pair whose summed weight is below it is dropped, also when sets are
  counted (`group`, `top`, `min_share`). A table of topic shares per
  document with `threshold = 0.2` gives the sets the topic model gives.
  It was refused for anything but a topic model.

- The pkgdown site builds again: the covid-topics article no longer
  fails the build when sbert is missing, and the site workflow installs
  sbert.

- The help page of
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  is rewritten: a table of the types, and one example per kind of input.

- [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
  takes a hypergraph (`type = "hypergraph"`, the default for one): the
  simplicial closure of its hyperedges, each distinct set of nodes a
  simplex with all its subsets, kept when `min_count` hyperedges hold
  it.
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
  reads its count filtration.

- Pairwise networks have a theme, registered with cograph as
  `"hypergraphs"`: the nodes on an oval, ordered so that strongly tied
  nodes sit together, pale blue with a faint border and haloed names
  inside, and gray edges scaled by the square root of the weight.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a pairwise
  network and of
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  use it. `plot(x, overlay = TRUE, top = 4)` of a pairwise network draws
  the most frequent sets of the hypergraph over it with a key, and
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
  keeps those sets with their counts. The communities are drawn as
  shaded regions with a key.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  hypergraph takes `layout = "fan"`, a layered drawing of nested sets,
  and a numeric `linetype_by` (such as `"count"`), ranked into up to six
  line types from solid (most) down, with thin translucent outlines and
  no legend.

- [`summary()`](https://rdrr.io/r/base/summary.html) of a hypergraph
  counts the distinct sets among its hyperedges.

- The print of a temporal hypergraph lists one row per hyperedge, its
  start and end and its members in the order they joined, with times on
  the calendar when the hypergraph has one. The clock origin keeps its
  time of day.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a temporal
  hypergraph with neither `at` nor `mode` plots every hyperedge of the
  observation (the cumulative snapshot at its end). The former default,
  the instant at the end, often held no hyperedge to plot.

- [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md)
  returns a list that prints one row per snapshot, and
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  of it gives the same table. It used to print every snapshot in full.

- Event data with `actor` and `session` name each session hyperedge by
  its session when every session belongs to one actor, and by
  `actor.session` only when a session name recurs across actors.

- [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md)
  documents that, with membership times, the cumulative count of
  distinct sets can fall when a hyperedge in progress grows into a set
  another hyperedge already holds; the count agrees with
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md).

- New vignette, “Constructing hypergraphs”: the step, session, window,
  temporal and clique hypergraphs of one event log, compared.

- `window_hypergraph()` takes coded events, one row per event with one
  column per code (`codes =`), such as chat messages coded for several
  processes at once. A window is `window` consecutive rows of a sequence
  (by `actor`, `session`, `time` and `time_threshold`), and its
  hyperedge binds every code active in its rows; a positive value (1, a
  count or a rank) or `TRUE` is active. `mode = "non-overlapping"`
  (default) cuts consecutive blocks, the last one holding the rows that
  remain; `mode = "overlapping"` steps by one row and keeps full windows
  only. The moving stanza windows of Siebert-Evenstone et al. (2017).
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  routes `codes =` and `mode =` here. `step` with `codes`, and `mode`
  without them, raise `hypergraphs_bad_input`.

## hypergraphs 0.7.20

- [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on a
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  model: the orders table gains `p_value`, the likelihood-ratio test of
  each highest order against the one below on the layer’s degrees of
  freedom (Scholtes 2017, Eq. 6). It is the number `criterion = "lrt"`
  selects by, and is `NA` at orders 0 and 1. The page now says how `df`
  and `layer_df` are counted.

### Equivalence evidence (tests/equivalence, not in the built package)

- [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  order selection: the order picked by the likelihood-ratio test equals
  pathpy 2.2.0’s `MultiOrderModel.estimate_order()` on four inputs, one
  of them on a sparse first-order network. The layer degrees of freedom
  equal an enumeration of the allowed paths in base R, and the p-values
  equal the chi-square tail of the log-likelihood ratio. pathpy’s
  `'paths'` degrees of freedom differ from order 2 on and are recorded
  as a known difference: pathpy codes Scholtes (2017) Eq. 7 as printed
  (subtracting the non-zero rows of A^k, at most \|V\|), while the
  paper’s footnote 1 and the package count one per row of the order-k
  transition matrix, which gives \|V\|^k (\|V\| - 1) on a complete
  network.

## hypergraphs 0.7.19

### Equivalence evidence (tests/equivalence, not in the built package)

- The BiasedUrn comparison of
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
  tails (taken of the package’s own Xi) and the
  [`stats::phyper()`](https://rdrr.io/r/stats/Hypergeometric.html) tails
  of the Chung-Lu null of
  [`hypa.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hypa.net_hg.md)
  (written in the test) are declared independent computations: neither
  is an outside number for the HYPA null.

## hypergraphs 0.7.18

### Equivalence evidence (tests/equivalence, not in the built package)

- [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md):
  the expected counts and hypergeometric tails are now compared with an
  independent fit of the HYPA null written in the test (the de Bruijn
  support built from the sequences, Sinkhorn-Knopp scaling of s_out(v)
  s_in(w)); they agree to 1.4e-14 and 0. The rounding of Xi in every
  sweep that is documented for the authors’ Python code is declared as a
  known difference (expected counts shift by up to 7.4e-4 on the test
  data). No outside program computes HYPA here (pathpy 2.2.0 has no HYPA
  module), so the checks of
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md),
  [`summary()`](https://rdrr.io/r/base/summary.html) of its result,
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  and
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  of a
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)
  fit that took the package’s own p-values or Xi as input are labeled
  independent computations, not `stats` or a publication.
- [`hg_representations()`](https://pak.dynasite.org/hypergraphs/reference/hg_representations.md)
  on the GFCC data: the multigraph edge count (77,279 against the
  paper’s 77,284; five citations cite the same decision twice in one
  block) is declared a defect pending the owner’s decision; the binary
  hypergraph count (13,539 against 13,541) stays a known difference.

## hypergraphs 0.7.17

### Bug fixes

- [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  (Infomap) reports the codelength of the two-level map equation
  (Rosvall & Bergstrom 2008) of each run’s partition, with the flow
  model of current Infomap: no teleportation on undirected graphs,
  unrecorded teleportation 0.15 on directed citation graphs (Lambiotte &
  Rosvall 2012). It used to report igraph’s codelength, which records
  teleportation also on undirected graphs: on a planted three-block
  hypergraph 3.329498 instead of the map equation’s 2.812139. Partitions
  are unchanged. The values equal Python `infomap` 2.16.0 scoring the
  same partition.

## hypergraphs 0.7.16

### New features

- [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  is now a generic. On a hypergraph it compares the node centralities
  (degree share, clique and PageRank) of two groups of hyperedges named
  by a hyperedge attribute:
  `hg_compare(messages, group = "performance", cluster = "student", unit = "prompt")`.
  Differences carry permutation p-values (restricted to clusters when
  the group varies within them, over clusters when it does not),
  Benjamini-Hochberg adjusted, and cluster-bootstrap percentile
  intervals. The result has
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  `print`, `summary` and `plot` methods. On a group model of memory
  networks
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  is unchanged.

### Bug fixes

- `plot(x, group =)` on frequent sets says how many transactions the
  drawn sets cover when the kept sets leave some out (“LA23 (140 of 522
  sessions)”); the title used to give the group total alone.
- Set figures of a membership table name their unit from the hyperedge
  column without its identifier suffix: `hyperedge = "session_id"` reads
  “sessions”, not “session_ids”.
- The node-size legend of hull plots keeps narrow keys, so each number
  sits beside its own circle; the one-group heading leaves room for the
  labels of the top nodes.

## hypergraphs 0.7.14

### New features

- For frequent-set construction, `top` accepts either a whole-number
  count or a cumulative coverage fraction. `top = 0.95` retains the most
  frequent sets covering at least 95% of eligible transactions,
  separately by group. `top = 1` continues to mean one set, and
  `top = Inf` keeps all sets.

### Bug fixes

- Tensor centralities (`hg_centrality(type = "Z" | "H")`) use a
  log-space fallback when leave-one-out products underflow. Large
  uniform hyperedges no longer silently return a zero vector; 300-member
  sunflower hypergraphs reproduce the analytic hub-to-petal ratios.
- Hayashi default edge weights agree on dense and sparse incidence with
  large, nearly equal weights. Centered, scaled population standard
  deviations avoid cancellation, overflow and underflow.
- [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md)
  normalizes finite nonzero embeddings before squaring, preserving
  cosine similarities under very small or large positive row scales.
  Matrices with no embedding dimensions raise a classed error.
- Association projections, temporal distinct-edge counts and
  frequent-set construction distinguish member sets even when node names
  contain control characters. Frequent sets use deterministic radix
  ordering.
- Assignment validation distinguishes missing labels from literal text
  that matched its former missing-value sentinel.
- [`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md)
  refuses negative, fractional and nonfinite homology dimensions.
  Zero-length `(0, 0)` intervals in clique-mode persistence objects are
  treated as diagonal points, in agreement with the diagram reader of
  the current dependency. Pairwise ground costs that overflow no longer
  make self-distance infinite, and representable distances to the
  diagonal stay finite near the double limit.
- Random SBM construction validates logical controls before using them
  and validates the implicit node count. Private sequence and network
  helpers now match the current dependency’s classed input errors.

### Documentation

- Random-walk help distinguishes the necessity of edge-dependent vertex
  weights from sufficiency for avoiding graph reduction. HYPA help no
  longer promises false discovery rate control from applying BH to
  strict upper-tail scores. Topic-model help states the word-mass
  adjustment used to obtain document topic shares from unnormalized NMF
  factors.

## hypergraphs 0.7.13

### Breaking changes

- Column names give no role. A column called `action`, `time`, `session`
  or `session_id` was used when its argument was `NULL`. Now a column
  called `action` that is not declared raises `hypergraphs_long_format`,
  and an undeclared `time`, `session` or `session_id` column beside
  `action` is named in a message of class `hypergraphs_column_role` and
  not used: events follow row order and sessions are not split. Calls
  that relied on those names need the arguments added. `session = FALSE`
  now means the same as `NULL`.

- `temporal_hypergraph()`,
  [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  and
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  on a table no longer detect columns from an alias table
  (`source`/`target`, `Timestamp`, `onset`/`terminus`, `actor`/`group`,
  a `weight` column, …). Name the columns: `from` and `to`, or `node`
  and `hyperedge`, and `time`, or `start` and `end`. A relational table
  without them raises `hypergraphs_bad_input`, also when it is all
  categorical and would otherwise read as sequences. A `weight` column
  counts only when named. A `nodes` table gives entry times in its
  `start` column; `time` and `date` are no longer read.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  hypergraph no longer picks a numeric column of the data by itself. The
  documented default that a single varying numeric attribute, such as a
  `trials` column kept by
  [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  colored the hulls and wrote title boxes is removed: the plot cannot
  tell a count from an identifier, and a `session` number was read as a
  count, or was skipped only because of its name. Name the column:
  `plot(hg, color_by = "trials", titles = "trials", unit = "trials")`.
  Frequencies the package computed are still drawn by default: the count
  of each frequent set, the window counts of a window hypergraph and the
  count of a text hyperedge. `sort_by` runs upward only on a clock the
  object knows: the `start` and `end` of a temporal hypergraph, a
  snapshot or a window hypergraph with `collapse = FALSE`, and the
  columns declared as `time` or `end`.

- A frame read as sequences with no role declared must be one column or
  nothing but a numbered run of positions (`T1`, `T2`, …). Any other
  frame raises `hypergraphs_long_format`, because its ids, dates and
  covariates would become states. Columns of only 0 and 1 are refused
  too, because they could be one-hot codes. Declare the columns with
  `action`, or give a wide table’s positions alone, as a character
  matrix or a list of sequences.

- The sequence verbs no longer print that a `session_id` column is not
  used when it is declared under any role, such as the `actor` or the
  `time`. The message said events were read in row order and sessions
  not split whatever was declared; it now says only what holds for the
  call.

- A network, tna or cograph object reaches
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) and
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)
  with its positions declared, whatever they are called, numbered ones
  too (a model of 0/1 positions was refused as possible one-hot codes).
  A column added to unnumbered positions a verb returned is refused;
  numbered positions carry no mark, so a column added in the same run is
  read as one more position.

- The note about one long sequence follows what was built: it was shown
  for several sequences, with `session` or with time gaps and no
  `actor`.

- [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  now defaults to `type = "clique"`. The `"Z"` and `"H"` centralities
  are defined by Benson (2019) for uniform hypergraphs only: with mixed
  hyperedge sizes the equation mixes polynomial degrees, so its solution
  depends on the normalization chosen inside the iteration. Requesting
  them on a non-uniform hypergraph raises
  `hypergraphs_nonuniform_hypergraph`;
  `hg_keywords(centrality = "Z" | "H")` does the same for non-uniform
  word hypergraphs. The main vignette now reports the clique centrality
  and PageRank for the trial hypergraph, whose trials hold two to six
  events.

- The `"Z"` and `"H"` iterations normalize the tensor update before the
  stabilizing shift and require a small eigen-equation residual to count
  as converged. On large uniform hyperedges the shift swamped the update
  and returned the uniform vector without a warning (a 20-member,
  3-petal sunflower gave a hub/petal ratio of 1 instead of sqrt(3)).

- The memory and topology verbs follow the corrections of 2026-10-27 to
  the imported network models once that version is installed: path-based
  degrees of freedom in
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  and
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
  the Scholtes order rule for `mogen(criterion = "lrt")`, Atkin’s
  Q-vector in
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md),
  and persistent homology built one dimension above `max_dim`.

- A function-by-function audit (2026-11-01) tightened every contract.
  Arguments a verb could not use were silently ignored before and are
  now refused with `hypergraphs_bad_input`:
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
  controls that its `type` does not read,
  [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  options on clustering or topic input,
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  estimation arguments on a grouped model,
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  filters that the chosen table does not read (`order_min`, `sort_by`,
  `topic`, `dimension`, `normalized`, …), unused plot arguments, and a
  `type` named twice. Every `seed` is validated the same way (one whole
  number) and restored through one helper. A long table found by its
  `action` column but holding an unnamed actor column now raises
  `hypergraphs_long_format` instead of joining every actor into one
  sequence, matching the rule that a long table names its roles. Text
  that is not valid UTF-8 is refused by name instead of crashing inside
  [`tolower()`](https://rdrr.io/r/base/chartr.html).
  [`hg_agreement()`](https://pak.dynasite.org/hypergraphs/reference/hg_agreement.md)
  returns `NA` with `hypergraphs_undefined_statistic` when the
  partitions share one node.
  [`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md)
  cuts only a real copyright notice (a mark followed by a year, a
  copyright sign or “the author(s)”), the last one, so “(c)” list items
  and sentences about copyright law survive; 7 of the 1000
  `covid_sample` abstracts change by a stray sign.

### Bug fixes

- `window_hypergraph()` and `simplicial(type = "window")` on a network
  read its fields as sequences: a frequency network of two sequences
  gave 17 nodes such as `NULL` and `0.5` and 34 windows instead of 3
  states and 4 windows. They now read its sequences.
  [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  read the one-hot networks of a group as the states 0 and 1. A one-hot
  network (also a bare `cograph_network`), an association network
  (`cor`, `pcor`, `glasso`, `ising`, `mgm`) and, in the window
  constructors, a group of networks raise `hypergraphs_bad_input`, since
  none holds one set of sequences of states.

- Duplicated column names raise `hypergraphs_bad_input`: a column added
  under a name the frame already had was read as a state. A single
  column of 0 and 1 is refused like several.

- Wrong answers found by the audit: `window_hypergraph()` split a state
  label containing the internal separator (such labels are now refused);
  an edge list row with one missing end became a singleton hyperedge in
  [`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  and `temporal_hypergraph()` (the row is dropped with
  `hypergraphs_dropped_rows`);
  [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md)
  on a kNN text hypergraph ranked document ids as words;
  `hg_centrality(type = c("clique", "clique"))` returned a duplicated
  column; the sparse pair reader of
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
  lost every pair of a lower-triangle symmetric matrix;
  [`hg_pagerank()`](https://pak.dynasite.org/hypergraphs/reference/hg_pagerank.md)
  refused a vertex in no hyperedge where
  `hg_centrality(type = "pagerank")` ranked it (dangling mass now
  follows the teleport vector, so the two agree);
  `hg_topic_search(parallel = TRUE)` lost the `hypergraphs_no_converge`
  warning raised in a worker; `clean_text(min_chars =)` and its
  stop-word step cut “p53” to “53”;
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)
  refused a grouped model it documents;
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  and [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
  read a `netobject_group` or any classed list as sequences and fitted a
  network over garbage states; `hg_get(mogen_fit, what = "transitions")`
  and [`summary()`](https://rdrr.io/r/base/summary.html) crashed when
  order 0 was selected;
  [`summary()`](https://rdrr.io/r/base/summary.html) on an
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md)
  table crashed in `print.default`; `plot(what = "sizes")` of a
  community comparison drew nothing for a fit whose communities share
  one size; [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  with `top = 0` crashed on bootstrap and comparison results;
  `hg_homology(type = "rips")` failed although documented.

- New where the audit found a gap:
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a grouped
  bootstrap (`group =`),
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  for a grouped Markov stability result,
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  on a `tna` model, [`print()`](https://rdrr.io/r/base/print.html) for a
  motif test table, `hg_get(top =)` on temporal hypergraphs and result
  summaries, and a classed `hypergraphs_empty_result` from
  `window_hypergraph()` and
  [`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md)
  on empty input.

- Memory constructors preserve literal numeric states from network
  models. Only tna models and explicitly encoded converted data decode
  positional state codes. Equivalent raw and model inputs now give the
  same HON, MOGen and HYPA results.

- Model input is normalized locally, so this fix also works with the
  oldest supported version of the imported network models.

- Grouped mixture/clustering input preserves numeric state values.
  Component matrix labels alone no longer imply encoded data; explicit
  `labels` or `alphabet` attributes identify positional codes.

## hypergraphs 0.7.10

First release on CRAN.

hypergraphs analyzes higher-order networks, in which a relation binds
more than two nodes or depends on more than the current node. It covers
four families of structures.

- Memory networks from categorical sequences: higher-order networks with
  rule extraction
  ([`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)),
  their embedding
  ([`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md)),
  the multi-order generative model
  ([`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)),
  path anomaly detection
  ([`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)),
  a permutation test of the Markov order
  ([`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)),
  centralities and communities of a higher-order network, and bootstrap
  and permutation inference for its rules
  ([`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)).
- Simplicial complexes: clique, Vietoris-Rips, window and pathway
  complexes
  ([`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)),
  Betti numbers, persistent homology, persistence landscapes, bottleneck
  and Wasserstein distances, and q-analysis.
- Hypergraphs: construction from group memberships, sliding windows,
  network cliques, interval records and embedding neighbors
  ([`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  and the `*_hypergraph()` constructors); structural measures,
  centralities, Laplacians, spectral and symmetric-NMF clustering, label
  spreading, modularity, mixed-membership communities, motifs, null
  models and temporal snapshots.
- Text hypergraphs: a corpus as a document-word hypergraph
  ([`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  [`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md)),
  analyzed by clustering, keyword extraction, topic models
  ([`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md))
  and classification from a few labels. A clustered corpus becomes a set
  of sequences for the memory family with
  [`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md).

Every result is read with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
which returns a data frame, and every function that takes sequences
accepts long, wide, list or model input.
