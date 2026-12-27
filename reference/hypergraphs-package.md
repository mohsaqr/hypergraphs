# hypergraphs: Higher-Order Network Analysis

A higher-order network is a network in which a relation binds more than
two nodes at once or depends on more than the current node. The
literature describes three structures for such relations: memory
networks, simplicial complexes and hypergraphs. The package covers all
three, together with text hypergraphs, which represent a corpus as a
hypergraph. The works that define the structures are listed under
References.

## Families

- Memory networks:

  A node is a state paired with the states visited just before it, so
  the probability of the next step depends on the path by which the
  current state was reached. The networks are estimated from categorical
  sequences given in long, wide, list or model form (see
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md)).
  Constructors
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  and
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md);
  order selection
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
  and
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md);
  inference
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  and
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md);
  measures
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  and
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md).

- Simplicial complexes:

  A simplex is a set of nodes that are all related to each other, and a
  complex contains every subset of each of its simplices. Constructor
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md);
  measures
  [`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md),
  [`hg_euler()`](https://pak.dynasite.org/hypergraphs/reference/hg_euler.md),
  [`hg_degree()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree.md)
  and
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md);
  persistent homology
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
  [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md),
  [`hg_bottleneck()`](https://pak.dynasite.org/hypergraphs/reference/hg_bottleneck.md)
  and
  [`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md).

- Hypergraphs:

  A hyperedge is an arbitrary set of nodes, and its subsets need not be
  hyperedges. The main constructor
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  selects one of
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
  and
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  from its input;
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  [`dual_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/dual_hypergraph.md),
  [`random_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/random_hypergraph.md),
  [`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
  and
  [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)
  build further hypergraphs. Descriptive measures
  [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
  [`hg_representations()`](https://pak.dynasite.org/hypergraphs/reference/hg_representations.md),
  [`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md),
  [`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md),
  [`hg_transitivity()`](https://pak.dynasite.org/hypergraphs/reference/hg_transitivity.md),
  [`hg_assortativity()`](https://pak.dynasite.org/hypergraphs/reference/hg_assortativity.md),
  [`hg_degree_correlation()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree_correlation.md)
  and
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md);
  group comparison
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md);
  centrality
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
  [`hg_pagerank()`](https://pak.dynasite.org/hypergraphs/reference/hg_pagerank.md)
  and
  [`hg_edge_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_edge_centrality.md);
  spectral methods
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md),
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
  and
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md);
  communities
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md),
  [`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md),
  [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md),
  [`hg_community_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_community_quality.md)
  and
  [`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md);
  null models
  [`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
  and
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md);
  time
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md),
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md)
  and
  [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md);
  projection
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- Text hypergraphs:

  A corpus is a bipartite structure of documents and words, and so a
  hypergraph in either orientation: documents as nodes joined by shared
  words, or words as nodes joined by shared documents. Constructor
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  (bag of words, token windows, sentences or embedding nearest
  neighbors), with
  [`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md)
  and
  [`stop_words_en()`](https://pak.dynasite.org/hypergraphs/reference/stop_words_en.md)
  for preparation; keywords
  [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md);
  topic models
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
  and
  [`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md);
  clusters and their diagnostics
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  [`hg_cocluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cocluster.md),
  [`hg_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_stability.md),
  [`hg_agreement()`](https://pak.dynasite.org/hypergraphs/reference/hg_agreement.md),
  [`hg_membership()`](https://pak.dynasite.org/hypergraphs/reference/hg_membership.md),
  [`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md)
  and
  [`hg_topic_sizes()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_sizes.md);
  classification
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with
  [`hg_seeds()`](https://pak.dynasite.org/hypergraphs/reference/hg_seeds.md);
  topic relations
  [`topic_network()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md);
  sequences of topics
  [`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md).

## Naming

[`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
selects a constructor such as
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
or
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
from the input or an explicit `type`. Most analysis functions begin with
`hg_`.
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
and
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
take a memory network or a hypergraph.
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
accepts sequences or a hypergraph.
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
compares groups of sequences or groups of hyperedges.

Read a data frame directly. For a fitted object,
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the primary table. Use `what` for a secondary table. Many
methods support `sort_by` and `top` for ordering and truncation.

## Links between families

A text hypergraph supports many hypergraph operations. Check each
function's help for sparse storage and input requirements.
[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
with `type = "pathway"` builds a simplicial complex from a memory
network, and
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
builds a hypergraph from the same sequences.
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
projects a hypergraph to a pairwise network.
[`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md)
turns a clustered corpus into sequences for the memory family.

## Random numbers

A function that draws random numbers takes a `seed`. With a seed
supplied, the function seeds itself and restores `.Random.seed` when it
returns, so the random numbers of the session continue as if the
function had not been called. With `seed = NULL`, most functions draw
from the stream of the session, and
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the call
reproduces the result; the help page of each function states which
applies.

One state of the generator lies outside `.Random.seed`. The Box-Muller
normal generator, selected with `RNGkind(normal.kind = "Box-Muller")`,
produces two values at a time and keeps the second, and
[`set.seed()`](https://rdrr.io/r/base/Random.html) discards it. After a
call with a seed, the next normal deviate of the session can therefore
differ under that generator. The default normal generator keeps no such
value.

## See also

Useful links:

- <https://github.com/mohsaqr/hypergraphs>

- <https://pak.dynasite.org/hypergraphs/>

- Report bugs at <https://github.com/mohsaqr/hypergraphs/issues>

## Author

**Maintainer**: Mohammed Saqr <saqr@saqr.me>
([ORCID](https://orcid.org/0000-0001-5881-3109)) \[copyright holder\]

Authors:

- Mohammed Saqr <saqr@saqr.me>
  ([ORCID](https://orcid.org/0000-0001-5881-3109)) \[copyright holder\]
