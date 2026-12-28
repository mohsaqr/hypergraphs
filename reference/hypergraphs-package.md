# hypergraphs: Higher-Order Network Analysis

Higher-order networks represent relations that involve more than two
nodes simultaneously or transitions that depend on previously visited
nodes as well as the current node. The hypergraphs package provides
tools for constructing and analyzing memory networks, simplicial
complexes and hypergraphs, including text hypergraphs for representing
document corpora.

## Families

- Memory networks:

  Nodes represent a state together with its preceding states, allowing
  the probability of the next transition to depend on the path taken to
  reach the current state. Memory networks are estimated from
  categorical sequences supplied in long, wide, list or model form (see
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md)).
  Construction:
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
  and
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md).
  Order selection:
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
  and
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md).
  Inference:
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  and
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md).
  Network analysis:
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  and
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md).

- Simplicial complexes:

  A simplex is a set of mutually related nodes. A simplicial complex
  contains every subset of each of its simplices. Construction:
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).
  Structural and topological measures:
  [`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md),
  [`hg_euler()`](https://pak.dynasite.org/hypergraphs/reference/hg_euler.md),
  [`hg_degree()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree.md)
  and
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md).
  Persistent homology:
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
  [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md),
  [`hg_bottleneck()`](https://pak.dynasite.org/hypergraphs/reference/hg_bottleneck.md)
  and
  [`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md).

- Hypergraphs:

  A hyperedge is an arbitrary set of nodes. Unlike a simplicial complex,
  a hypergraph need not contain all subsets of its hyperedges.
  Construction:
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  selects among
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
  and
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  according to the input. Additional constructors and transformations
  include
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  [`dual_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/dual_hypergraph.md),
  [`random_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/random_hypergraph.md),
  [`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
  and
  [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md).
  Descriptive measures:
  [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
  [`hg_representations()`](https://pak.dynasite.org/hypergraphs/reference/hg_representations.md),
  [`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md),
  [`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md),
  [`hg_transitivity()`](https://pak.dynasite.org/hypergraphs/reference/hg_transitivity.md),
  [`hg_assortativity()`](https://pak.dynasite.org/hypergraphs/reference/hg_assortativity.md),
  [`hg_degree_correlation()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree_correlation.md)
  and
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md).
  Group comparison:
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md).
  Centrality:
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
  [`hg_pagerank()`](https://pak.dynasite.org/hypergraphs/reference/hg_pagerank.md)
  and
  [`hg_edge_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_edge_centrality.md).
  Spectral methods:
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md),
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
  and
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).
  Community analysis:
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md),
  [`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md),
  [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md),
  [`hg_community_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_community_quality.md)
  and
  [`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md).
  Null models:
  [`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
  and
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md).
  Temporal analysis:
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md),
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md)
  and
  [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md).
  Pairwise projection:
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- Text hypergraphs:

  The bipartite relationship between documents and words in a corpus can
  be represented as a hypergraph in either orientation: documents are
  nodes connected by shared words, or words are nodes connected by
  shared documents. Construction:
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  using bags of words, token windows, sentences or nearest neighbors in
  an embedding space. Text preparation:
  [`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md)
  and
  [`stop_words_en()`](https://pak.dynasite.org/hypergraphs/reference/stop_words_en.md).
  Keyword extraction:
  [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md).
  Topic modeling:
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
  and
  [`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md).
  Clustering and diagnostics:
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  [`hg_cocluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cocluster.md),
  [`hg_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_stability.md),
  [`hg_agreement()`](https://pak.dynasite.org/hypergraphs/reference/hg_agreement.md),
  [`hg_membership()`](https://pak.dynasite.org/hypergraphs/reference/hg_membership.md),
  [`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md)
  and
  [`hg_topic_sizes()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_sizes.md).
  Classification:
  [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with
  [`hg_seeds()`](https://pak.dynasite.org/hypergraphs/reference/hg_seeds.md).
  Topic relations:
  [`topic_network()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md).
  Topic sequences:
  [`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md).

## Naming

[`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
selects the appropriate constructor, such as
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
or
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
based on the input or an explicitly specified `type`. Most analysis
functions have names beginning with `hg_`.
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
and
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
accept both memory networks and hypergraphs.
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
accepts sequences or hypergraphs.
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
compares groups of sequences or hyperedges.

Results returned as data frames can be accessed directly. For fitted
objects,
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the primary results table by default. Use the `what` argument to
select a secondary table. Many methods also support `sort_by` and `top`
to sort results and limit the number of rows returned.

## Links between families

Many hypergraph operations also support text hypergraphs. Consult
individual function documentation for input requirements and support for
sparse representations.

[`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
with `type = "pathway"` constructs a simplicial complex from a memory
network, while
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
constructs a hypergraph from the same sequences.
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
projects a hypergraph onto a pairwise network.
[`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md)
converts a clustered corpus into sequences suitable for memory network
analysis.

## Random numbers

Functions that use random numbers accept a `seed` argument. When a seed
is supplied, the function sets its own seed and restores `.Random.seed`
on exit, leaving the session's random number stream unchanged. With
`seed = NULL`, most functions use the current session's random number
stream, and calling [`set.seed()`](https://rdrr.io/r/base/Random.html)
before the function reproduces the result. See the individual function
documentation for its random number behavior.

An exception concerns the Box-Muller normal random number generator,
selected using `RNGkind(normal.kind = "Box-Muller")`. This generator
produces pairs of normal deviates and caches the second value outside
`.Random.seed`. Because
[`set.seed()`](https://rdrr.io/r/base/Random.html) discards the cached
value, the next normal deviate generated in the session may differ after
a function call with an explicit seed. The default normal random number
generator does not cache such a value.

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
