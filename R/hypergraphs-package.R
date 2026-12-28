#' hypergraphs: Higher-Order Network Analysis
#'
#' Higher-order networks represent relations that involve more than two
#' nodes simultaneously or transitions that depend on previously visited
#' nodes as well as the current node. The hypergraphs package provides
#' tools for constructing and analyzing memory networks, simplicial
#' complexes and hypergraphs, including text hypergraphs for representing
#' document corpora.
#'
#' @section Families:
#'
#' \describe{
#'   \item{Memory networks}{Nodes represent a state together with its
#'     preceding states, allowing the probability of the next transition
#'     to depend on the path taken to reach the current state. Memory
#'     networks are estimated from categorical sequences supplied in long,
#'     wide, list or model form (see [sequence-input]).
#'     Construction: [hon()], [honem()], [mogen()] and [hypa()].
#'     Order selection: [markov_order()], [memory()] and
#'     [hg_markov_stability()].
#'     Inference: [hg_bootstrap()] and [hg_compare()].
#'     Network analysis: [hg_centrality()] and [hg_communities()].}
#'   \item{Simplicial complexes}{A simplex is a set of mutually related
#'     nodes. A simplicial complex contains every subset of each of its
#'     simplices.
#'     Construction: [simplicial()].
#'     Structural and topological measures: [hg_betti()], [hg_euler()],
#'     [hg_degree()] and [hg_qanalysis()].
#'     Persistent homology: [hg_homology()], [hg_landscape()],
#'     [hg_bottleneck()] and [hg_wasserstein()].}
#'   \item{Hypergraphs}{A hyperedge is an arbitrary set of nodes. Unlike
#'     a simplicial complex, a hypergraph need not contain all subsets of
#'     its hyperedges.
#'     Construction: [hypergraph()] selects among
#'     [hypergraph_membership()], [hypergraph_window()],
#'     [hypergraph_cliques()] and [hypergraph_temporal()] according to
#'     the input. Additional constructors and transformations include
#'     [knn_hypergraph()], [dual_hypergraph()], [random_hypergraph()],
#'     [hg_subset()] and [hg_backbone()].
#'     Descriptive measures: [hg_measures()], [hg_representations()],
#'     [hg_edges()], [hg_line_graph()], [hg_transitivity()],
#'     [hg_assortativity()], [hg_degree_correlation()] and [hg_motifs()].
#'     Group comparison: [hg_compare()].
#'     Centrality: [hg_centrality()], [hg_pagerank()] and
#'     [hg_edge_centrality()].
#'     Spectral methods: [hg_laplacian()], [hg_cluster()] and
#'     [hg_classify()].
#'     Community analysis: [hg_communities()], [hg_modularity()],
#'     [hg_mmsbm()], [hg_community_quality()] and
#'     [hg_compare_communities()].
#'     Null models: [hg_null_test()] and [hypa()].
#'     Temporal analysis: [hg_snapshot()], [hg_snapshots()] and
#'     [hg_growth()].
#'     Pairwise projection: [pairwise_network()].}
#'   \item{Text hypergraphs}{The bipartite relationship between documents
#'     and words in a corpus can be represented as a hypergraph in either
#'     orientation: documents are nodes connected by shared words, or
#'     words are nodes connected by shared documents.
#'     Construction: [text_hypergraph()], using bags of words, token
#'     windows, sentences or nearest neighbors in an embedding space.
#'     Text preparation: [clean_text()] and [stop_words_en()].
#'     Keyword extraction: [hg_keywords()].
#'     Topic modeling: [hg_topics()] and [hg_topic_search()].
#'     Clustering and diagnostics: [hg_cluster()], [hg_cocluster()],
#'     [hg_stability()], [hg_agreement()], [hg_membership()],
#'     [hg_topic_quality()] and [hg_topic_sizes()].
#'     Classification: [hg_classify()] with [hg_seeds()].
#'     Topic relations: [topic_network()].
#'     Topic sequences: [hg_sequences()].}
#' }
#'
#' @section Naming:
#'
#' [hypergraph()] selects the appropriate constructor, such as
#' [hypergraph_membership()] or [hypergraph_window()], based on the input
#' or an explicitly specified `type`. Most analysis functions have names
#' beginning with `hg_`. [hg_centrality()] and [hg_communities()] accept
#' both memory networks and hypergraphs. [hypa()] accepts sequences or
#' hypergraphs. [hg_compare()] compares groups of sequences or hyperedges.
#'
#' Results returned as data frames can be accessed directly. For fitted
#' objects, [hg_get()] returns the primary results table by default.
#' Use the `what` argument to select a secondary table. Many methods
#' also support `sort_by` and `top` to sort results and limit the number
#' of rows returned.
#'
#' @section Links between families:
#'
#' Many hypergraph operations also support text hypergraphs. Consult
#' individual function documentation for input requirements and support
#' for sparse representations.
#'
#' [simplicial()] with `type = "pathway"` constructs a simplicial complex
#' from a memory network, while [hypergraph_window()] constructs a
#' hypergraph from the same sequences. [pairwise_network()] projects a
#' hypergraph onto a pairwise network. [hg_sequences()] converts a
#' clustered corpus into sequences suitable for memory network analysis.
#'
#' @section Random numbers:
#'
#' Functions that use random numbers accept a `seed` argument. When a
#' seed is supplied, the function sets its own seed and restores
#' `.Random.seed` on exit, leaving the session's random number stream
#' unchanged. With `seed = NULL`, most functions use the current session's
#' random number stream, and calling [set.seed()] before the function
#' reproduces the result. See the individual function documentation for
#' its random number behavior.
#'
#' An exception concerns the Box-Muller normal random number generator,
#' selected using `RNGkind(normal.kind = "Box-Muller")`. This generator
#' produces pairs of normal deviates and caches the second value outside
#' `.Random.seed`. Because [set.seed()] discards the cached value, the
#' next normal deviate generated in the session may differ after a
#' function call with an explicit seed. The default normal random number
#' generator does not cache such a value.
#'
#' @keywords internal
#' @importFrom cograph splot
#' @importFrom Nestimate build_simplicial
#' @importFrom stats setNames
#' @importFrom utils head
#' @importFrom ggplot2 .data
"_PACKAGE"

# Register the hypergraphs theme for pairwise networks with cograph, so
# splot(theme = "hypergraphs") finds it.
.onLoad <- function(libname, pkgname) {
  cograph::register_theme("hypergraphs", .hg_cograph_theme())
  invisible(NULL)
}
