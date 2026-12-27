#' hypergraphs: Higher-Order Network Analysis
#'
#' A higher-order network is a network in which a relation binds more than
#' two nodes at once or depends on more than the current node. The
#' literature describes three structures for such relations: memory
#' networks, simplicial complexes and hypergraphs. The package covers all
#' three, together with text hypergraphs, which represent a corpus as a
#' hypergraph. The works that define the structures are listed under
#' References.
#'
#' @section Families:
#'
#' \describe{
#'   \item{Memory networks}{A node is a state paired with the states visited
#'     just before it, so the probability of the next step depends on the
#'     path by which the current state was reached. The networks are
#'     estimated from categorical sequences given in long, wide, list or
#'     model form (see [sequence-input]). Constructors [hon()], [honem()],
#'     [mogen()] and [hypa()]; order selection [markov_order()], [memory()]
#'     and [hg_markov_stability()]; inference [hg_bootstrap()] and
#'     [hg_compare()]; measures [hg_centrality()] and [hg_communities()].}
#'   \item{Simplicial complexes}{A simplex is a set of nodes that are all
#'     related to each other, and a complex contains every subset of each of
#'     its simplices. Constructor [simplicial()]; measures [hg_betti()],
#'     [hg_euler()], [hg_degree()] and [hg_qanalysis()]; persistent homology
#'     [hg_homology()], [hg_landscape()], [hg_bottleneck()] and
#'     [hg_wasserstein()].}
#'   \item{Hypergraphs}{A hyperedge is an arbitrary set of nodes, and its
#'     subsets need not be hyperedges. The main constructor [hypergraph()]
#'     selects one of [hypergraph_membership()], [hypergraph_window()],
#'     [hypergraph_cliques()] and [hypergraph_temporal()] from its input;
#'     [knn_hypergraph()], [dual_hypergraph()], [random_hypergraph()],
#'     [hg_subset()] and [hg_backbone()] build further hypergraphs.
#'     Descriptive measures
#'     [hg_measures()], [hg_representations()], [hg_edges()],
#'     [hg_line_graph()], [hg_transitivity()], [hg_assortativity()],
#'     [hg_degree_correlation()] and [hg_motifs()]; group comparison
#'     [hg_compare()]; centrality
#'     [hg_centrality()], [hg_pagerank()] and [hg_edge_centrality()];
#'     spectral methods [hg_laplacian()], [hg_cluster()] and [hg_classify()];
#'     communities [hg_communities()], [hg_modularity()], [hg_mmsbm()],
#'     [hg_community_quality()] and [hg_compare_communities()]; null models
#'     [hg_null_test()] and [hypa()]; time [hg_snapshot()], [hg_snapshots()]
#'     and [hg_growth()]; projection [pairwise_network()].}
#'   \item{Text hypergraphs}{A corpus is a bipartite structure of documents
#'     and words, and so a hypergraph in either orientation: documents as
#'     nodes joined by shared words, or words as nodes joined by shared
#'     documents. Constructor [text_hypergraph()] (bag of words, token
#'     windows, sentences or embedding nearest neighbors), with
#'     [clean_text()] and [stop_words_en()] for preparation; keywords
#'     [hg_keywords()]; topic models [hg_topics()] and [hg_topic_search()];
#'     clusters and their diagnostics [hg_cluster()], [hg_cocluster()],
#'     [hg_stability()], [hg_agreement()], [hg_membership()],
#'     [hg_topic_quality()] and [hg_topic_sizes()]; classification
#'     [hg_classify()] with [hg_seeds()]; topic relations [topic_network()];
#'     sequences of topics [hg_sequences()].}
#' }
#'
#' @section Naming:
#'
#' [hypergraph()] selects a constructor such as [hypergraph_membership()]
#' or [hypergraph_window()] from the input or an explicit `type`. Most
#' analysis functions begin with `hg_`. [hg_centrality()] and
#' [hg_communities()] take a memory network or a hypergraph. [hypa()]
#' accepts sequences or a hypergraph. [hg_compare()] compares groups of
#' sequences or groups of hyperedges.
#'
#' Read a data frame directly. For a fitted object, [hg_get()] returns
#' the primary table. Use `what` for a secondary table. Many methods
#' support `sort_by` and `top` for ordering and truncation.
#'
#' @section Links between families:
#'
#' A text hypergraph supports many hypergraph operations. Check each
#' function's help for sparse storage and input requirements. [simplicial()] with `type = "pathway"` builds a simplicial complex
#' from a memory network, and [hypergraph_window()] builds a hypergraph from
#' the same sequences. [pairwise_network()] projects a hypergraph to a
#' pairwise network. [hg_sequences()] turns a clustered corpus into
#' sequences for the memory family.
#'
#' @section Random numbers:
#'
#' A function that draws random numbers takes a `seed`. With a seed
#' supplied, the function seeds itself and restores `.Random.seed` when it
#' returns, so the random numbers of the session continue as if the
#' function had not been called. With `seed = NULL`, most functions draw
#' from the stream of the session, and [set.seed()] before the call
#' reproduces the result; the help page of each function states which
#' applies.
#'
#' One state of the generator lies outside `.Random.seed`. The Box-Muller
#' normal generator, selected with `RNGkind(normal.kind = "Box-Muller")`,
#' produces two values at a time and keeps the second, and [set.seed()]
#' discards it. After a call with a seed, the next normal deviate of the
#' session can therefore differ under that generator. The default normal
#' generator keeps no such value.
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
