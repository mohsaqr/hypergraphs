# hypergraphs

Higher-order network analysis in R.

A higher-order network is a network in which a relation binds more than
two nodes at once or depends on more than the current node. The
literature describes three structures for such relations, and
hypergraphs covers all three, together with text hypergraphs, which
represent a corpus as a hypergraph.

| Family | A relation is | Built from |
|----|----|----|
| Memory networks | a state paired with the states visited just before it | categorical sequences |
| Simplicial complexes | a set of nodes that are all related to each other, with every subset | a hypergraph, sequences, a network, a distance matrix or a memory network |
| Hypergraphs | an arbitrary set of nodes | group memberships, sliding windows over sequences, network cliques, interval or contact records, or embedding neighbors |
| Text hypergraphs | a document and the words it contains, or a word and its documents | a corpus: bag of words, token windows, sentences or sentence embeddings |

The package requires R 4.4 or newer. You can supply an embedding matrix
or use the optional `sbert` package to compute sentence embeddings.

## Functions

### Memory networks

| Function | Method | Reference |
|----|----|----|
| [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) | Higher-order network with rule extraction (BuildHON or BuildHON+) | Xu, Wickramarathne & Chawla (2016) |
| [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md) | Approximate higher-order network embedding | Saebi, Ciampaglia, Kaplan & Chawla (2020) |
| [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) | Hypergeometric screening for path anomalies | LaRock et al. (2020) |
| [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md) | Multi-order generative model | Scholtes (2017) |
| [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md) | Approximate permutation test of Markov order | Anderson & Goodman (1957) |
| [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md) | Per-context divergence of order-k from order-1 transitions | Cover & Thomas (2006) |
| [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md) | Persistence, stationary flow and first-passage times per state | Kemeny & Snell (1976) |
| [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md) | Bootstrap confidence intervals and support of rules | Efron & Tibshirani (1993) |
| [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md) | Two-sample permutation comparison of rules | Good (2005) |
| [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md) | PageRank, betweenness and closeness on the higher-order topology, projected to states | Scholtes, Wider & Garas (2016) |
| [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md) | Map equation for memory networks | Rosvall et al. (2014) |

### Simplicial complexes

| Function | Method | Reference |
|----|----|----|
| [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md) | Hyperedge closure, window, clique, Vietoris-Rips and pathway complexes | Hatcher (2002) |
| [`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md), [`hg_euler()`](https://pak.dynasite.org/hypergraphs/reference/hg_euler.md) | Betti numbers and the Euler characteristic | Hatcher (2002) |
| [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md) | Persistence diagrams and Betti curves over a filtration | Edelsbrunner & Harer (2010) |
| [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md), [`hg_bottleneck()`](https://pak.dynasite.org/hypergraphs/reference/hg_bottleneck.md), [`hg_wasserstein()`](https://pak.dynasite.org/hypergraphs/reference/hg_wasserstein.md) | Persistence landscapes and distances between persistence diagrams | Bubenik (2015); Cohen-Steiner et al. (2007); Kerber et al. (2017) |
| [`hg_degree()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree.md), [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md) | Simplicial degree and q-connectivity | Atkin (1974) |

### Hypergraphs

| Function | Method | Reference |
|----|----|----|
| [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md) | Main constructor: selects one of the constructors below from its input | Battiston et al. (2020) |
| [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md) | Hyperedges from group memberships or from the most frequent sets | Perc et al. (2013) |
| [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md) | Hyperedges from sliding windows over sequences | Ding et al. (2020) |
| [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md) | Hyperedges from the cliques of a network | Burgio et al. (2020) |
| [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md), [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md), [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md), [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md) | Interval and contact hypergraphs (`node`/`hyperedge` or `from`/`to`, calendar clocks, observation bounds), their active and cumulative snapshots, and growth over time | Coupette, Hartung & Katz (2024) |
| [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md) | Hyperedges from the nearest neighbors in an embedding | Feng et al. (2019) |
| [`dual_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/dual_hypergraph.md) | Exchange of the roles of nodes and hyperedges | Berge (1989) |
| [`random_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/random_hypergraph.md) | Uniform, regular, G(n, p) and stochastic block random hypergraphs | Marchette (2021) |
| [`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md) | Sub-hypergraph by hyperedges, nodes, hyperedge attributes, size or component | Coupette, Hartung & Katz (2024) |
| [`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md) | Backbone by minimum description length: the hyperedges from which the others are described with the fewest bits, with or without hyperedge weights | Kirkley et al. (2026) |
| [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md), [`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md) | Node, hyperedge and overlap measures, and hyperedge distributions | Lee et al. (2025); Do et al. (2020); Coupette, Hartung & Katz (2024) |
| [`hg_representations()`](https://pak.dynasite.org/hypergraphs/reference/hg_representations.md) | Graph and hypergraph representations of the same data, compared by size | Coupette, Hartung & Katz (2024) |
| [`hg_transitivity()`](https://pak.dynasite.org/hypergraphs/reference/hg_transitivity.md), [`hg_assortativity()`](https://pak.dynasite.org/hypergraphs/reference/hg_assortativity.md), [`hg_degree_correlation()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree_correlation.md) | Clustering coefficients, degree assortativity and degree correlation | Klimm, Deane & Reinert (2021); Chodrow (2020); Lotito et al. (2023) |
| [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md) | Census of Y, T and O motifs of three hyperedges, against a configuration model | Coupette, Hartung & Katz (2024) |
| [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md), [`hg_pagerank()`](https://pak.dynasite.org/hypergraphs/reference/hg_pagerank.md) | Clique, Z and H eigenvector centralities; PageRank of the random walk with edge-dependent vertex weights | Benson (2019); Chitra & Raphael (2019) |
| [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md) | Compare node centralities between groups of hyperedges using permutations and bootstrap intervals | Good (2005), Davison & Hinkley (1997) |
| [`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md), [`hg_edge_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_edge_centrality.md) | s-line graph and s-betweenness and s-closeness of hyperedges | Aksoy et al. (2020) |
| [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md) | Pairwise projection with clique, association or citation weights | Coupette, Hartung & Katz (2024) |
| [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md), [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md), [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md) | Hypergraph Laplacians, spectral and symmetric-NMF clustering, label spreading | Zhou, Huang & Schölkopf (2007); Hayashi et al. (2020) |
| [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md), [`hg_community_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_community_quality.md), [`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md) | Repeated Infomap with medoid selection, iteratively reweighted modularity maximization, and the quality and agreement of partitions | Coupette, Hartung & Katz (2024); Kumar et al. (2020) |
| [`hg_modularity()`](https://pak.dynasite.org/hypergraphs/reference/hg_modularity.md) | Linear hypergraph modularity | Kamiński et al. (2019) |
| [`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md) | Mixed-membership stochastic block model | Ruggeri et al. (2023) |
| [`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md) | Swap, configuration and assignment null models | Gotelli (2000); Chodrow (2020); Coupette, Hartung & Katz (2024) |
| [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) | Hypergeometric anomaly detection for co-occurring node pairs | LaRock et al. (2020) |

### Text hypergraphs

| Function | Method | Reference |
|----|----|----|
| [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md) | Corpus to weighted document-word hypergraph: bag of words with smoothed tf-idf, token windows, sentences or embedding nearest neighbors | Hayashi et al. (2020); Ding et al. (2020); Manning, Raghavan & Schütze (2008) |
| [`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md), [`stop_words_en()`](https://pak.dynasite.org/hypergraphs/reference/stop_words_en.md) | Text normalization and an English stop-word list | Manning, Raghavan & Schütze (2008) |
| [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md), [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md) | Spectral or symmetric-NMF clustering of documents and the keywords of each cluster | Zhou, Huang & Schölkopf (2007); Hayashi et al. (2020) |
| [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md), [`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md) | Mixed-membership topic model (KL-divergence NMF) and the choice of the number of topics | Lee & Seung (2001); Roberts, Stewart & Tingley (2019) |
| [`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md), [`hg_topic_sizes()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_sizes.md) | Topic coherence (UMass, NPMI), exclusivity (FREX) and topic sizes | Mimno et al. (2011); Lau, Newman & Baldwin (2014); Roberts, Stewart & Tingley (2019) |
| [`hg_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_stability.md), [`hg_agreement()`](https://pak.dynasite.org/hypergraphs/reference/hg_agreement.md), [`hg_membership()`](https://pak.dynasite.org/hypergraphs/reference/hg_membership.md) | Subsampling stability of clusters, agreement between partitions (ARI, AMI, NMI) and soft memberships | Hennig (2007); Hubert & Arabie (1985); Vinh et al. (2010); Bezdek (1981) |
| [`hg_cocluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cocluster.md) | Spectral co-clustering of documents and words | Dhillon (2001) |
| [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md), [`hg_seeds()`](https://pak.dynasite.org/hypergraphs/reference/hg_seeds.md) | Transductive classification from a few labels, with class-mass normalization, and seed selection | Zhou, Huang & Schölkopf (2007); Zhu, Ghahramani & Lafferty (2003) |
| [`topic_network()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md) | Network of topics linked by shared words or document memberships | Roberts, Stewart & Tingley (2019); Cassi et al. (2017) |
| [`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md) | Per-actor sequences of clusters from a clustered corpus, for the memory family | Xu, Wickramarathne & Chawla (2016) |

## Naming

Use
[`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
to select a construction from the input or pass `type =` explicitly. The
direct constructors include
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
and
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md).
The older names
[`group_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
and
[`hg_relations()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md)
remain available for membership and cluster-based topic networks.

Most analysis functions begin with `hg_`. Both
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
and
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
accept a memory network or a hypergraph. Use
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) on
sequences or a hypergraph. For group comparisons, pass a grouped
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) fit or
a hypergraph with edge attributes to
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md).

Use `hg_get(x)` for a result object’s primary table and `what` for
another table. Many methods also offer `sort_by` and `top`. Functions
that return a data frame can be read directly.

``` r

library(hypergraphs)

net <- hon(human_long, action = "code", actor = "session_id",
           time = "timestamp", max_order = 3)
hg_get(net)                                # the rules
hg_get(net, what = "nodes")                # the higher-order nodes
hg_get(net, what = "pathways")             # the higher-order pathways

mg <- mogen(human_long, action = "code", actor = "session_id",
            time = "timestamp", max_order = 3)
hg_get(mg, what = "paths", k = 3)          # counts of paths of length 3

hg <- hypergraph_membership(human_long, node = "code", hyperedge = "session_id")
hg_get(hg, what = "memberships")           # one row per node in a hyperedge
```

Every function that takes sequences accepts a data frame in long format
with one row per event (`action =`, `actor =`, `time =`, `session =`), a
wide data frame with one sequence per row, a list of sequences, or a
fitted network object that carries its sequences.

## Links between families

The same coded sessions can be read as a memory network, a simplicial
complex and a hypergraph:

``` r

net <- hon(human_long, action = "code", actor = "session_id",
           time = "timestamp", max_order = 3)
hg_centrality(net, sort_by = "pagerank")

sc <- simplicial(net, type = "pathway")
hg_betti(sc)

hg <- hypergraph_membership(human_long, node = "code", hyperedge = "session_id")
hg_centrality(hg, type = "pagerank")

thg <- text_hypergraph(covid_abstracts, column = "abstract", id = "doc",
                       weight = "tfidf", stop_words = stop_words_en(),
                       min_count = 3L)
topics <- hg_cluster(thg, k = 4, type = "random_walk", seed = 1)
hg_keywords(thg, topics, n = 5, collapse = TRUE)
hg_keywords(thg, topics, n = 5, type = "ctfidf", collapse = TRUE)
```

A text hypergraph supports many of the same operations. Check each
function’s help for sparse storage and input requirements.
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
projects a hypergraph to a pairwise network, and
[`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md)
turns a clustered corpus into sequences for the memory family.

## Data

| Dataset | Content |
|----|----|
| `tutor_events` | Simulated mathematics tutoring sessions for 200 children |
| `tutoring_events` | Problem steps of learners with a tutor, one row per event |
| `human_long`, `ai_long` | Coded actions of human-AI pair-programming sessions |
| `covid_abstracts`, `covid_embeddings`, `covid_sample` | COVID-19 education research abstracts (165), their sentence embeddings, and a random sample of 1,000 abstracts |
| `icsid_tribunals` | ICSID arbitration tribunals, one row per seat |
| `gfcc_decisions`, `gfcc_citations` | Decisions of the German Federal Constitutional Court and their citation blocks |
| `forum_posts` | Simulated forum posts whose topics follow second-order memory |
| `ring_sequences`, `ring_communities` | Simulated sequences with planted memory modules, and the planted modules |

## Documentation

Start with
[`vignette("hypergraph-membership", package = "hypergraphs")`](https://pak.dynasite.org/hypergraphs/articles/hypergraph-membership.md),
which follows one hypergraph analysis from the data to its structure.
The other guides are articles on the [package
website](https://pak.dynasite.org/hypergraphs/): an [introduction to
hypergraphs](https://pak.dynasite.org/hypergraphs/articles/hypergraphs.html),
the [constructions of a
hypergraph](https://pak.dynasite.org/hypergraphs/articles/hypergraph-constructions.html),
[memory
networks](https://pak.dynasite.org/hypergraphs/articles/memory-networks.html)
and [simplicial
complexes](https://pak.dynasite.org/hypergraphs/articles/simplicial-complexes.html).

The website also covers [hypergraph analysis of a text
corpus](https://pak.dynasite.org/hypergraphs/articles/text-hypergraphs.html),
the [constructions of a text
hypergraph](https://pak.dynasite.org/hypergraphs/articles/text-constructions.html),
[topic
structure](https://pak.dynasite.org/hypergraphs/articles/covid-topics.html)
and [mixed-membership
topics](https://pak.dynasite.org/hypergraphs/articles/topic-mixtures.html)
of the COVID-19 education literature, [legal
hypergraphs](https://pak.dynasite.org/hypergraphs/articles/legal-hypergraphs.html),
the [Argentina tribunals
example](https://pak.dynasite.org/hypergraphs/articles/argentina-tribunals.html)
and the
[benchmarks](https://pak.dynasite.org/hypergraphs/articles/benchmarks.html).

## Related packages

hypergraphs covers higher-order structure in a family of network
packages that also includes
[psychnets](https://github.com/mohsaqr/psychnets) (cross-sectional
psychometric networks) and
[idiographic](https://github.com/mohsaqr/idiographic) (person-specific
temporal models).

## Installation

Install the released version from CRAN:

``` r

install.packages("hypergraphs")
```

The development version is available from r-universe, which serves
pre-built binaries:

``` r

install.packages("hypergraphs",
                 repos = c("https://mohsaqr.r-universe.dev", "https://cloud.r-project.org"))
```

## References

Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M.,
Patania, A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
interactions: Structure and dynamics. *Physics Reports*, 874, 1-92.
<https://doi.org/10.1016/j.physrep.2020.05.004>

Bianconi, G. (2021). *Higher-Order Networks*. Cambridge University
Press. <https://doi.org/10.1017/9781108770996>
