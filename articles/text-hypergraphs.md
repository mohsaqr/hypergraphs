# Hypergraph analysis of a text corpus

A document collection can be represented by a hypergraph of word
occurrences. In the document orientation, each document is a node and
each word is a hyperedge containing the documents in which it occurs.
Incidence weights record the frequency or term frequency–inverse
document frequency (tf-idf) of each word within each document. This
representation provides the input for structural summaries, document
clustering, and label spreading.

This tutorial uses `covid_abstracts`, a bundled collection of 165
abstracts about COVID-19 and education published between 2020 and 2024.
The analysis constructs a weighted hypergraph, examines central words,
compares document partitions, and demonstrates classification from a
small set of labels. The examples distinguish descriptive results from
evidence about predictive performance.

## From corpus to hypergraph

The first step tokenizes the abstracts and defines the vocabulary. The
stop list removes common function words and selected terms that are
frequent in research abstracts. `min_count = 3` retains a word only if
its total count across the corpus is at least three. These preprocessing
choices affect every subsequent measure and should be reported with the
results.

``` r

stops <- c(
  stop_words_en(),
  "using", "used", "use", "based", "results", "study", "research",
  "paper", "article", "findings", "data"
)

hg <- text_hypergraph(
  covid_abstracts,
  column = "abstract",
  id = "doc",
  weight = "tfidf",
  stop_words = stops,
  min_count = 3L
)
#> vocabulary pruned to 1453 of 4032 words, retaining 81.71% of tokens
hg
#> Text hypergraph: 165 documents, 1453 words (documents as nodes, weight = tfidf)
#> Hyperedges: 1453 (words); sizes 1-140, median 4
#>                 doc        word count   weight
#>  2-s2.0-85085897904      access     1 3.472930
#>  2-s2.0-85085897904     affects     2 9.005100
#>  2-s2.0-85085897904 alternative     1 4.166078
#>  2-s2.0-85085897904    american     1 3.809403
#>  2-s2.0-85085897904 association     1 3.547038
#>  2-s2.0-85085897904   available     1 4.032546
#>  2-s2.0-85085897904   awareness     1 4.166078
#>  2-s2.0-85085897904      cannot     1 4.166078
#>  2-s2.0-85085897904        care     1 3.714093
#>  2-s2.0-85085897904      caused     1 3.914763
#> ... 10372 more rows
```

The constructed hypergraph contains 165 document nodes and 1,453 word
hyperedges. The median word occurs in 4 documents, and the most widely
distributed word occurs in 140. Tf-idf gives a smaller
inverse-document-frequency multiplier to widely distributed words than
to rare ones. Their final weights also depend on within-document counts.

``` r

hg_measures(hg, what = "summary")
#>   n_nodes n_hyperedges    density avg_edge_size pairwise_participation
#> 1     165         1453 0.04330434      7.145217              0.9957132
```

Pairwise participation is the proportion of document pairs sharing at
least one retained word. Its value is 0.996. This summarizes overlap but
is not, by itself, a test of connectivity. The clustering function
checks that the document hypergraph is connected before applying the
spectral method.

## Central words

To rank words, the orientation is reversed so that words become nodes
and abstracts become hyperedges. Clique-motif centrality then measures a
word’s position in the binary co-occurrence projection. The score
depends on shared document memberships and the scores of neighboring
words; it does not use the magnitudes of the tf-idf incidence weights.

``` r

word_hg <- text_hypergraph(
  covid_abstracts,
  column = "abstract",
  id = "doc",
  nodes = "word",
  weight = "tfidf",
  stop_words = stops,
  min_count = 3L
)
#> vocabulary pruned to 1453 of 4032 words, retaining 81.71% of tokens
word_centrality <- hg_centrality(word_hg, type = "clique", sort_by = "clique",
                                 n = 10)
word_centrality
#>           node    clique
#> 1        covid 0.2798710
#> 2     pandemic 0.2707863
#> 3    education 0.2491869
#> 4     students 0.1920792
#> 5     learning 0.1906239
#> 6       online 0.1705769
#> 7     teaching 0.1651923
#> 8  educational 0.1158119
#> 9     teachers 0.1084348
#> 10  challenges 0.1079189
```

The first seven words in the centrality ranking are covid, pandemic,
education, students, learning, online, teaching. These are structurally
central terms in the chosen vocabulary. A central term need not be
specific to a particular research theme.

## Clusters of abstracts

The setting `type = "random_walk"` uses the Laplacian of the walk with
edge-dependent vertex weights (Hayashi et al. 2020). Here, the tf-idf
incidence weights determine the probabilities of selecting documents
within word hyperedges. The method embeds documents using Laplacian
eigenvectors and partitions the embedding by k-means. The example
compares four clusters with a coarser partition of three clusters.

``` r

clusters <- hg_cluster(hg, k = 4, type = "random_walk", seed = 1)
aggregate(node ~ cluster, data = clusters, FUN = length)
#>     cluster node
#> 1 Cluster 1   16
#> 2 Cluster 2   44
#> 3 Cluster 3   29
#> 4 Cluster 4   76
```

``` r

merged <- merge(clusters, covid_abstracts, by.x = "node", by.y = "doc")
cluster_years <- aggregate(year ~ cluster, data = merged, FUN = mean)
cluster_years
#>     cluster     year
#> 1 Cluster 1 2021.062
#> 2 Cluster 2 2021.682
#> 3 Cluster 3 2021.345
#> 4 Cluster 4 2021.711
```

The mean publication year ranges from 2021.1 to 2021.7 across clusters.
These means provide a descriptive check of their temporal composition.
Similar means do not establish either thematic validity or the absence
of temporal differences within the clusters.

The clusters can be read as a hypergraph of their own. Each cluster is a
hyperedge over its six highest-ranked words by class-based tf-idf
(Grootendorst 2022), so a word ranked highly in several clusters lies in
several hyperedges.

``` r

cluster_keywords <- hg_keywords(hg, clusters, type = "ctfidf", n = 6)
keyword_sets <- hypergraph_membership(cluster_keywords, node = "word",
                                      hyperedge = "cluster")
keyword_sets
#> Hypergraph: 15 nodes, 4 hyperedges (sizes 6: 4)
#> Source: group membership (node = word, hyperedge = cluster)
#>  hyperedge size                                                   members
#>  Cluster 1    6 clinical, dental, education, learning, pandemic, students
#>  Cluster 2    6        children, covid, health, pandemic, parents, school
#>  Cluster 3    6     covid, education, pandemic, science, students, system
#>  Cluster 4    6    covid, education, learning, online, students, teaching
```

``` r

plot(keyword_sets)
```

![Four clusters plotted as hyperedges over their highest-ranked
words](text-hypergraphs_files/figure-html/cluster-keywords-plot-1.png)

Each region encloses the words of one cluster. Of the 15 words, 5 belong
to more than one cluster, and they are plotted where the regions
overlap. The words that belong to a single region separate the clusters.

The four-cluster and three-cluster solutions are cross-tabulated to show
which document groups remain together when the requested resolution
changes.

``` r

clusters_3 <- hg_cluster(hg, k = 3, type = "random_walk", seed = 1)
hg_agreement(clusters, clusters_3, what = "table")
#>     label_x   label_y  n
#> 1 Cluster 1 Cluster 1 15
#> 2 Cluster 1 Cluster 3  1
#> 3 Cluster 2 Cluster 1  1
#> 4 Cluster 2 Cluster 2 37
#> 5 Cluster 2 Cluster 3  6
#> 6 Cluster 3 Cluster 3 29
#> 7 Cluster 4 Cluster 1 22
#> 8 Cluster 4 Cluster 2 36
#> 9 Cluster 4 Cluster 3 18
```

The largest overlap with a single cluster in the three-cluster solution
contains 15 of the 16 documents in Cluster 1, and 29 of the 29 documents
in Cluster 3. Cluster 4 contains 76 documents. The complete
cross-tabulation shows how it is redistributed. Cluster numbers are
arbitrary labels and do not identify the same group across separate
fits.

## Classification from six labels

Label spreading propagates information from labeled documents through
the hypergraph (Zhou et al. 2006). The illustrative task labels the
first three document identifiers from 2020 as `"early"` and the first
three from 2024 as `"late"`. This deliberately small training set
demonstrates the interface; it is not a representative evaluation design
for predicting publication year.

``` r

labels <- c(
  "2-s2.0-85085897904" = "early",
  "2-s2.0-85087124472" = "early",
  "2-s2.0-85087646998" = "early",
  "2-s2.0-85107489479" = "late",
  "2-s2.0-85112557152" = "late",
  "2-s2.0-85113355756" = "late"
)
predictions <- hg_classify(hg, labels = labels)
predicted_years <- merge(predictions, covid_abstracts,
                         by.x = "node", by.y = "doc")
aggregate(year ~ predicted, data = predicted_years, FUN = mean)
#>   predicted     year
#> 1     early 2020.000
#> 2      late 2021.605
```

``` r

hg_agreement(predictions, covid_abstracts, label = c("predicted", "year"),
             what = "table")
#>   label_x label_y  n
#> 1   early    2020  3
#> 2    late    2020 37
#> 3    late    2021 40
#> 4    late    2022 40
#> 5    late    2023 40
#> 6    late    2024  5
```

Of the 159 unlabeled abstracts, 0 receive the label `"early"`, and 37
were published in 2020. The predictions therefore do not reproduce the
year labels under this seed selection. Assessing year prediction would
require a defined target for intermediate years, representative training
labels, and evaluation on held-out documents.

## PageRank, the dual hypergraph and a null model

PageRank provides a document ranking from the damped walk with
edge-dependent vertex weights (Chitra and Raphael 2019). The ranking
uses both hyperedge selection and tf-idf incidence weights, so it cannot
be interpreted as merely the number of words or neighbors of a document.

``` r

hg_pagerank(hg, sort_by = "pagerank", n = 3)
#>                 node   pagerank
#> 1 2-s2.0-85124537994 0.01648602
#> 2 2-s2.0-85116687295 0.01258984
#> 3 2-s2.0-85115059168 0.01231774
```

The `personalized` argument specifies the documents at which the walk
restarts. This produces a ranking relative to those restart preferences.
The dual hypergraph exchanges nodes and hyperedges by transposing the
incidence matrix, giving the word orientation without repeating
tokenization.

``` r

dual_hypergraph(hg)
#> Text hypergraph: 165 documents, 1453 words (words as nodes, weight = tfidf)
#> Hyperedges: 165 (documents); sizes 22-121, median 63
#>                 doc        word count   weight
#>  2-s2.0-85085897904      access     1 3.472930
#>  2-s2.0-85085897904     affects     2 9.005100
#>  2-s2.0-85085897904 alternative     1 4.166078
#>  2-s2.0-85085897904    american     1 3.809403
#>  2-s2.0-85085897904 association     1 3.547038
#>  2-s2.0-85085897904   available     1 4.032546
#>  2-s2.0-85085897904   awareness     1 4.166078
#>  2-s2.0-85085897904      cannot     1 4.166078
#>  2-s2.0-85085897904        care     1 3.714093
#>  2-s2.0-85085897904      caused     1 3.914763
#> ... 10372 more rows
```

A null model assesses a statistic relative to a specified randomization.
The swap model changes binary memberships while preserving each
document’s hyperdegree and each word hyperedge’s size (Gotelli 2000).
The example uses the abstracts published in 2020. It tests the structure
of word occurrence, rather than the numerical tf-idf weights.

``` r

abstracts_2020 <- text_hypergraph(
  subset(covid_abstracts, year == 2020),
  column = "abstract",
  id = "doc",
  weight = "tfidf",
  stop_words = stops,
  min_count = 3L
)
#> vocabulary pruned to 349 of 1641 words, retaining 56.92% of tokens
null_2020 <- hg_null_test(
  abstracts_2020,
  statistic = c("pairwise_participation", "avg_jaccard"),
  n = 99,
  seed = 1
)
null_2020
#>                statistic   observed  null_mean    null_lo    null_hi          z
#> 1 pairwise_participation 0.98846154 0.99006734 0.97621795 0.99871795 -0.2918761
#> 2            avg_jaccard 0.05659397 0.05612802 0.05555407 0.05682263  1.3513990
#>   p_value  n method
#> 1    0.87 99   swap
#> 2    0.22 99   swap
```

Observed pairwise participation is 0.988, with a Monte Carlo p-value of
0.87 under the swap model. Mean Jaccard overlap between word hyperedges
has a standardized deviation of 1.35 and a p-value of 0.22. Each
statistic is assessed against its own null distribution. A result close
to the null does not prove random organization, and an overlap departure
does not establish the substantive validity of the document clusters.

## Input from quanteda or tidytext

A long-format document–term table can be passed directly to
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md).
The document identifier, term identifier, and count column are specified
explicitly. This permits the use of preprocessing pipelines from
quanteda or tidytext while retaining a clear definition of incidence
weights. For a quanteda document-feature matrix, `tidytext::tidy()`
produces the same column structure as the following small count table.

``` r

counts <- data.frame(
  document = c("d1", "d1", "d2", "d2"),
  term = c("graph", "theory", "graph", "learning"),
  count = c(2, 1, 1, 3)
)
hypergraph_membership(
  counts, node = "term", hyperedge = "document", weight = "count"
)
#> Hypergraph: 3 nodes, 2 hyperedges (sizes 2: 2)
#> Source: group membership (node = term, hyperedge = document)
#>  hyperedge size         members
#>         d1    2   graph, theory
#>         d2    2 graph, learning
```

## Choice of method

The choice of method depends on the quantity of interest:

- [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
  estimates a document partition. With `type = "random_walk"`, it uses
  the weighted incidence in the walk.
- [`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  propagates supplied labels. Its `margin` is the difference between the
  two largest class scores, not a calibrated probability of correctness.
- [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
  describes structural position. Its interpretation depends on whether
  nodes represent words or documents and on the selected centrality
  definition.
- [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
  describes membership counts, sizes, and overlaps. Check connectivity
  separately when preparing a spectral analysis.

## References

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *Proceedings of the 36th International
Conference on Machine Learning*, PMLR 97, 1172-1181.

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606-2621.

Grootendorst, M. (2022). BERTopic: Neural topic modeling with a
class-based TF-IDF procedure. arXiv:2203.05794.

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *Proceedings of the 29th ACM
International Conference on Information and Knowledge Management*,
495-504. <https://doi.org/10.1145/3340531.3412034>

Zhou, D., Huang, J., & Schölkopf, B. (2006). Learning with hypergraphs:
Clustering, classification, and embedding. *Advances in Neural
Information Processing Systems 19*.
