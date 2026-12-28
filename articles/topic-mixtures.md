# Mixed-membership topics of the COVID-19 education literature

A mixed-membership topic model represents each topic as a distribution
over words and each document as a weighted combination of topics. This
allows an abstract about online teaching in medical education to receive
weight on more than one topic. The estimated weights describe the fitted
model’s representation of the text; they are not externally validated
measurements of a document’s true subjects.

This tutorial fits a topic model to COVID-19 education abstracts using
nonnegative matrix factorization with Kullback–Leibler divergence. It
examines topic-count selection, variation across random starts, document
mixtures, and combinations of topics. A final comparison distinguishes
word-based topic mixtures from spectral clusters and their geometric
membership weights.

## The corpus

`covid_sample` contains 1,000 sampled abstracts about COVID-19 and
education published between 2020 and 2024.
[`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md)
returns text with selected bibliographic markup and non-content strings
removed. The stop list combines
[`stop_words_en()`](https://pak.dynasite.org/hypergraphs/reference/stop_words_en.md)
with corpus-defining terms chosen for removal. These choices determine
the vocabulary on which the model is estimated.

``` r

abstracts <- clean_text(covid_sample, column = "abstract")
boilerplate <- c("covid", "coronavirus", "sars", "cov", "pandemic",
                 "disease", "study", "studies", "result", "results",
                 "conclusion", "conclusions", "background", "method",
                 "methods", "objective", "aim")
stops <- c(stop_words_en(), boilerplate)
```

## The hypergraph

A document–word hypergraph is constructed with abstracts as nodes,
retained words as hyperedges, and word counts as incidence weights. A
word must occur at least five times in the corpus to be retained. The
example uses dense storage so the same representation can be reused in
the later clustering examples. Storage type does not define the topic
model.

``` r

abstracts_hg <- text_hypergraph(abstracts, column = "abstract", id = "doc",
                                stop_words = stops, min_count = 5,
                                min_chars = 2, sparse = FALSE)
abstracts_hg
#> Text hypergraph: 1000 documents, 3207 words (documents as nodes, weight = n)
#> Hyperedges: 3207 (words); sizes 1-688, median 10
#>                 doc       word count weight
#>  2-s2.0-85082857029   addition     1      1
#>  2-s2.0-85082857029   although     1      1
#>  2-s2.0-85082857029    attempt     1      1
#>  2-s2.0-85082857029      basic     1      1
#>  2-s2.0-85082857029 beneficial     1      1
#>  2-s2.0-85082857029     bridge     1      1
#>  2-s2.0-85082857029       care     1      1
#>  2-s2.0-85082857029    centers     1      1
#>  2-s2.0-85082857029  challenge     1      1
#>  2-s2.0-85082857029    changes     1      1
#> ... 73172 more rows
```

The resulting matrix contains 1000 abstract rows and 3,207 word columns.
These are the document and vocabulary units used in the following fits.

## How many topics

The number of topics is a model specification. Candidate values are
compared using both numerical diagnostics and document interpretation.
Semantic coherence evaluates co-occurrence among a topic’s
highest-ranked words (Mimno et al. 2011). The implemented UMass score
adds 0.01 to both the joint document count and the document count of the
earlier-ranked word, then sums the logarithms of their ratios. This
follows the smoothing convention used by `stm`. Scores nearer zero
indicate stronger co-occurrence; the score cannot be positive.

FREX combines frequency and exclusivity ranks through a weighted
harmonic mean, summarized over the top words (Bischof and Airoldi 2012).
It favors terms that are frequent within a topic and relatively
concentrated there. A candidate is on the plotted frontier when no other
candidate has larger values on both diagnostics. Frontier membership
narrows the comparison but does not select a uniquely correct topic
count.

Models with 4, 8, 12, 16, and 20 topics are fit by
[`hg_topic_search()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_search.md),
using two random starts per candidate. It reports mean coherence and
mean exclusivity over the ten most probable words of each topic. More
starts would provide a more informative assessment of optimization
variability.

``` r

topic_search <- hg_topic_search(abstracts_hg, k = seq(4, 20, by = 4),
                                nstart = 2, parallel = TRUE, n_cores = 2, seed = 1)
topic_search
#>    k coherence exclusivity divergence agreement converged frontier
#> 1  4 -59.97282    8.438294   272805.0 0.5073987      TRUE     TRUE
#> 2  8 -67.06186    8.905298   259490.8 0.5336565      TRUE     TRUE
#> 3 12 -71.04509    9.084499   249411.4 0.4127300      TRUE     TRUE
#> 4 16 -71.98567    9.162725   242325.1 0.3969210      TRUE     TRUE
#> 5 20 -73.90174    9.275497   235349.8 0.3865204      TRUE     TRUE
```

``` r

plot(topic_search)
```

![](topic-mixtures_files/figure-html/topic-search-plot-1.png)

Mean coherence is -60 for four topics, -72 for 16, and -73.9 for 20. The
corresponding exclusivity values are 8.44, 9.16, and 9.28. Models with
4, 8, 12, 16 and 20 topics are on the diagnostic frontier. The detailed
example uses 16 topics to match the number used by Saqr et al. (2023).
This is an analytical choice for comparison, rather than a conclusion
established by the two diagnostics.

## A mixed-membership model of 16 topics

The fit produced by
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)
approximates the document–word count matrix by the product of a
document–topic factor and a topic–word factor. Both factors are
nonnegative. The multiplicative updates of Lee and Seung (2001) minimize
generalized Kullback–Leibler divergence. This objective is related to
the likelihood of probabilistic latent semantic analysis (Hofmann 1999;
Gaussier and Goutte 2005). The numerical optimization can reach a local
solution.

Topic word probabilities are obtained by normalizing each topic’s word
weights. Document topic shares are obtained by first multiplying the
document–topic weights by each topic’s total word mass and then
normalizing within documents. This adjustment makes the shares invariant
to reciprocal rescaling of the two factors. Each document’s topic shares
sum to one.

The model is fit from five random starts and the fit with the smallest
divergence is retained. To compare starts, topics are matched one-to-one
by the Hungarian algorithm using agreement between their ranked word
lists. The agreement score averages Jaccard similarity at depths one
through ten (Greene et al. 2014). A high score indicates reproducibility
of the top-word description across these starts. It does not measure
accuracy against known topics.

``` r

topic_model <- hg_topics(abstracts_hg, k = 16, nstart = 5, parallel = TRUE,
                         n_cores = 2, seed = 1)
topic_model
#> Topic model (KL factorization): 16 topics, 1000 documents, 3207 words; best of 5
#>   starts (divergence 241508, converged)
#>     topic prevalence documents agreement
#>   Topic 1 0.08840038  88.40038 0.6861776
#>   Topic 2 0.07518038  75.18038 0.6225615
#>   Topic 3 0.07446962  74.46962 0.6004790
#>   Topic 4 0.07374439  73.74439 0.1788560
#>   Topic 5 0.06811253  68.11253 0.4807136
#>   Topic 6 0.06804295  68.04295 0.4490327
#>   Topic 7 0.06673197  66.73197 0.4422984
#>   Topic 8 0.06033913  60.33913 0.5011180
#>   Topic 9 0.06006865  60.06865 0.3931975
#>  Topic 10 0.05912040  59.12040 0.3040027
#>                                             top_words
#>       online, students, learning, education, teaching
#>          school, children, education, health, schools
#>        teachers, teaching, online, students, learning
#>      faculty, teaching, learning, online, experiences
#>         students, learning, teaching, course, virtual
#>  education, educational, research, challenges, crisis
#>            learning, education, remote, higher, paper
#>      students, learning, self, satisfaction, efficacy
#>      learning, digital, students, education, distance
#>            social, community, public, education, work
#> ... 6 more rows
```

Prevalence is the mean topic share across documents. The `documents`
column sums those shares and can be read as a fractional document count.
It is not the number of abstracts exclusively assigned to the topic. The
most prevalent topic, described by online, students, learning,
education, teaching, has mean share 8.8%. The least prevalent, described
by learning, online, students, use, model, has mean share 4.1%. Mean
agreement across topics is 0.42. Low agreement warrants inspection of
the alternative fits and their convergence, rather than a substantive
interpretation of one run alone.

``` r

plot(topic_model)
```

![](topic-mixtures_files/figure-html/topic-model-plot-1.png)

## How mixed the abstracts are

A compact document summary uses the topic with the largest estimated
share. This dominant-topic label retains only one part of the document’s
mixture.

``` r

main_topics <- hg_get(topic_model, what = "documents")
head(main_topics)
#>                 node    topic     share
#> 1 2-s2.0-85082857029 Topic 14 0.5199659
#> 2 2-s2.0-85083678184 Topic 13 0.3343498
#> 3 2-s2.0-85085340620 Topic 14 0.3604295
#> 4 2-s2.0-85085481629 Topic 10 0.7868209
#> 5 2-s2.0-85085656133  Topic 2 0.3842988
#> 6 2-s2.0-85085770267 Topic 10 0.5834965
```

The median dominant-topic share is 0.53, with an interquartile range
from 0.4 to 0.72. Dominant shares reach at least 0.9 in 9.1% of
abstracts, while 44.5% have no share exceeding 0.5. These summaries
quantify concentration under this fitted model.

The example that follows concerns a document with substantial weight on
more than one topic. It selects the abstract with the largest
second-ranked topic share and displays its text alongside the shares of
at least 0.05.

``` r

shares <- hg_get(topic_model, what = "shares")
second_share <- tapply(shares$share, shares$node,
                       \(s) sort(s, decreasing = TRUE)[2])
largest_second <- which.max(second_share)
example_id <- names(largest_second)
```

``` r

example_shares <- subset(shares, node == example_id & share >= 0.05)
example_shares
#>                    node    topic     share
#> 1446 2-s2.0-85092757015  Topic 6 0.4963055
#> 1452 2-s2.0-85092757015 Topic 12 0.5036945
```

``` r

example_abstract <- subset(abstracts, doc == example_id)
with(example_abstract, writeLines(strwrap(abstract, 78)))
#> The Covid-19 pandemic has caused havoc in the world, radically changing our
#> lives and raising new and old questions, both existential and educational.
#> This pandemic has revealed the underbelly of South African society in general
#> and its education system more specifically-it has laid bare the gross
#> inequalities that are the legacies of apartheid and the consequences of
#> neoliberal capitalism. Drawing on ideas articulated in the four introductory
#> chapters of the International Handbook of Curriculum Research, edited by
#> William Pinar in, this article discusses Covid-19 and the prospects of
#> education in South Africa. The article shows how understanding the wisdom of
#> indigenous traditions along with the moral dimensions of education, race, and
#> the new technologies of surveillance, neoliberalism, and education can
#> provide a nuanced awareness of the nature of the Covid-19 pandemic. It then
#> explores the implications of such insights for the field of curriculum
#> studies and, where relevant, for the school curriculum. It concludes by
#> showing how these broad themes intersect and gel around the notion of
#> Ubuntu-currere.
```

This abstract assigns share 0.5 to the topic described by education,
students, new, article, research and 0.5 to the topic described by
education, educational, research, challenges, crisis. Reading the
abstract permits a substantive check of both descriptions. A
dominant-topic label would omit the second share from the summary.

## Topic quality

Each fitted topic is evaluated using the same coherence and exclusivity
definitions used in the candidate comparison. The reported topic size is
its fractional document count. These diagnostics can identify topics for
closer inspection, but they do not replace reading the underlying text.

``` r

model_quality <- hg_topic_quality(abstracts_hg, topics = topic_model)
model_quality
#>       topic     size n_words  coherence exclusivity coherence_type
#> 1   Topic 1 88.40038      10  -71.22053    9.518855          umass
#> 2   Topic 2 75.18038      10  -67.11492    9.217913          umass
#> 3   Topic 3 74.46962      10  -68.60210    9.336439          umass
#> 4   Topic 4 73.74439      10  -57.27428    9.272597          umass
#> 5   Topic 5 68.11253      10  -54.81160    9.101669          umass
#> 6   Topic 6 68.04295      10  -88.74302    9.040482          umass
#> 7   Topic 7 66.73197      10  -56.56336    8.936201          umass
#> 8   Topic 8 60.33913      10  -72.28098    9.308246          umass
#> 9   Topic 9 60.06865      10  -74.34842    9.264703          umass
#> 10 Topic 10 59.12040      10  -84.53067    9.165649          umass
#> 11 Topic 11 58.85449      10  -45.35392    9.237061          umass
#> 12 Topic 12 57.53036      10  -80.50458    8.712589          umass
#> 13 Topic 13 53.46319      10  -64.28676    9.048311          umass
#> 14 Topic 14 47.96755      10  -90.70717    9.377789          umass
#> 15 Topic 15 47.32822      10 -101.44970    9.027436          umass
#> 16 Topic 16 40.64580      10  -62.71235    9.078743          umass
#>    exclusivity_type
#> 1              frex
#> 2              frex
#> 3              frex
#> 4              frex
#> 5              frex
#> 6              frex
#> 7              frex
#> 8              frex
#> 9              frex
#> 10             frex
#> 11             frex
#> 12             frex
#> 13             frex
#> 14             frex
#> 15             frex
#> 16             frex
```

``` r

plot(model_quality)
```

![](topic-mixtures_files/figure-html/model-quality-plot-1.png)

## Topic combinations

Topic combinations provide another summary of document mixtures. The
first step defines which topics are considered present in each document.
Each resulting set can be represented as a hyperedge, with topics as
nodes. Identical combinations are counted across documents. This retains
the complete selected set, whereas a pairwise network retains only its
pairs.

The example treats a topic as present when its share is at least 0.2.
This threshold is more than three times the equal share of 1/16 and is
an explicit reporting choice. `min_size = 2` selects documents
containing at least two topics at or above that threshold; `top = Inf`
retains every observed combination. Related threshold-based topic
networks are used by Abuhay et al. (2017) and Cassi et al. (2017).

``` r

topic_sets <- hypergraph_membership(topic_model, threshold = 0.2, min_size = 2,
                               top = Inf)
combinations <- hg_get(topic_sets, what = "sets")
head(combinations)
#>           group         hyperedge               set size count share
#> 1 All documents Topic 1 + Topic 5 Topic 1 + Topic 5    2    14 0.014
#> 2 All documents Topic 2 + Topic 4 Topic 2 + Topic 4    2    14 0.014
#> 3 All documents Topic 1 + Topic 3 Topic 1 + Topic 3    2    13 0.013
#> 4 All documents Topic 5 + Topic 7 Topic 5 + Topic 7    2    12 0.012
#> 5 All documents Topic 1 + Topic 7 Topic 1 + Topic 7    2    11 0.011
#> 6 All documents Topic 6 + Topic 7 Topic 6 + Topic 7    2    11 0.011
```

At threshold 0.2, 63.6% of abstracts have at least two selected topics,
forming 220 distinct combinations. This proportion changes to 87.6% at
threshold 0.1 and 21.8% at threshold 0.3. The threshold is reported
together with the resulting counts.

The plot displays the eight most frequent combinations containing at
least three selected topics. Regions enclose topic sets, color indicates
the number of abstracts with that set, and node size summarizes
participation in the displayed combinations.

``` r

frequent_triples <- hypergraph_membership(topic_model, threshold = 0.2,
                                     min_size = 3, top = 8)
plot(frequent_triples, group = "All documents")
```

![](topic-mixtures_files/figure-html/topic-sets-plot-1.png)

Combinations can be counted separately by a document attribute through
the `group` argument. The following example reports the two most
frequent combinations within each publication year.

``` r

sets_by_year <- hypergraph_membership(topic_model, threshold = 0.2, min_size = 2,
                                 group = "year", top = 2)
hg_get(sets_by_year, what = "sets")
#>   group               hyperedge               set size count      share
#> 1  2020 2020: Topic 1 + Topic 5 Topic 1 + Topic 5    2     7 0.03932584
#> 2  2020 2020: Topic 5 + Topic 7 Topic 5 + Topic 7    2     5 0.02808989
#> 3  2021 2021: Topic 1 + Topic 3 Topic 1 + Topic 3    2    10 0.01545595
#> 4  2021 2021: Topic 2 + Topic 4 Topic 2 + Topic 4    2    10 0.01545595
#> 5  2022 2022: Topic 1 + Topic 4 Topic 1 + Topic 4    2     3 0.02097902
#> 6  2022 2022: Topic 6 + Topic 7 Topic 6 + Topic 7    2     3 0.02097902
#> 7  2023 2023: Topic 2 + Topic 3 Topic 2 + Topic 3    2     2 0.06451613
#> 8  2023 2023: Topic 2 + Topic 6 Topic 2 + Topic 6    2     2 0.06451613
```

## The network of topics

With the same presence threshold,
[`topic_network()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md)
connects two topics with a weight equal to the number of abstracts in
which both are selected. The plot retains weights at or above their
upper quartile. This network summarizes pairwise co-occurrence, while
the preceding hypergraph retains combinations of three or more topics as
units.

``` r

topic_pairs <- topic_network(abstracts_hg, topics = topic_model,
                             threshold = 0.2)
strong_pair <- with(topic_pairs, quantile(weight, 0.75))
network_view <- topic_network(abstracts_hg, topics = topic_model,
                                 threshold = 0.2, what = "network")
cograph::splot(network_view, minimum = strong_pair,
               edge_width_range = c(0.5, 6), node_fill = "#56B4E9",
               edge_color = "#0072B2")
```

![](topic-mixtures_files/figure-html/topic-network-1.png)

Without a threshold,
[`topic_network()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md)
instead calculates correlations between document topic shares, following
the simple topic-correlation approach described by Roberts et
al. (2019). Correlation and thresholded co-occurrence are different
definitions of a topic relation and should not be interpreted
interchangeably.

## A partition of the abstracts

A hard partition assigns exactly one cluster to each abstract. This can
be useful for group comparisons even when documents have mixed content,
provided that the loss of graded membership is explicit. For comparison,
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
returns a partition obtained by applying k-means to the embedding formed
from the eigenvectors associated with the 16 smallest eigenvalues of the
Zhou Laplacian. This clustering objective differs from the
word-reconstruction objective of the topic model.

``` r

clusters <- hg_cluster(abstracts_hg, k = 16, seed = 1)
cluster_quality <- hg_topic_quality(abstracts_hg, clusters = clusters)
cluster_quality
#>         topic size n_words coherence exclusivity coherence_type
#> 1   Cluster 1   38      10 -67.83622    8.978985          umass
#> 2   Cluster 2   62      10 -59.55725    7.714522          umass
#> 3   Cluster 3   59      10 -68.35206    8.198284          umass
#> 4   Cluster 4   62      10 -69.72891    8.324919          umass
#> 5   Cluster 5   47      10 -65.30582    7.862765          umass
#> 6   Cluster 6   65      10 -52.67708    7.702031          umass
#> 7   Cluster 7   54      10 -57.93257    7.642046          umass
#> 8   Cluster 8   57      10 -78.21341    8.554131          umass
#> 9   Cluster 9   59      10 -73.03950    8.606180          umass
#> 10 Cluster 10   39      10 -50.52683    8.662633          umass
#> 11 Cluster 11   80      10 -57.52759    8.203600          umass
#> 12 Cluster 12   98      10 -52.07976    8.750603          umass
#> 13 Cluster 13   86      10 -63.93897    8.660067          umass
#> 14 Cluster 14   75      10 -57.54563    8.089649          umass
#> 15 Cluster 15   72      10 -65.27108    8.561396          umass
#> 16 Cluster 16   47      10 -46.38611    8.490591          umass
#>    exclusivity_type
#> 1              frex
#> 2              frex
#> 3              frex
#> 4              frex
#> 5              frex
#> 6              frex
#> 7              frex
#> 8              frex
#> 9              frex
#> 10             frex
#> 11             frex
#> 12             frex
#> 13             frex
#> 14             frex
#> 15             frex
#> 16             frex
```

``` r

hg_agreement(clusters, main_topics, label = c("cluster", "topic"),
             method = c("ari", "nmi"))
#>      n agreement aligned       ari       nmi
#> 1 1000         0     338 0.1248904 0.2818622
```

Mean coherence and exclusivity are -61.6 and 8.31 for the spectral
clusters, compared with -71.3 and 9.17 for the topic model. The adjusted
Rand index between the cluster partition and the dominant-topic
partition is 0.12. This measures agreement between two hard summaries;
it does not compare the complete topic mixtures or establish which model
is more valid.

Symmetric nonnegative matrix factorization provides a different set of
graded memberships by approximating the document-similarity matrix
defined by the hypergraph Laplacian (Kuang et al. 2012; Hayashi et
al. 2020). The resulting nonnegative document weights are normalized
across clusters. They describe a factorization of similarity rather than
a generative model of word counts, and should therefore be distinguished
from the topic shares estimated above.

``` r

cluster_membership <- hg_cluster(abstracts_hg, k = 16, algorithm = "symnmf",
                                 seed = 1, nstart = 5, what = "membership")
subset(cluster_membership, node == "2-s2.0-85101300775" & membership >= 0.05)
#>                    node    cluster membership
#> 3921 2-s2.0-85101300775  Cluster 1 0.41228976
#> 3922 2-s2.0-85101300775  Cluster 2 0.18803882
#> 3926 2-s2.0-85101300775  Cluster 6 0.05312943
#> 3927 2-s2.0-85101300775  Cluster 7 0.05754630
#> 3928 2-s2.0-85101300775  Cluster 8 0.17202304
#> 3932 2-s2.0-85101300775 Cluster 12 0.07676237
```

For these similarity-based memberships, the median largest weight is
0.25, and 0.5% of documents have a largest weight of at least 0.9.
Compare these concentrations with the topic-model shares while retaining
the distinction between the two objectives and their different
membership interpretations.

## References

Abuhay, T. M., Kovalchuk, S. V., Bochenina, K., Kampis, G.,
Krzhizhanovskaya, V. V., & Lees, M. H. (2017). Analysis of computational
science papers from ICCS 2001-2016 using topic modeling and graph
theory. *Procedia Computer Science*, 108, 7-17.
<https://doi.org/10.1016/j.procs.2017.05.183>

Bischof, J. M., & Airoldi, E. M. (2012). Summarizing topical content
with word frequency and exclusivity. *Proceedings of the 29th
International Conference on Machine Learning*, 201-208.

Cassi, L., Lahatte, A., Rafols, I., Sautier, P., & de Turckheim, E.
(2017). Improving fitness: Mapping research priorities against societal
needs on obesity. *Journal of Informetrics*, 11(4), 1095-1113.
<https://doi.org/10.1016/j.joi.2017.09.010>

Gaussier, E., & Goutte, C. (2005). Relation between PLSA and NMF and
implications. *Proceedings of SIGIR 2005*, 601-602.
<https://doi.org/10.1145/1076034.1076148>

Greene, D., O’Callaghan, D., & Cunningham, P. (2014). How many topics?
Stability analysis for topic models. *Machine Learning and Knowledge
Discovery in Databases*, 498-513.
<https://doi.org/10.1007/978-3-662-44848-9_32>

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *Proceedings of CIKM 2020*,
495-504. <https://doi.org/10.1145/3340531.3412034>

Hofmann, T. (1999). Probabilistic latent semantic indexing. *Proceedings
of SIGIR 1999*, 50-57. <https://doi.org/10.1145/312624.312649>

Kuang, D., Ding, C., & Park, H. (2012). Symmetric nonnegative matrix
factorization for graph clustering. *Proceedings of the 2012 SIAM
International Conference on Data Mining*, 106-117.
<https://doi.org/10.1137/1.9781611972825.10>

Kuhn, H. W. (1955). The Hungarian method for the assignment problem.
*Naval Research Logistics Quarterly*, 2, 83-97.
<https://doi.org/10.1002/nav.3800020109>

Lee, D. D., & Seung, H. S. (2001). Algorithms for non-negative matrix
factorization. *Advances in Neural Information Processing Systems*, 13,
556-562.

Mimno, D., Wallach, H. M., Talley, E., Leenders, M., & McCallum, A.
(2011). Optimizing semantic coherence in topic models. *Proceedings of
EMNLP 2011*, 262-272.

Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package
for structural topic models. *Journal of Statistical Software*, 91(2),
1-40. <https://doi.org/10.18637/jss.v091.i02>

Roberts, M. E., Stewart, B. M., Tingley, D., Lucas, C., Leder-Luis, J.,
Gadarian, S. K., Albertson, B., & Rand, D. G. (2014). Structural topic
models for open-ended survey responses. *American Journal of Political
Science*, 58(4), 1064-1082. <https://doi.org/10.1111/ajps.12103>

Saqr, M., Raspopovic Milic, M., Pancheva, K., Jovic, J., Peltekova, E.
V., & Conde, M. Á. (2023). A multimethod synthesis of Covid-19 education
research: The tightrope between covidization and meaningfulness.
*Universal Access in the Information Society*, 23(3), 1163-1176.
<https://doi.org/10.1007/s10209-023-00989-w>

Zhou, D., Huang, J., & Schölkopf, B. (2006). Learning with hypergraphs:
Clustering, classification, and embedding. *Advances in Neural
Information Processing Systems*, 19, 1601-1608.
