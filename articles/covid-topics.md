# Topic structure of the COVID-19 education literature as a document-word hypergraph

This tutorial analyzes the document structure of a bibliographic corpus
using a word-based hypergraph. Documents are nodes, and words are
hyperedges linking the documents in which they occur. Spectral
clustering partitions the documents according to this structure.
Keywords, coherence measures, and representative abstracts are then used
to interpret the clusters; the algorithm does not assign substantive
topic meanings on its own.

The example uses the `covid` dataset distributed with sbert, containing
4,170 Scopus records on COVID-19 and education published between 2020
and 2024. The analysis retains the abstract text and publication year
for preprocessing and interpretation.

## Text cleaning

Bibliographic abstracts can contain HTML, citation markers, identifiers,
and publisher notices.
[`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md)
applies a defined set of text transformations: it decodes HTML entities,
removes tags and selected non-content strings, and standardizes
typographic characters. It preserves the input row alignment. Text with
an alphabetic-character share below `min_content` becomes an empty
string. The additional `remove` pattern below removes Scopus’s
missing-abstract placeholder.

``` r

abstracts <- clean_text(sbert::covid, column = "Abstract",
                        remove = "no abstract available", min_content = 0.5)
abstracts <- unique(abstracts)
```

Cleaning identifies 323 missing-abstract placeholders. After removal of
duplicate records, there are 3,670 records, including 4 empty abstracts.
Keeping these rows during cleaning preserves the alignment between text
and publication year. The hypergraph constructor subsequently excludes
documents without retained tokens.

## Hypergraph construction

With `construction = "bag"` and `nodes = "doc"`, each abstract is a node
and each retained word is a hyperedge. The default `weight = "n"` stores
the word count in each document–word incidence cell. Tokenization
lower-cases the text and keeps strings of letters and apostrophes.
Repeated words contribute to the cell count, while word order is
discarded. Documents without any retained token are excluded with a
warning.

``` r

stops <- c(stop_words_en(), "covid", "pandemic")
hg <- text_hypergraph(abstracts, column = "Abstract", stop_words = stops,
                      min_count = 5L)
hg
#> Text hypergraph: 3666 documents, 6249 words (documents as nodes, weight = n)
#> Hyperedges: 6249 (words); sizes 1-2595, median 14
#>    doc        word count weight
#>  doc_1      access     1      1
#>  doc_1 achievement     1      1
#>  doc_1       adapt     1      1
#>  doc_1   adaptable     1      1
#>  doc_1      answer     1      1
#>  doc_1      better     1      1
#>  doc_1      beyond     1      1
#>  doc_1       brief     1      1
#>  doc_1        care     3      3
#>  doc_1   caribbean     3      3
#> ... 293858 more rows
```

The stop list combines common English words with `covid` and `pandemic`,
which define the corpus subject and are removed by an explicit
analytical choice. `min_count = 5` retains words with at least five
occurrences across the corpus. The default storage rule uses a sparse
incidence matrix when the number of document–word cells reaches one
million; unobserved memberships are then not stored explicitly.

## Number of topics

The spectrum of the normalized hypergraph Laplacian provides a
diagnostic for choosing a clustering resolution (Zhou et al. 2006).
`what = "eigenvalues"` returns the smallest eigenvalues and the gap
after each. A relatively large gap after the kth eigenvalue is a
heuristic for considering k clusters. It is not a statistical test or a
unique estimate of the number of topics. The first gap concerns
separation from the zero eigenvalue and is excluded from the comparison
below.

``` r

spectrum <- hg_cluster(hg, k = 18, seed = 1, what = "eigenvalues")
spectrum
#>    index     value          gap
#> 1      1 0.0000000 0.8113038196
#> 2      2 0.8113038 0.0480040410
#> 3      3 0.8593079 0.0084390955
#> 4      4 0.8677470 0.0175362593
#> 5      5 0.8852832 0.0056688300
#> 6      6 0.8909520 0.0038366294
#> 7      7 0.8947887 0.0029403965
#> 8      8 0.8977291 0.0056250918
#> 9      9 0.9033542 0.0043884906
#> 10    10 0.9077427 0.0003524180
#> 11    11 0.9080951 0.0035253186
#> 12    12 0.9116204 0.0009959646
#> 13    13 0.9126164 0.0008624818
#> 14    14 0.9134788 0.0015562216
#> 15    15 0.9150351 0.0008349028
#> 16    16 0.9158700 0.0025157849
#> 17    17 0.9183857 0.0011256402
#> 18    18 0.9195114 0.0006761903
#> 19    19 0.9201876           NA
```

Among the inspected nontrivial gaps, the largest occur after indices 2
and 4, with values 0.0480 and 0.0175. These resolutions are candidates
for further inspection. The example instead uses 16 clusters to match
the number of topics in the published analysis of Saqr et al. (2023).
Using the same number permits a descriptive comparison. It does not
reproduce that topic model or validate the 16-cluster solution.

## Partition

In
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
the documents are embedded in eigenvectors associated with the smallest
Laplacian eigenvalues and k-means is applied to that embedding. The
default `type = "zhou"` uses binary hyperedge membership and unit
hyperedge weights for this object. The stored term counts therefore do
not determine this particular clustering. The returned table contains
one cluster label per document. Setting `seed` reproduces the k-means
fit.

``` r

topics <- hg_cluster(hg, k = 16, seed = 1)
head(topics)
#>       node   cluster
#> 1    doc_1 Cluster 1
#> 2   doc_10 Cluster 2
#> 3  doc_100 Cluster 3
#> 4 doc_1000 Cluster 4
#> 5 doc_1001 Cluster 2
#> 6 doc_1002 Cluster 5
```

## Topic description

The vocabulary of each cluster is described by
[`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md).
The returned table contains one row per cluster and word, with the
selected score, the proportion of the word’s corpus count assigned to
the cluster, and the number of cluster documents containing it. The
default mass score sums incidence weights within a cluster. With
count-weighted incidence, this is the word’s total count in the cluster.

``` r

hg_keywords(hg, topics)
#>  type cluster    size words                                                   
#>  mass Cluster 1  241  teachers, students, learning, education, teaching, st...
#>  mass Cluster 2  320  learning, online, teaching, students, education, teac...
#>  mass Cluster 3  154  learning, students, online, study, education, teachin...
#>  mass Cluster 4  194  education, health, students, social, learning, study,...
#>  mass Cluster 5  244  students, online, learning, teaching, education, stud...
#>  mass Cluster 6  244  students, learning, education, study, online, teacher...
#>  mass Cluster 7  260  education, higher, students, learning, social, educat...
#>  mass Cluster 8  244  education, online, learning, students, teaching, stud...
#>  mass Cluster 9  279  learning, online, students, education, study, teachin...
#>  mass Cluster 10 240  education, learning, students, school, online, educat...
#>  mass Cluster 11 277  students, learning, online, teaching, education, face...
#>  mass Cluster 12 249  education, learning, students, teaching, educational,...
#>  mass Cluster 13 161  students, learning, medical, online, education, teach...
#>  mass Cluster 14 246  education, students, learning, teaching, social, arti...
#>  mass Cluster 15 140  education, learning, research, online, teaching, stud...
#>  mass Cluster 16 173  medical, students, education, health, clinical, learn...
#> 160 rows in the returned long table (rank, score, share, n_docs)
```

The default ranking emphasizes common terms such as learning, students,
education, online, and teaching. A more concentrated vocabulary is
obtained by ranking by `share`, the fraction of each word’s corpus count
occurring in the cluster. This is a word-level concentration measure,
not the proportion of cluster documents containing the word. The
`min_docs` threshold excludes words with insufficient document support.
Several scoring methods can be requested together for comparison.

``` r

words <- hg_keywords(hg, topics, type = c("frequency", "ctfidf", "centrality"),
                     sort_by = "share", min_docs = 15)
words
#>  type       cluster    size words                                             
#>  frequency  Cluster 1  241  parent, childhood, parents, child, children's, ...
#>  frequency  Cluster 2  320  agency, notes, grounded, equitable, reflective,...
#>  frequency  Cluster 3  154  tam, pls, equation, squares, expectancy, sem, i...
#>  frequency  Cluster 4  194  distribution, infection, prevent, prevention, s...
#>  frequency  Cluster 5  244  switch, spring, moved, campuses, semester, camp...
#>  frequency  Cluster 6  244  alpha, cronbach's, reliability, validity, varia...
#>  frequency  Cluster 7  260  market, industry, mobility, argues, funding, cr...
#>  frequency  Cluster 8  244  sectors, india, mode, down, switch, governments...
#>  frequency  Cluster 9  279  library, nigeria, whatsapp, indonesia, google, ...
#>  frequency  Cluster 10 240  households, household, districts, disparities, ...
#>  frequency  Cluster 11 277  lab, experiments, chemistry, laboratory, labora...
#>  frequency  Cluster 12 249  methodological, methodologies, sustainable, spa...
#>  frequency  Cluster 13 161  dental, agreed, p, surgery, examination, likert...
#>  frequency  Cluster 14 246  my, stories, justice, co, essay, collective, na...
#>  frequency  Cluster 15 140  scopus, articles, databases, systematic, review...
#>  frequency  Cluster 16 173  resident, residents, patients, residency, surgi...
#>  ctfidf     Cluster 1  241  parent, childhood, parents, child, children's, ...
#>  ctfidf     Cluster 2  320  agency, notes, grounded, equitable, reflective,...
#>  ctfidf     Cluster 3  154  tam, pls, equation, squares, expectancy, sem, i...
#>  ctfidf     Cluster 4  194  distribution, prevent, infection, severe, preve...
#>  ctfidf     Cluster 5  244  switch, spring, moved, campuses, semester, inst...
#>  ctfidf     Cluster 6  244  alpha, cronbach's, reliability, anova, validity...
#>  ctfidf     Cluster 7  260  market, industry, mobility, argues, funding, cr...
#>  ctfidf     Cluster 8  244  sectors, mode, india, down, switch, governments...
#>  ctfidf     Cluster 9  279  library, whatsapp, nigeria, indonesia, google, ...
#>  ctfidf     Cluster 10 240  households, districts, household, disparities, ...
#>  ctfidf     Cluster 11 277  lab, experiments, chemistry, laboratory, labora...
#>  ctfidf     Cluster 12 249  methodologies, methodological, sustainable, spa...
#>  ctfidf     Cluster 13 161  agreed, dental, p, likert, score, scores, exami...
#>  ctfidf     Cluster 14 246  my, stories, justice, co, collective, essay, na...
#>  ctfidf     Cluster 15 140  scopus, articles, databases, systematic, review...
#>  ctfidf     Cluster 16 173  resident, residents, patients, residency, surgi...
#>  centrality Cluster 1  241  childhood, parent, parents, child, children's, ...
#>  centrality Cluster 2  320  agency, notes, teacher, equitable, reflective, ...
#>  centrality Cluster 3  154  tam, pls, equation, sem, expectancy, squares, i...
#>  centrality Cluster 4  194  distribution, infection, prevent, sars, prevent...
#>  centrality Cluster 5  244  spring, switch, semester, moved, instruction, c...
#>  centrality Cluster 6  244  alpha, cronbach's, reliability, anova, validity...
#>  centrality Cluster 7  260  market, mobility, industry, argues, funding, bu...
#>  centrality Cluster 8  244  mode, sectors, india, institutions, down, secto...
#>  centrality Cluster 9  279  library, nigeria, whatsapp, indonesia, google, ...
#>  centrality Cluster 10 240  households, districts, household, disparities, ...
#>  centrality Cluster 11 277  lab, experiments, chemistry, laboratory, labora...
#>  centrality Cluster 12 249  methodologies, methodological, sustainable, spa...
#>  centrality Cluster 13 161  dental, p, score, agreed, examination, surgery,...
#>  centrality Cluster 14 246  my, stories, justice, co, collective, essay, i,...
#>  centrality Cluster 15 140  scopus, articles, databases, systematic, review...
#>  centrality Cluster 16 173  resident, residents, patients, residency, surgi...
#> 480 rows in the returned long table (rank, score, share, n_docs)
```

The three requested scores are within-cluster frequency, class-based
tf-idf (`ctfidf`; Grootendorst 2022), and centrality in the cluster’s
word hypergraph. PageRank is the default centrality for this keyword
calculation. Because the table is sorted by `share`, that column governs
the primary ranking even when several scores are requested. Inspect the
keywords alongside sample abstracts before assigning topic names. A
keyword list alone does not establish that a cluster represents a
single, coherent literature.

The keyword plot displays one panel per cluster and scoring method.
Compare both the ranking and the underlying document support.

``` r

plot(words, value = "share")
```

![](covid-topics_files/figure-html/name-plot-1.png)

The clusters and their keywords form a hypergraph. Each cluster is a
hyperedge over its five highest-ranked words by class-based tf-idf, and
a word ranked highly in several clusters belongs to several hyperedges.

``` r

top_words <- hg_keywords(hg, topics, type = "ctfidf", n = 5)
keyword_sets <- hypergraph_membership(top_words, node = "word",
                                      hyperedge = "cluster")
keyword_sets
#> Hypergraph: 32 nodes, 16 hyperedges (sizes 5: 16)
#> Source: group membership (node = word, hyperedge = cluster)
#>   hyperedge size                                              members
#>   Cluster 1    5        children, parents, school, students, teachers
#>  Cluster 10    5      children, education, learning, school, students
#>  Cluster 11    5         course, learning, online, students, teaching
#>  Cluster 12    5 education, educational, learning, students, teaching
#>  Cluster 13    5             clinical, learning, medical, p, students
#>  Cluster 14    5                article, crisis, education, i, social
#>  Cluster 15    5      articles, education, learning, research, review
#>  Cluster 16    5            care, clinical, health, medical, training
#>   Cluster 2    5       learning, online, students, teachers, teaching
#>   Cluster 3    5         intention, learning, online, students, study
#> ... 6 more rows
```

``` r

plot(keyword_sets)
```

![Sixteen clusters plotted as hyperedges over their highest-ranked
words](covid-topics_files/figure-html/name-sets-plot-1.png)

Each region encloses the words of one cluster. Of the 32 words, 13
belong to more than one cluster, and students belongs to 12. Regions
that overlap share general vocabulary. A region that stands apart has a
vocabulary of its own.

## Topic sizes

[`hg_topic_sizes()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_sizes.md)
returns the number and proportion of documents assigned to each cluster.
Its optional `weights` argument takes a numeric vector named by document
identifier, permitting summaries weighted by quantities such as citation
count. Weighted shares describe that chosen quantity and have a
different denominator from document shares.

``` r

sizes <- hg_topic_sizes(hg, topics)
sizes
#>         topic   n      share
#> 1   Cluster 1 241 0.06573923
#> 2   Cluster 2 320 0.08728860
#> 3   Cluster 3 154 0.04200764
#> 4   Cluster 4 194 0.05291871
#> 5   Cluster 5 244 0.06655756
#> 6   Cluster 6 244 0.06655756
#> 7   Cluster 7 260 0.07092199
#> 8   Cluster 8 244 0.06655756
#> 9   Cluster 9 279 0.07610475
#> 10 Cluster 10 240 0.06546645
#> 11 Cluster 11 277 0.07555919
#> 12 Cluster 12 249 0.06792144
#> 13 Cluster 13 161 0.04391708
#> 14 Cluster 14 246 0.06710311
#> 15 Cluster 15 140 0.03818876
#> 16 Cluster 16 173 0.04719040
plot(sizes)
```

![](covid-topics_files/figure-html/sizes-1.png)

## Topic coherence and exclusivity

[`hg_topic_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_quality.md)
returns coherence and exclusivity measures for the most probable words
of each cluster, measures also used in topic-model analysis (Roberts et
al. 2019). These measures support a comparison when the corpus,
vocabulary, number of top words, and scoring conventions are held fixed.

UMass coherence evaluates document co-occurrence for pairs of top-ranked
words (Mimno et al. 2011). The implementation follows the smoothing
convention used by `stm`: it adds 0.01 to both the joint document count
and the document count of the earlier-ranked word, then sums the
logarithms of their ratios. The score is nonpositive. Values nearer zero
indicate stronger co-occurrence among the selected words.

FREX combines frequency and exclusivity ranks through a weighted
harmonic mean (Bischof and Airoldi 2012). The topic summary sums these
values over the selected top words. A larger value favors words that are
both relatively frequent within the topic and concentrated in that
topic.

``` r

quality <- hg_topic_quality(hg, topics, min_docs = 15)
quality
#>         topic size n_words coherence exclusivity coherence_type
#> 1   Cluster 1  241      10 -65.47237    8.445714          umass
#> 2   Cluster 2  320      10 -55.86796    8.245421          umass
#> 3   Cluster 3  154      10 -57.14560    8.909410          umass
#> 4   Cluster 4  194      10 -48.31906    6.939603          umass
#> 5   Cluster 5  244      10 -50.60113    8.419833          umass
#> 6   Cluster 6  244      10 -40.28778    8.250771          umass
#> 7   Cluster 7  260      10 -53.02862    7.440263          umass
#> 8   Cluster 8  244      10 -48.67056    8.545693          umass
#> 9   Cluster 9  279      10 -43.13260    8.625247          umass
#> 10 Cluster 10  240      10 -66.08162    7.861031          umass
#> 11 Cluster 11  277      10 -49.06368    8.040109          umass
#> 12 Cluster 12  249      10 -44.92651    7.461079          umass
#> 13 Cluster 13  161      10 -64.97428    8.526864          umass
#> 14 Cluster 14  246      10 -73.69728    7.424721          umass
#> 15 Cluster 15  140      10 -77.18532    8.396336          umass
#> 16 Cluster 16  173      10 -80.70189    8.777735          umass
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
plot(quality)
```

![](covid-topics_files/figure-html/quality-1.png)

Read the two measures together and inspect individual documents. High
coherence and exclusivity indicate a concentrated, co-occurring
vocabulary under these definitions, but do not establish thematic
validity. Low coherence can indicate heterogeneous content, sparse
occurrence, or preprocessing effects. `coherence = "npmi"` selects
normalized pointwise mutual information; `words =` supplies word lists
from another model.

## Soft membership

[`hg_membership()`](https://pak.dynasite.org/hypergraphs/reference/hg_membership.md)
provides a graded description of the hard partition in the spectral
embedding. It computes each cluster center as the mean of its document
positions, then assigns weights proportional to inverse squared distance
and normalizes them over clusters. This uses the fuzzy c-means weighting
formula with fuzziness two (Bezdek 1981), with the partition centers
held fixed. Coincident centers share the weight equally. These are
geometric membership weights, not estimated topic probabilities.

``` r

membership <- hg_membership(hg, topics)
head(membership, 16)
#>     node   cluster      topic membership
#> 1  doc_1 Cluster 1  Cluster 1 0.18232223
#> 2  doc_1 Cluster 1  Cluster 2 0.10387751
#> 3  doc_1 Cluster 1  Cluster 3 0.03432675
#> 4  doc_1 Cluster 1  Cluster 4 0.05764181
#> 5  doc_1 Cluster 1  Cluster 5 0.04993895
#> 6  doc_1 Cluster 1  Cluster 6 0.04862186
#> 7  doc_1 Cluster 1  Cluster 7 0.06366008
#> 8  doc_1 Cluster 1  Cluster 8 0.04646635
#> 9  doc_1 Cluster 1  Cluster 9 0.05239433
#> 10 doc_1 Cluster 1 Cluster 10 0.07949018
#> 11 doc_1 Cluster 1 Cluster 11 0.03558202
#> 12 doc_1 Cluster 1 Cluster 12 0.05603934
#> 13 doc_1 Cluster 1 Cluster 13 0.03570918
#> 14 doc_1 Cluster 1 Cluster 14 0.05119720
#> 15 doc_1 Cluster 1 Cluster 15 0.05658415
#> 16 doc_1 Cluster 1 Cluster 16 0.04614808
plot(membership)
```

![](covid-topics_files/figure-html/membership-1.png)

Membership weights sum to one for each document. With 16 clusters, the
equal-weight reference is 0.0625. The median weight assigned to a
document’s hard cluster is 0.14, or 2.3 times that reference. For
inverse-squared-distance weights, the square root of a membership ratio
equals the inverse ratio of the corresponding distances. For the first
document, the distance to Cluster 2 relative to Cluster 1 is 1.3, and
the ratio for Cluster 3 is 2.3. The median relative separation between
the nearest and second-nearest centers is 17%. These results describe
separation in the chosen embedding, not certainty about substantive
topic membership. The boxplots show the distribution of weights assigned
to each cluster by its own documents.

## Relations between topics

[`topic_network()`](https://pak.dynasite.org/hypergraphs/reference/topic_network.md)
returns a comparison of clusters based on their retained vocabulary. For
each cluster, a vector gives the number of documents containing each
word. The unnormalized relation between two clusters is the dot product
of these vectors. With `similarity = "cosine"`, the relation is divided
by the product of their vector norms. The result describes vocabulary
similarity and ranges from zero to one for these nonnegative vectors.
`what = "network"` returns an object for network plotting.

``` r

relations <- topic_network(hg, clusters = topics, similarity = "cosine")
head(relations)
#>      source    target    weight
#> 1 Cluster 1 Cluster 2 0.8720399
#> 2 Cluster 1 Cluster 3 0.7437745
#> 3 Cluster 1 Cluster 4 0.7915377
#> 4 Cluster 1 Cluster 5 0.8333821
#> 5 Cluster 1 Cluster 6 0.8171998
#> 6 Cluster 1 Cluster 7 0.7490807
upper_quartile <- quantile(relations$weight, 0.75, names = FALSE)
```

The 120 reported similarities range from 0.58 to 0.90. The figure
retains edges at or above the upper quartile, 0.82. Line width
represents similarity. The spring layout provides a visual arrangement
of these relations. Plotted distances are not the cosine similarities
themselves.

``` r

network <- topic_network(hg, clusters = topics, similarity = "cosine",
                         what = "network")
cograph::splot(network, layout = "spring", minimum = upper_quartile,
               edge_width_range = c(0.5, 8))
```

![](covid-topics_files/figure-html/relations-plot-1.png)

## Summary

The analysis partitions 3,666 abstracts into 16 clusters and describes
them using vocabulary, sizes, and graded memberships. The eigenvalue
diagnostic identifies other candidate resolutions, while 16 was chosen
for comparison with a published topic analysis. These are distinct
reasons for choosing a cluster count.

Substantive use of a partition requires inspection of representative
abstracts, comparison of alternative resolutions and preprocessing
choices, and assessment of stability across fits. Keyword concentration,
coherence, and geometric membership are complementary diagnostics; none
alone establishes that the clusters are the research field’s underlying
topics.

## References

Bezdek, J. C. (1981). *Pattern Recognition with Fuzzy Objective Function
Algorithms*. Plenum.

Bischof, J. M., & Airoldi, E. M. (2012). Summarizing topical content
with word frequency and exclusivity. *Proceedings of the 29th
International Conference on Machine Learning*, 201-208.

Bouma, G. (2009). Normalized (pointwise) mutual information in
collocation extraction. *Proceedings of GSCL*, 31-40.

Grootendorst, M. (2022). BERTopic: Neural topic modeling with a
class-based TF-IDF procedure. arXiv:2203.05794.

Lau, J. H., Newman, D., & Baldwin, T. (2014). Machine reading tea
leaves: Automatically evaluating topic coherence and topic model
quality. *Proceedings of the 14th Conference of the European Chapter of
the Association for Computational Linguistics*, 530-539.

Mimno, D., Wallach, H. M., Talley, E., Leenders, M., & McCallum, A.
(2011). Optimizing semantic coherence in topic models. *Proceedings of
the 2011 Conference on Empirical Methods in Natural Language
Processing*, 262-272.

Roberts, M. E., Stewart, B. M., & Tingley, D. (2019). stm: An R package
for structural topic models. *Journal of Statistical Software*, 91(2),
1-40. <https://doi.org/10.18637/jss.v091.i02>

Saqr, M., Raspopovic Milic, M., Pancheva, K., Jovic, J., Peltekova, E.
V., & Conde, M. Á. (2023). A multimethod synthesis of Covid-19 education
research: The tightrope between covidization and meaningfulness.
*Universal Access in the Information Society*.

van Eck, N. J., & Waltman, L. (2009). How to normalize cooccurrence
data? An analysis of some well-known similarity measures. *Journal of
the American Society for Information Science and Technology*, 60(8),
1635-1651.

Zhou, D., Huang, J., & Schölkopf, B. (2006). Learning with hypergraphs:
Clustering, classification, and embedding. *Advances in Neural
Information Processing Systems 19*.
