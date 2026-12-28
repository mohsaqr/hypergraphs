# Constructions of a text hypergraph

A text hypergraph is defined by both its node types and the relation
represented by a hyperedge. A document can link its words, a word can
link the documents containing it, and a sentence or token window can
link words within a smaller textual unit. An alternative uses document
embeddings to define groups of nearby documents. These constructions
encode different relations and can therefore produce different measures
and partitions.

This tutorial compares the four constructions available through
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md):
`"bag"`, `"window"`, `"sentence"`, and `"knn"`. Three short documents
first illustrate their memberships. A corpus of 165 abstracts then shows
how the representation affects word centrality and document clustering.

## Three documents

The three documents share several terms. Removing the common words
listed by
[`stop_words_en()`](https://pak.dynasite.org/hypergraphs/reference/stop_words_en.md)
makes their retained memberships easier to inspect. This preprocessing
is applied before the hyperedges are formed.

``` r

docs <- c(
  online   = "Students learn online. Teachers prepare online lessons.",
  assess   = "Teachers assess students. Online assessment needs feedback.",
  distance = "Distance learning needs feedback. Students value feedback."
)
stops <- stop_words_en()
```

### Bag of words

The bag-of-words construction discards word order and records word
counts within documents. With `nodes = "word"`, words are nodes and each
document is a hyperedge containing its retained words. This orientation
is used for document-level word hypergraphs such as those considered by
Ding et al. (2020).

``` r

bag_word <- text_hypergraph(docs, nodes = "word", stop_words = stops)
bag_word
#> Text hypergraph: 3 documents, 13 words (words as nodes, weight = n)
#> Hyperedges: 3 (documents); sizes 6-7, median 6
#>       doc       word count weight
#>    assess     assess     1      1
#>    assess assessment     1      1
#>    assess   feedback     1      1
#>    assess      needs     1      1
#>    assess     online     1      1
#>    assess   students     1      1
#>    assess   teachers     1      1
#>  distance   distance     1      1
#>  distance   feedback     2      2
#>  distance   learning     1      1
#> ... 9 more rows
```

Each enclosed region represents the retained words of one document.

``` r

plot(bag_word)
```

![Three documents plotted as hyperedges over their
words](text-constructions_files/figure-html/bag-word-plot-1.png)

The regions overlap at shared words. students occurs in all three
documents, and feedback, needs, online and teachers occurs in two. Each
remaining word belongs to one document. The figure displays membership,
while the incidence weights retain repeated word counts.

With `nodes = "doc"`, documents become nodes and each word becomes a
hyperedge containing its documents. This orientation is used for
document clustering and classification (Hayashi et al. 2020). Its
weighted incidence matrix is the transpose of the word-oriented matrix.
The two hypergraphs are therefore dual representations (Berge 1989), and
[`dual_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/dual_hypergraph.md)
converts between them.

``` r

bag_doc <- text_hypergraph(docs, stop_words = stops)
dual_hypergraph(bag_doc)
#> Text hypergraph: 3 documents, 13 words (words as nodes, weight = n)
#> Hyperedges: 3 (documents); sizes 6-7, median 6
#>       doc       word count weight
#>    assess     assess     1      1
#>    assess assessment     1      1
#>    assess   feedback     1      1
#>    assess      needs     1      1
#>    assess     online     1      1
#>    assess   students     1      1
#>    assess   teachers     1      1
#>  distance   distance     1      1
#>  distance   feedback     2      2
#>  distance   learning     1      1
#> ... 9 more rows
```

The dual has 13 word nodes and 3 document hyperedges. Its incidence
matches `bag_word`, which was constructed directly in that orientation.

The default incidence weight is a within-document count. With
`weight = "tfidf"`, that count is multiplied by the smoothed inverse
document frequency `log((1 + N) / (1 + df)) + 1`, where `N` is the
number of retained documents and `df` is the number containing the word.
A word in every document has multiplier one; less widely distributed
words have larger multipliers. This convention should be stated when
comparing tf-idf representations across software.

``` r

bag_tfidf <- text_hypergraph(docs, nodes = "word", weight = "tfidf",
                             stop_words = stops)
hg_get(bag_tfidf, what = "vocabulary")
#>          word count doc_freq      idf
#> 1      assess     1        1 1.693147
#> 2  assessment     1        1 1.693147
#> 3    distance     1        1 1.693147
#> 4    feedback     3        2 1.287682
#> 5       learn     1        1 1.693147
#> 6    learning     1        1 1.693147
#> 7     lessons     1        1 1.693147
#> 8       needs     2        2 1.287682
#> 9      online     3        2 1.287682
#> 10    prepare     1        1 1.693147
#> 11   students     3        3 1.000000
#> 12   teachers     2        2 1.287682
#> 13      value     1        1 1.693147
```

For this corpus, the inverse-document-frequency multiplier is 1 for a
word in all three documents and 1.69 for a word in one document. The
vocabulary table reports the counts, document frequencies, and
multipliers used in the construction.

### Windows of words

The window construction forms a hyperedge from the distinct words in
each run of consecutive retained tokens. Window positions remain within
individual documents. Sliding windows advance by one token; tumbling
windows advance by the window length and can include a shorter final
segment. Identical member sets are combined. Their incidence weights
summarize how often the retained set occurs across windows. This defines
local co-occurrence after preprocessing, rather than preserving the
complete sequence within a hyperedge.

``` r

tumbling <- text_hypergraph(docs, construction = "window", window = 3,
                            window_mode = "tumbling", stop_words = stops)
tumbling
#> Text hypergraph: 3 documents, 13 words
#>   (windowed hyperedges: w = 3, tumbling, 9 windows)
#> Hyperedges: 8 (distinct windows); sizes 1-3, median 3
#>                      edge       word weight
#>  assess+students+teachers     assess      1
#>  assess+students+teachers   students      1
#>  assess+students+teachers   teachers      1
#>   assessment+needs+online assessment      1
#>   assessment+needs+online      needs      1
#>   assessment+needs+online     online      1
#>   distance+learning+needs   distance      1
#>   distance+learning+needs   learning      1
#>   distance+learning+needs      needs      1
#>                  feedback   feedback      2
#> ... 10 more rows
```

The plot displays each distinct window set as an enclosed region and
shows its frequency.

``` r

plot(tumbling)
```

![Tumbling windows of three words plotted as
hyperedges](text-constructions_files/figure-html/window-plot-1.png)

After stop-word removal, each document contains seven tokens. With
tumbling windows of length three, it contributes two full windows and
one single-token segment. The last segments of the second and third
documents both contain `feedback` and are combined with count two. The
word `lessons` has no other word in its segment. Sliding windows produce
13 distinct sets, compared with 8 for tumbling windows. The difference
reflects the change in window positions.

### Sentences

The sentence construction creates one hyperedge per nonempty sentence
segment. This implementation splits text at `.`, `!`, `?`, and `;`, then
records within-segment word counts. It is a punctuation-based
approximation to sentence boundaries, so abbreviations and other special
cases may require preprocessing. Sentence hypergraphs are one of the
constructions used by Ding et al. (2020).

``` r

sentences <- text_hypergraph(docs, construction = "sentence",
                             stop_words = stops)
hg_get(sentences, what = "sentences")
#>         edge      doc sentence n_tokens
#> 1   online#1   online        1        3
#> 2   online#2   online        2        4
#> 3   assess#1   assess        1        3
#> 4   assess#2   assess        2        4
#> 5 distance#1 distance        1        4
#> 6 distance#2 distance        2        3
```

The sentence table identifies each segment’s document, position, and
retained token count. The table allows verification that the
segmentation matches the intended textual units.

``` r

plot(sentences)
```

![Six sentences plotted as hyperedges over their
words](text-constructions_files/figure-html/sentence-plot-1.png)

The example produces six sentence segments. `teachers` and `prepare`
share a segment, whereas `teachers` and `feedback` share a document but
not a segment. The sentence construction therefore imposes a more local
co-occurrence relation than the bag-of-words construction.

### Nearest neighbors in an embedding space

The k-nearest-neighbor construction uses document embeddings as its
input. It forms one hyperedge per document, containing that document and
its `k` nearest neighbors by cosine similarity. The resulting relations
depend on the encoder and neighborhood size; cosine proximity is an
operational measure of similarity, not a direct measurement of meaning.
Feature-based hyperedge construction is also used in hypergraph neural
networks (Feng et al. 2019). The corpus below provides precomputed
embeddings.

## The corpus

`covid_abstracts` contains 165 research abstracts about COVID-19 and
education. `covid_embeddings` contains their aligned `all-MiniLM-L6-v2`
embeddings, with 384 coordinates per abstract. The document identifiers
must align when embeddings are supplied to the constructor.

Vocabulary filtering changes both membership and incidence weights.
`stop_words` removes specified terms, `min_count` sets a
corpus-frequency threshold, and `min_chars` sets a minimum token length.
`max_words` caps vocabulary size; `coverage` selects frequent words
until a specified share of tokens is represented. The following example
uses a common stop list, `min_count = 3`, and `min_chars = 3` for the
token-based constructions.

``` r

stops <- c(stop_words_en(), "using", "used", "use", "based", "results",
           "study", "research", "paper", "article", "findings", "data")
corpus_doc <- text_hypergraph(covid_abstracts, column = "abstract",
                              id = "doc", weight = "tfidf",
                              stop_words = stops, min_count = 3L,
                              min_chars = 3L)
#> vocabulary pruned to 1426 of 3975 words, retaining 81.61% of tokens
head(hg_get(corpus_doc, what = "vocabulary"), 8)
#>            word count doc_freq      idf
#> 1       ability     8        7 4.032546
#> 2          able     5        5 4.320228
#> 3      academic    47       30 2.678001
#> 4     academics     5        3 4.725693
#> 5    acceptance     3        1 5.418841
#> 6        access    18       13 3.472930
#> 7 accessibility     9        6 4.166078
#> 8    accordance     3        3 4.725693
```

There are 4,114 distinct tokens before these filters and 4,032 after
stop-word removal. The combined count and length thresholds retain
1,426. Keeping the vocabulary filters fixed helps isolate differences
arising from the textual unit used for hyperedge construction.

``` r

corpus_word <- text_hypergraph(covid_abstracts, column = "abstract",
                               id = "doc", nodes = "word", weight = "tfidf",
                               stop_words = stops, min_count = 3L,
                               min_chars = 3L)
#> vocabulary pruned to 1426 of 3975 words, retaining 81.61% of tokens
corpus_window <- text_hypergraph(covid_abstracts, column = "abstract",
                                 id = "doc", construction = "window",
                                 window = 3, stop_words = stops,
                                 min_count = 3L, min_chars = 3L)
#> vocabulary pruned to 1426 of 3975 words, retaining 81.61% of tokens
corpus_sentence <- text_hypergraph(covid_abstracts, column = "abstract",
                                   id = "doc", construction = "sentence",
                                   stop_words = stops, min_count = 3L,
                                   min_chars = 3L)
#> vocabulary pruned to 1426 of 3975 words, retaining 81.61% of tokens
corpus_knn <- text_hypergraph(covid_abstracts, column = "abstract",
                              id = "doc", construction = "knn", k = 10,
                              embeddings = covid_embeddings)
```

The five representations differ in their dimensions. The
document-oriented bag has 165 nodes and 1,426 word hyperedges, with mean
size 7.2. Its dual has 165 document hyperedges, with mean size 61.8. The
window construction has 13,120 distinct sets, and the sentence
construction has 1,456 segments, with mean size 9.4. Each kNN hyperedge
has 11 documents.

Among word pairs, pairwise participation is 22% for document
co-occurrence, 6% for sentence co-occurrence, and 2.1% for token-window
co-occurrence. These proportions have different relational definitions
despite sharing the same word nodes.

## Central words under three constructions

Each word-oriented construction is analyzed with clique-motif
eigenvector centrality (Benson 2019). Its adjacency weight is the number
of hyperedges shared by two words. It uses binary membership rather than
the numerical incidence weights. The next tables rank the first ten
words under this definition. In the window representation, identical
sets have already been collapsed, which also affects the interpretation
of shared-edge counts.

``` r

hg_centrality(corpus_word, type = "clique", sort_by = "clique", n = 10)
#>           node    clique
#> 1        covid 0.2816840
#> 2     pandemic 0.2725503
#> 3    education 0.2510500
#> 4     students 0.1938140
#> 5     learning 0.1920954
#> 6       online 0.1718855
#> 7     teaching 0.1664281
#> 8  educational 0.1168923
#> 9     teachers 0.1091681
#> 10  challenges 0.1089907
```

``` r

hg_centrality(corpus_window, type = "clique", sort_by = "clique", n = 10)
#>         node    clique
#> 1      covid 0.4105486
#> 2   pandemic 0.3980188
#> 3  education 0.3055008
#> 4     online 0.2837621
#> 5   learning 0.2698000
#> 6   teaching 0.2280932
#> 7   students 0.2049750
#> 8   teachers 0.1348209
#> 9     higher 0.1314352
#> 10  distance 0.1246702
```

``` r

hg_centrality(corpus_sentence, type = "clique", sort_by = "clique", n = 10)
#>          node    clique
#> 1       covid 0.3535090
#> 2    pandemic 0.3284308
#> 3   education 0.3188085
#> 4    learning 0.2634389
#> 5      online 0.2630279
#> 6    students 0.2598502
#> 7    teaching 0.2303710
#> 8    teachers 0.1817948
#> 9  challenges 0.1103918
#> 10     higher 0.1067574
```

The three top-ten lists share 8 words: covid, pandemic, education,
students, learning, online, teaching and teachers. Terms appearing only
in the window list include distance, while terms appearing only in the
bag list include educational.

The word `distance` ranks 10th under the window construction, 16th under
the sentence construction, and 146th under the bag construction. Of its
53 occurrences, 50 are followed by `education` or `learning` in the
processed token sequences. This provides a concrete example of local
co-occurrence that can affect a window-based ranking. It does not
establish that window centrality is a general measure of phrase
importance.

## Groups of documents under two constructions

The document-oriented bag and the embedding kNN hypergraph are compared
for document clustering. Both have documents as nodes. The example uses
the random-walk Laplacian of Hayashi et al. (2020) and requests four
clusters. `seed = 1` makes the k-means initialization reproducible.
[`hg_topic_sizes()`](https://pak.dynasite.org/hypergraphs/reference/hg_topic_sizes.md)
then reports each cluster’s document count.

``` r

bag_groups <- hg_cluster(corpus_doc, k = 4, type = "random_walk", seed = 1)
hg_topic_sizes(corpus_doc, bag_groups)
#>       topic  n     share
#> 1 Cluster 1 16 0.0969697
#> 2 Cluster 2 43 0.2606061
#> 3 Cluster 3 30 0.1818182
#> 4 Cluster 4 76 0.4606061
knn_groups <- hg_cluster(corpus_knn, k = 4, type = "random_walk", seed = 1)
hg_topic_sizes(corpus_knn, knn_groups)
#>       topic  n     share
#> 1 Cluster 1 41 0.2484848
#> 2 Cluster 2 41 0.2484848
#> 3 Cluster 3 37 0.2242424
#> 4 Cluster 4 46 0.2787879
```

Cluster sizes range from 16 to 76 for the bag representation and from 37
to 46 for kNN. Fixed kNN hyperedge size does not impose equal cluster
sizes. The observed difference in balance is a property of these fitted
partitions, not a general guarantee of either construction.

The kNN object contains document similarities but no word counts. The
same partition is used with the bag-of-words hypergraph to describe the
kNN clusters. Here,
[`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md)
ranks words by the sum of their tf-idf weights across a cluster’s
documents. The figure shows eight terms per cluster under this score.

``` r

knn_keywords <- hg_keywords(corpus_doc, knn_groups, n = 8)
plot(knn_keywords)
```

![The eight words with the largest tf-idf mass in each kNN
group](text-constructions_files/figure-html/knn-keywords-1.png)

The leading terms of the kNN clusters are Cluster 1 (students, clinical,
teaching, online); Cluster 2 (school, teachers, children, parents);
Cluster 3 (social, education, learning, global); Cluster 4 (online,
learning, distance, students). These terms suggest possible
interpretations that should be checked against the abstracts. The
clustering was computed from the supplied embeddings; its apparent
thematic organization depends on both those embeddings and the spectral
partition.

The same keyword calculation is applied to the bag-based partition so
that the cluster descriptions use a common text representation and
score.

``` r

hg_keywords(corpus_doc, bag_groups, n = 8)
#>  type cluster   size words                                                    
#>  mass Cluster 1 16   clinical, dental, students, teachers, learning, distan...
#>  mass Cluster 2 43   school, children, parents, health, teachers, schools, ...
#>  mass Cluster 3 30   system, science, social, students, covid, education, p...
#>  mass Cluster 4 76   online, learning, teaching, education, students, covid...
#> 32 rows in the returned long table (rank, score, share, n_docs)
```

`hg_agreement(what = "table")` cross-tabulates the two partitions by
document identifier. The summary also reports label agreement and the
adjusted Rand index. Direct label agreement depends on the cluster
labels, which are arbitrary. The adjusted Rand index compares pairwise
grouping and is invariant to label permutations. It equals one for
identical partitions and can be negative. The `aligned` column sums the
largest overlap with a bag cluster for each kNN cluster. Several kNN
clusters can match the same bag cluster under this descriptive matching.

``` r

hg_agreement(knn_groups, bag_groups, what = "table")
#>      label_x   label_y  n
#> 1  Cluster 1 Cluster 1  9
#> 2  Cluster 1 Cluster 2  4
#> 3  Cluster 1 Cluster 3  7
#> 4  Cluster 1 Cluster 4 21
#> 5  Cluster 2 Cluster 1  1
#> 6  Cluster 2 Cluster 2 32
#> 7  Cluster 2 Cluster 3  2
#> 8  Cluster 2 Cluster 4  6
#> 9  Cluster 3 Cluster 1  2
#> 10 Cluster 3 Cluster 2  4
#> 11 Cluster 3 Cluster 3 18
#> 12 Cluster 3 Cluster 4 13
#> 13 Cluster 4 Cluster 1  4
#> 14 Cluster 4 Cluster 2  3
#> 15 Cluster 4 Cluster 3  3
#> 16 Cluster 4 Cluster 4 36
hg_agreement(knn_groups, bag_groups)
#>     n agreement aligned       ari
#> 1 165 0.5757576     107 0.2177748
```

Under that matching, 107 of the 165 documents are aligned, and the
adjusted Rand index is 0.22. The two closest matches contain 36 of 46
documents and 32 of 41 documents, respectively. Their keyword summaries
are online, learning, distance versus online, learning, teaching, and
school, teachers, children versus school, children, parents.

The kNN group described by students, clinical, teaching overlaps several
bag clusters. Of its 41 documents, 9 occur in the group described by
clinical, dental, students, while 21 occur in the group described by
online, learning, teaching. Attributing the difference to a particular
semantic distinction requires checking these documents first. The table
establishes different assignments, but does not identify a uniquely
correct partition.

## Choice of construction

A construction is chosen by defining the relation the study intends to
measure. The bag representation measures document-level word occurrence;
token windows measure local co-occurrence after preprocessing; sentence
segments define an intermediate textual unit. The document orientation
supports document-level analysis, and the word orientation supports
word-level measures. Embedding kNN hypergraphs instead measure proximity
under a specified encoder and neighborhood size.

Report the construction, orientation, preprocessing, incidence weights,
and any window or neighborhood parameters. Where the conclusions depend
on these choices, compare alternative specifications. An embedding-based
analysis should also consider sensitivity to the encoder.

## References

Benson, A. R. (2019). Three hypergraph eigenvector centralities. *SIAM
Journal on Mathematics of Data Science*, 1(2), 293-312.

Berge, C. (1989). *Hypergraphs: Combinatorics of Finite Sets*.
North-Holland.

Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
Hypergraph attention networks for inductive text classification.
*Proceedings of EMNLP 2020*, 4927-4936.
<https://doi.org/10.18653/v1/2020.emnlp-main.399>

Feng, Y., You, H., Zhang, Z., Ji, R., & Gao, Y. (2019). Hypergraph
neural networks. *Proceedings of the AAAI Conference on Artificial
Intelligence*, 33(01), 3558-3565.
<https://doi.org/10.1609/aaai.v33i01.33013558>

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *Proceedings of CIKM 2020*,
495-504. <https://doi.org/10.1145/3340531.3412034>

Manning, C. D., Raghavan, P., & Schütze, H. (2008). *Introduction to
Information Retrieval*. Cambridge University Press.
