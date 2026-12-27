# Topic coherence and exclusivity

Measures the coherence and exclusivity of the top words in each topic.
The measures allow topics derived from a document hypergraph to be
compared with topics from other models, such as LDA or STM, using the
same definitions and reference corpus. The documents in the hypergraph
form the reference corpus, and word occurrences are determined from
these documents.

## Usage

``` r
hg_topic_quality(
  hg,
  clusters = NULL,
  words = NULL,
  n = 10L,
  min_docs = 1L,
  coherence = c("umass", "npmi", "npmi_cluster"),
  exclusivity = c("frex", "share", "none"),
  sort_by = c("probability", "share"),
  frexw = 0.7,
  topics = NULL
)

# S3 method for class 'hypergraphs_topic_quality'
plot(x, ...)
```

## Arguments

- hg:

  A bag-of-words document hypergraph constructed with
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  using documents as nodes (the default).

- clusters:

  A data frame returned by
  [`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
  with columns `node` and `cluster`, or a named vector of cluster
  labels. Set to `NULL` when scoring only supplied topic words.

- words:

  Topic words supplied in one of two formats:

  - A data frame with columns `word` and `topic` (or `cluster`, allowing
    the output of
    [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md)
    to be used directly). An optional `rank` column specifies the order
    of words within each topic. Otherwise, row order is used.

  - A character matrix with one column per topic and words in rank order
    within each column, as returned by `topicmodels::terms()`. Column
    names specify the topic labels.

  All supplied words must occur in the vocabulary of `hg`. If `clusters`
  is also supplied, every topic label must be a cluster label. The
  default is `NULL`.

- n:

  Number of top words to score per topic. Defaults to `10`.

- min_docs:

  Minimum number of documents in a cluster in which a word must occur to
  be eligible for selection. Used only when `clusters` is supplied and
  `words` is not. Defaults to `1`.

- coherence:

  Coherence measure: `"umass"` (default), `"npmi"`, or `"npmi_cluster"`.
  See Details.

- exclusivity:

  Exclusivity measure: `"frex"` (default), `"share"`, or `"none"`. See
  Details.

- sort_by:

  Ranking criterion for selecting the top words of a cluster when
  `words` is not supplied: `"probability"` (default) or `"share"`. See
  Details.

- frexw:

  Weight assigned to exclusivity in the FREX calculation. Must be
  strictly between zero and one. Defaults to `0.7`, as in `stm`.

- topics:

  A mixed-membership topic model of `hg` fitted by
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md).
  Each topic is scored using its most probable words. FREX is calculated
  from the model's topic-specific word distributions, \\P(w \mid z)\\,
  in the same way as for an STM fitted with `stm`. The returned topic
  size is the expected number of documents in the topic, calculated as
  the sum of its document-level topic proportions. Supply `topics`
  instead of `clusters` and `words`.

- x:

  A table returned by the verb.

- ...:

  Unused; for S3 consistency.

## Value

A base `data.frame` of class `hypergraphs_topic_quality`, with one row
per topic and the following columns:

- `topic`: topic label. Cluster labels and supplied topic labels are
  returned in natural order.

- `size`: number of documents in the cluster, or expected number of
  documents when `topics` is supplied. `NA` when scoring only supplied
  topic words.

- `n_words`: number of top words scored.

- `coherence`: coherence score, or `NA` if fewer than two words are
  scored.

- `exclusivity`: exclusivity score, or `NA` if no word is scored or
  `exclusivity = "none"`.

- `coherence_type`: coherence measure used.

- `exclusivity_type`: exclusivity measure used.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
plots exclusivity against coherence, with one labelled point per topic.

Raises an error of class `hypergraphs_bad_input` if node names are
unknown, `words` is malformed, supplied words are outside the hypergraph
vocabulary, supplied topic labels do not match cluster labels when both
`words` and `clusters` are given, a measure requiring `clusters` is
selected without supplying them, or the hypergraph nodes are not
documents.

## Details

**Topic representation**

Topics can be supplied as clusters of documents (`clusters`), ranked
lists of words (`words`), or both. Document clusters can be obtained
from
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
or supplied independently. Alternatively, topics can be supplied as a
mixed-membership model fitted by
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md).

For a document cluster, the word probability distribution is estimated
as \\\beta\_{kw} = c\_{kw} / \sum_v c\_{kv}\\, where \\c\_{kw}\\ is the
token count of word \\w\\ in cluster \\k\\. The vocabulary consists of
words occurring in at least one clustered document.

The top `n` words of each cluster are selected by either:

- `"probability"` (default): decreasing word probability
  \\\beta\_{kw}\\, with ties resolved in vocabulary order. This is the
  ranking used by `stm`.

- `"share"`: decreasing proportion of each word's corpus count that
  occurs in the cluster, as in
  [`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md)
  with `sort_by = "share"`.

Only words occurring in at least `min_docs` documents of the cluster are
eligible for selection. When `words` is supplied, the words are scored
in the supplied rank order.

**Coherence**

Coherence measures the tendency of a topic's top words to occur together
in documents. Let \\D(v)\\ be the number of documents containing word
\\v\\, \\D(v,u)\\ the number containing both words, \\N\\ the total
number of documents, and \\v_1, \dots, v_M\\ the top words in rank
order.

The available coherence measures are:

- `"umass"` (default): UMass coherence, calculated as \\\sum\_{m=2}^{M}
  \sum\_{l=1}^{m-1} \log\\(D(v_m, v_l) + \epsilon) / (D(v_l) +
  \epsilon)\\\\. The sum is taken over all \\M(M-1)/2\\ word pairs,
  conditioning on the higher-ranked word in each pair. Document counts
  are calculated over the entire corpus. The smoothing constant
  \\\epsilon = 0.01\\ is added to both the numerator and denominator,
  matching `stm::semanticCoherence()`. The original UMass definition
  instead adds 1 to the numerator only. Values are non-positive, with
  values closer to zero indicating greater coherence.

- `"npmi"`: mean normalised pointwise mutual information (NPMI) over all
  word pairs. For a pair of words, NPMI is calculated as \\\log\\p(v,u)
  / (p(v)p(u))\\ / -\log p(v,u)\\, where \\p(v) = D(v)/N\\ and \\p(v,u)
  = D(v,u)/N\\ are document occurrence and co-occurrence probabilities
  estimated over the entire corpus. A pair that never co-occurs is
  assigned the limiting value of -1, and a pair occurring in every
  document is assigned 1.

- `"npmi_cluster"`: NPMI calculated using only the documents belonging
  to the cluster. Requires `clusters`. This measure rewards
  co-occurrence within a cluster regardless of word occurrences
  elsewhere in the corpus. It was the coherence measure used before
  version 0.6.0 and is not comparable with published NPMI values, which
  are computed over the whole corpus.

**Exclusivity**

Exclusivity measures how strongly a topic's top words are associated
with that topic relative to other topics. Its calculation requires topic
word distributions, and therefore `clusters`.

The available exclusivity measures are:

- `"frex"` (default): the sum of FREX scores over the top words. FREX
  combines a word's frequency and exclusivity ranks using a weighted
  harmonic mean. The frequency rank is based on \\\beta\_{kw}\\ and the
  exclusivity rank on \\\beta\_{kw} / \sum_j \beta\_{jw}\\. Both ranks
  are calculated as empirical cumulative distribution functions over the
  vocabulary. The FREX score is \\1 / (w / \mathrm{ex} + (1 - w) /
  \mathrm{fr})\\, where \\w\\ is the weight on exclusivity, specified by
  `frexw`. The calculation matches that used by `stm::exclusivity()`.
  Topic-level scores range from zero to `n`, with larger values
  indicating greater exclusivity.

- `"share"`: the mean proportion of each top word's corpus count
  occurring in the cluster, calculated as \\c\_{kw} / \sum_j c\_{jw}\\.
  A value of 1 indicates that all occurrences of the top words belong to
  the cluster. This was the exclusivity measure used before version
  0.6.0.

- `"none"`: does not calculate exclusivity and returns `NA`. Use this
  option when supplying `words` without `clusters`.

To reproduce the measures used before version 0.6.0, specify
`coherence = "npmi_cluster"`, `exclusivity = "share"`, and
`sort_by = "share"`.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
topics <- hg_cluster(hg, k = 2, seed = 1)
hg_topic_quality(hg, topics, n = 3)
#>       topic size n_words coherence exclusivity coherence_type exclusivity_type
#> 1 Cluster 1    2       3 -5.991489    2.358896          umass             frex
#> 2 Cluster 2    2       3 -1.376369    2.489531          umass             frex
hg_topic_quality(hg, topics, n = 3, coherence = "npmi")
#>       topic size n_words coherence exclusivity coherence_type exclusivity_type
#> 1 Cluster 1    2       3 0.0000000    2.358896           npmi             frex
#> 2 Cluster 2    2       3 0.6666667    2.489531           npmi             frex
# topic words from another model, scored on the same corpus
lda_words <- data.frame(topic = c("t1", "t1", "t2", "t2"),
                        word = c("soup", "salt", "telescope", "stars"))
hg_topic_quality(hg, words = lda_words, exclusivity = "none")
#>   topic size n_words  coherence exclusivity coherence_type exclusivity_type
#> 1    t1   NA       2 -0.6881844          NA          umass             none
#> 2    t2   NA       2  0.0000000          NA          umass             none
```
