# Simulated forum posts with second-order topic dependencies

A simulated corpus of forum posts in which topic sequences follow a
second-order process. Each of 30 students writes 12 posts on one of
three topics: cooking, astronomy or gardening.

## Usage

``` r
forum_posts
```

## Format

A data frame with 360 rows (one per post) and 5 columns:

- post:

  Character. The post identifier, `st01_t01` to `st30_t12`.

- student:

  Character. The author, `st01` to `st30`.

- turn:

  Integer. The position of the post among the author's posts, 1 to 12.

- topic:

  Character. The topic drawn by the simulation.

- text:

  Character. The text of the post, eight words.

## Source

Simulated with seed 11 by `data-raw/forum_posts.R`.

## Details

Each post contains seven words sampled with replacement from the
vocabulary of its topic and one word from a common vocabulary shared by
all three topics (`night`, `today`, `week`, `friends`).

The topics of each student's first two posts are selected at random.
Subsequent topics depend on the topics of the preceding two posts:

- If the preceding two topics differ, the remaining topic is selected
  with probability 0.8. Otherwise, a topic is selected at random.

- If the preceding two topics are identical, a topic is selected at
  random.

This dependence on the two preceding topics cannot be represented by a
first-order model of the topic sequence.

## See also

[`hg_sequences()`](https://pak.dynasite.org/hypergraphs/reference/hg_sequences.md)
for converting a clustering of the posts into one topic sequence per
student.

## Examples

``` r
head(forum_posts)
#>       post student turn     topic
#> 1 st01_t01    st01    1 astronomy
#> 2 st01_t02    st01    2 astronomy
#> 3 st01_t03    st01    3   cooking
#> 4 st01_t04    st01    4 gardening
#> 5 st01_t05    st01    5   cooking
#> 6 st01_t06    st01    6 astronomy
#>                                                           text
#> 1        stars nebula galaxy telescope moon nebula comet today
#> 2 stars stars galaxy galaxy stars astronomers astronomers week
#> 3           onions bake garlic oven garlic garlic bake friends
#> 4      watering tomatoes seeds prune soil prune tomatoes today
#> 5                   soup salt onions oven soup soup salt today
#> 6          orbit comet comet orbit comet telescope planet week
forum_hg <- text_hypergraph(forum_posts, column = "text", id = "post")
forum_hg
#> Text hypergraph: 360 documents, 34 words (documents as nodes, weight = n)
#> Hyperedges: 34 (words); sizes 48-104, median 63.5
#>       doc        word count weight
#>  st01_t01       comet     1      1
#>  st01_t01      galaxy     1      1
#>  st01_t01        moon     1      1
#>  st01_t01      nebula     2      2
#>  st01_t01       stars     1      1
#>  st01_t01   telescope     1      1
#>  st01_t01       today     1      1
#>  st01_t02 astronomers     2      2
#>  st01_t02      galaxy     2      2
#>  st01_t02       stars     3      3
#> ... 2229 more rows
```
