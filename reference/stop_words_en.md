# English stop-word lists

Returns a predefined list of English function words for the `stop_words`
argument of
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
and
[`clean_text()`](https://pak.dynasite.org/hypergraphs/reference/clean_text.md).

## Usage

``` r
stop_words_en(type = c("minimal", "snowball"))
```

## Arguments

- type:

  Stop-word list to return: `"minimal"` (default) or `"snowball"`.

## Value

A sorted character vector of lowercase English function words. An
unknown `type` raises `hypergraphs_bad_input`.

## Details

The minimal list (`type = "minimal"`) contains a small set of articles,
prepositions, conjunctions and auxiliary verbs. It is deliberately kept
small and versioned with the package. The Snowball English stop list
(`type = "snowball"`) contains 174 words and also includes personal
pronouns, forms of "do" and contractions such as "don't" and "i'm",
which are common in conversations and other informal text.

To remove additional corpus-specific words, such as "study" and
"results" from a collection of abstracts, extend the list with
`c(stop_words_en(), "study", "results")`.

## Examples

``` r
hg <- text_hypergraph(
  c(a = "the salt and the soup", b = "the soup and the stars"),
  stop_words = stop_words_en()
)
hg_get(hg, what = "vocabulary")
#>    word count doc_freq
#> 1  salt     1        1
#> 2  soup     2        2
#> 3 stars     1        1
length(stop_words_en(type = "snowball"))
#> [1] 174
```
