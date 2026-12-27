# Clean text before constructing a text hypergraph

Repair encoding problems and remove unwanted material commonly found in
bibliographic and web exports. Cleaning operations include removing HTML
markup, citation numbers, list and section numbering, URLs, DOIs,
copyright notices, numbers and, optionally, stop words. Individual
operations can be enabled or disabled.

## Usage

``` r
clean_text(
  x,
  column = NULL,
  html = TRUE,
  encoding = TRUE,
  citations = TRUE,
  urls = TRUE,
  copyright = TRUE,
  copyright_max = 300L,
  boilerplate = FALSE,
  numbers = TRUE,
  remove = NULL,
  stop_words = NULL,
  min_chars = 0L,
  min_content = 0
)
```

## Arguments

- x:

  A character vector or a data frame containing a text column.

- column:

  The name of the text column when `x` is a data frame.

- html:

  Logical. Decode HTML entities (such as `&amp;`, `&nbsp;` and
  `&#8217;`) and remove HTML tags. Defaults to `TRUE`. Numeric entities
  representing zero, UTF-16 surrogate code points (U+D800–U+DFFF) or
  values above U+10FFFF are replaced with the Unicode replacement
  character (U+FFFD), in accordance with HTML decoding rules.

- encoding:

  Logical. Repair garbled text (mojibake) caused by interpreting UTF-8
  as Latin-1, such as three-character sequences representing curly
  apostrophes or four-character sequences representing emoji. Also
  normalise typographic quotation marks, dashes and non-breaking spaces
  to their ASCII equivalents. Defaults to `TRUE`.

- citations:

  Logical. Remove bracketed reference numbers (such as `[12]`, `[3, 4]`
  and `[1-5]`), leading list markers (such as `1.`, `(3)` and `a)`) and
  dotted section numbers (such as `3.2.1`). Defaults to `TRUE`.

- urls:

  Logical. Remove URLs, addresses beginning with `www.`, DOI strings
  prefixed with `doi:` and bare DOIs. Defaults to `TRUE`.

- copyright:

  Logical. Remove trailing copyright notices and the phrase "All rights
  reserved". Defaults to `TRUE`. A notice is removed from its last
  occurrence to the end of the text if this portion is shorter than
  `copyright_max` characters. Notices begin with a copyright symbol, or
  with `(c)` or the word `Copyright` followed by a year, a copyright
  symbol or a reference to the author or authors. Examples include
  `(c) 2021 Informa`, `Copyright: (c) 2020` and `Copyright the authors`.
  This distinguishes copyright notices from list markers such as `(c)`
  and ordinary sentences discussing copyright.

- copyright_max:

  Maximum length, in characters, of a trailing copyright notice.
  Defaults to `300`.

- boilerplate:

  Logical. Remove publisher boilerplate wherever it occurs in the text,
  rather than only at the end. Defaults to `FALSE`. This includes:

  - Publisher names: IEEE, Elsevier, Springer, Wiley, Taylor & Francis,
    Informa, Emerald, Routledge, SAGE, MDPI, Frontiers, Oxford and
    Cambridge University Press, the American Chemical Society and its
    Division of Chemical Education.

  - Company suffixes: Inc, Ltd, LLC, B.V. and GmbH.

  - Licensing and rights-related expressions, including "all rights
    reserved", "under exclusive licence", "the author(s)", "published
    by", "open access", "Creative Commons", CC licence codes and
    "copyright".

  Publisher notices vary over time. Retaining them in abstracts causes a
  classifier to learn patterns associated with the publisher and
  publication year rather than the content of the documents.

- numbers:

  Logical. Remove standalone numbers, percentages and years. Defaults to
  `TRUE`. Numbers attached to letters, as in `covid19`, `p53` and
  `covid-19`, are retained as part of the word. Because the text
  hypergraph tokeniser retains alphabetic tokens, numbers do not enter
  its vocabulary. This option therefore affects the displayed text and
  the `min_content` calculation.

- remove:

  Additional case-insensitive Perl regular expressions specifying text
  to remove. Patterns are applied after text repairs and before the
  `min_content` check. Use this argument, for example, to remove
  database-specific placeholders for missing abstracts or
  publisher-specific boilerplate. Defaults to `NULL`.

- stop_words:

  Words to remove using case-insensitive matching at word boundaries.
  Defaults to `NULL`, which removes no stop words. Stop-word removal is
  generally handled by the `stop_words` argument of
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).
  Use this argument when stop words should also be removed from the
  displayed cleaned text.

- min_chars:

  Minimum number of characters required to retain a word. Defaults to
  `0L`, imposing no minimum word length. Increasing this value removes
  isolated letters and short fragments left by initials, enumerations
  and hyphenated line breaks. For example, `min_chars = 3` retains words
  of at least three characters. Letters and attached digits are counted
  together (`p53` has three characters). Standalone numbers are handled
  by `numbers`.

- min_content:

  Minimum proportion of alphabetic characters among non-space
  characters. The proportion is calculated after text repairs but before
  number removal. Defaults to `0`, imposing no minimum content
  threshold. Reference lists and table fragments typically have low
  proportions of alphabetic characters. A value of `0.5` is a reasonable
  threshold for abstracts.

## Value

An object of the same form as `x`, containing the cleaned text. For a
character vector, its length and names are preserved. For a data frame,
the specified text column is replaced. Missing values (`NA`) and texts
below the `min_content` threshold are replaced with empty strings
(`""`). Invalid values of `x`, `column` or the cleaning switches raise a
`hypergraphs_bad_input` error.

## Details

The cleaned corpus retains the original number of elements or rows.
Texts that do not meet the `min_content` threshold are replaced with
empty strings. When passed to
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
these documents are dropped with a `hypergraphs_dropped_documents`
warning.

## Examples

``` r
messy <- c(
  "1. The programme raised attainment in 2020, see section 3.2.1.",
  "Peer&nbsp;support <b>improved</b> outcomes [12] across schools.",
  "Full report at https://example.org/study.pdf and doi:10.1/x.",
  "Students' views shifted. (c) 2021 Informa UK Limited.",
  "(3) OJ No L 297, 24.11.1979, p. 1."
)
clean_text(messy)
#> [1] "The programme raised attainment in, see section."
#> [2] "Peer support improved outcomes across schools."  
#> [3] "Full report at and."                             
#> [4] "Students' views shifted."                        
#> [5] "OJ No L, p.."                                    
clean_text(messy, min_content = 0.5)
#> [1] "The programme raised attainment in, see section."
#> [2] "Peer support improved outcomes across schools."  
#> [3] "Full report at and."                             
#> [4] "Students' views shifted."                        
#> [5] ""                                                
clean_text(c("[No abstract available]", "A real abstract."),
           remove = "no abstract available")
#> [1] ""                 "A real abstract."
```
