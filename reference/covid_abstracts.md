# COVID-19 education research abstracts

A deterministic stratified sample of 165 research abstracts on COVID-19
and education, drawn from a Scopus export covering 2020–2024. The sample
contains up to 40 abstracts per publication year and is drawn from the
same corpus used in the topic-modeling articles of the `sbert` package.

## Usage

``` r
covid_abstracts
```

## Format

A data frame with 165 rows and 4 columns:

- doc:

  Scopus EID, the unique document identifier.

- title:

  Article title.

- abstract:

  Abstract text (each at least 400 characters).

- year:

  Publication year (integer, 2020–2024).

## Source

Scopus export of COVID-19 education research, 2020–2024.

## Details

The dataset can be rebuilt using `data-raw/covid_abstracts.R`.

## Examples

``` r
# the first 60 abstracts keep the example short
abstracts <- head(covid_abstracts, 60)
hg <- text_hypergraph(abstracts, column = "abstract", id = "doc")
hg
#> Text hypergraph: 60 documents, 2284 words (documents as nodes, weight = n)
#> Hyperedges: 2284 (words); sizes 1-60, median 1
#>                 doc        word count weight
#>  2-s2.0-85085897904      access     1      1
#>  2-s2.0-85085897904     affects     2      2
#>  2-s2.0-85085897904         all     2      2
#>  2-s2.0-85085897904 alternative     1      1
#>  2-s2.0-85085897904    american     1      1
#>  2-s2.0-85085897904         and     6      6
#>  2-s2.0-85085897904         any     1      1
#>  2-s2.0-85085897904       apart     1      1
#>  2-s2.0-85085897904         are     3      3
#>  2-s2.0-85085897904     article     1      1
#> ... 6045 more rows
```
