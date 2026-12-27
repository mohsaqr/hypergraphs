# Extract and display classification results

Extract evaluation tables from an `hg_classification` object returned by
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
when `holdout` is specified. The object contains one row per document,
recording its true and predicted labels, its assignment to a data split,
and whether its held-out prediction is correct.

## Usage

``` r
# S3 method for class 'hg_classification'
hg_get(
  x,
  what = c("predictions", "accuracy", "classes", "confusion"),
  split = NULL,
  correct = NULL,
  node = NULL,
  sort_by = NULL,
  top = NULL,
  ...
)

# S3 method for class 'hg_classification'
print(x, ...)

# S3 method for class 'hg_classification'
summary(object, ...)

# S3 method for class 'hg_classification'
plot(x, y, ...)
```

## Arguments

- x:

  An `hg_classification` object.

- what:

  Character string specifying the table to return:

  - `"predictions"` (default): one row per document, with columns
    `node`, `label` (the true label, or `NA` if unlabelled),
    `predicted`, `score`, `margin`, `split` (`"train"`, `"test"` or
    `"unlabelled"`) and `correct` (prediction correctness for test
    documents).

  - `"accuracy"`: one row with columns `n_test`, `accuracy`,
    `balanced_accuracy` (mean recall across classes) and `chance` (the
    reciprocal of the number of classes, representing the balanced
    accuracy of random guessing).

  - `"classes"`: one row per class, with columns `class`, `n_test`,
    `correct`, `recall` (the proportion of test documents belonging to
    the class that are correctly classified) and `precision` (the
    proportion of test documents predicted to belong to the class that
    actually belong to it).

  - `"confusion"`: one row per combination of true and predicted
    classes, with columns `label`, `predicted` and `n`.

- split:

  When `what = "predictions"`, restrict the results to `"train"`,
  `"test"` or `"unlabelled"` documents. Unlabelled documents have no
  known true label; their predicted labels are assigned by the
  classifier.

- correct:

  When `what = "predictions"`, use `TRUE` to retain correctly classified
  test documents or `FALSE` to retain incorrectly classified test
  documents.

- node:

  When `what = "predictions"`, retain only the specified documents.
  Supply document identifiers or a table containing a `node` column,
  such as a table returned by
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

- sort_by:

  When `what = "predictions"`, sort the results by `"margin"` or
  `"score"` in decreasing order.

- top:

  When `what = "predictions"`, retain the first `top` rows for each true
  label. For example,
  `split = "test", correct = TRUE, sort_by = "margin", top = 1` selects
  the most confident correct prediction for each class.

- ...:

  Must be empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
  Unknown arguments raise a `hypergraphs_bad_input` error. The other
  methods documented on this page ignore additional arguments.

- object:

  An `hg_classification`.

- y:

  Unused.

## Value

[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns a base `data.frame` as specified by `what`. The
[`print()`](https://rdrr.io/r/base/print.html) method displays the
held-out accuracy and per-class evaluation table and returns `x`
invisibly. The [`summary()`](https://rdrr.io/r/base/summary.html) method
returns the per-class table. The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method returns
a ggplot of the confusion table.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) plots the
counts of true against predicted labels on the test documents.

## Examples

``` r
hg <- text_hypergraph(head(forum_posts, 60), column = "text")
fit <- hg_classify(hg, labels = "topic", holdout = 0.25)
fit
#> Classification (hg_classify): 60 documents, 15 held out (25% of the labelled)
#> Held-out accuracy 0.933, balanced accuracy 0.917 (chance 0.333)
#> 
#>      class n_test correct recall precision
#>  astronomy      6       6   1.00 0.8571429
#>    cooking      4       3   0.75 1.0000000
#>  gardening      5       5   1.00 1.0000000
hg_get(fit, what = "classes")
#>       class n_test correct recall precision
#> 1 astronomy      6       6   1.00 0.8571429
#> 2   cooking      4       3   0.75 1.0000000
#> 3 gardening      5       5   1.00 1.0000000
hg_get(fit, what = "confusion")
#>       label predicted n
#> 1 astronomy astronomy 6
#> 2   cooking astronomy 1
#> 3 gardening astronomy 0
#> 4 astronomy   cooking 0
#> 5   cooking   cooking 3
#> 6 gardening   cooking 0
#> 7 astronomy gardening 0
#> 8   cooking gardening 0
#> 9 gardening gardening 5
hg_get(fit, split = "test", correct = FALSE)
#>    node   label predicted     score      margin split correct
#> 1 doc_3 cooking astronomy 0.2279617 0.001093425  test   FALSE
```
