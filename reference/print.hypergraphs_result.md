# Print a result of an imported estimator

Prints one line naming the result and its main settings, then the first
rows of its default table, the table
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns.

## Usage

``` r
# S3 method for class 'hypergraphs_result'
hg_get(x, ...)

# S3 method for class 'hypergraphs_result'
print(x, n = 10L, ...)

# S3 method for class 'hypergraphs_result'
plot(x, y, what = c("states", "passage_time"), state = NULL, type = NULL, ...)
```

## Arguments

- x:

  A result of
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md),
  [`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
  [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md)
  or
  [`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md).

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html). For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  use the table and filters of the underlying fit. The following options
  apply to [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

  **Plots by input**

  `combined`

  :   For a persistence diagram, q-analysis or two Markov order panels,
      `TRUE` (default) arranges the panels together. Use `FALSE` for a
      list of separate plots.

  `panel`

  :   For
      [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
      show `"both"` panels (default), the information criteria (`"ic"`)
      or the permutation results (`"permutation"`).

  `dims`

  :   For
      [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
      select two embedding dimensions (default `c(1, 2)`).

  `top`

  :   For
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
      maximum number of contexts to display (default `15`).

  `title`

  :   Optional title for
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
      or the passage-time heatmap.

  `value_size`

  :   Size of numbers in a passage-time heatmap (default `2.5`). See
      [`cograph::plot_heatmap()`](https://sonsoles.me/cograph/reference/plot_heatmap.html)
      for other style options. The method sets the colours, value
      precision, axis titles and legend title.

  Higher-order network plots, Markov state panels, barcodes and
  persistence landscapes reject additional arguments.

- n:

  Number of rows of the table to show. Default `10`.

- y:

  Unused.

- what:

  For a Markov stability result: `"states"` (default), one panel of bars
  per measure, or `"passage_time"`, the mean first-passage times as a
  heatmap (rows are the starting state).

- state:

  For a higher-order network from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md): the
  states whose memory nodes are plotted, or `NULL` (default) for every
  state.

- type:

  For persistent homology: `"barcode"` (default) or `"diagram"`, the
  Betti curve beside the persistence diagram, whose further arguments
  (such as `combined`) pass through `...`. For
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  choose `"ic"` (default) or `"likelihood"`.

## Value

`x`, invisibly.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of persistent
homology returns a ggplot barcode (Ghrist 2008): one bar per feature
from the filtration value at which it is born to the value at which it
dies, one panel per dimension, the longest bars at the top. A feature
alive at the end of the filtration reaches the end with an arrow. A
filtration that runs down from the largest weight or count, as for a
clique or count filtration, is plotted from left to right on a
logarithmic axis when every value is positive.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
ggplot for a persistence landscape (the landscapes that are not zero
everywhere, one colour and line type each), for a Markov stability
result, and for a higher-order network from
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md): a
heatmap with one row per memory node, grouped by the state it ends in
and ordered by the length of its memory, one column per next state, and
the probability of each next state printed in its cell (Xu et al. 2016).
Rows that differ within a state show where the path to the state changes
the next step. Every other result is plotted by its estimator's method.

## References

Xu, J., Wickramarathne, T. L., & Chawla, N. V. (2016). Representing
higher-order dependencies in networks. *Science Advances*, 2(5),
e1600028.
[doi:10.1126/sciadv.1600028](https://doi.org/10.1126/sciadv.1600028)

Ghrist, R. (2008). Barcodes: The persistent topology of data. *Bulletin
of the American Mathematical Society*, 45(1), 61-75.
[doi:10.1090/S0273-0979-07-01191-3](https://doi.org/10.1090/S0273-0979-07-01191-3)

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
print(hon(seqs, max_order = 2), n = 3)
#> Higher-order network: 5 states, 5 nodes, 6 rules (highest order 1, min_freq 1, 2 sequences)
#>    path from to count probability from_order to_order
#>  a -> b    a  b     2         1.0          1        1
#>  b -> c    b  c     2         0.5          1        1
#>  b -> d    b  d     2         0.5          1        1
#> ... 3 more rows
```
