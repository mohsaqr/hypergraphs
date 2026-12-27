# Extract tables from a higher-order network embedding

Extract tables from a higher-order network embedding

## Usage

``` r
# S3 method for class 'net_honem'
hg_get(x, what = c("embeddings", "variance"), ..., top = NULL)
```

## Arguments

- x:

  A `net_honem` object created by
  [`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md).

- what:

  Character string specifying the table to return: `"embeddings"`
  (default) for node coordinates or `"variance"` for the singular values
  of the embedding dimensions.

- ...:

  Must be empty. Unknown arguments cause a `hypergraphs_bad_input`
  error.

- top:

  Integer or `NULL`. Maximum number of rows to return. Defaults to
  `NULL`, which returns all rows.

## Value

A data frame whose structure depends on `what`:

- `"embeddings"`: one row per higher-order node, with column `node`
  followed by one coordinate column per embedding dimension (`dim1`,
  `dim2`, ...).

- `"variance"`: one row per embedding dimension, with columns
  `dimension`, `singular_value` and `proportion`. The proportion is the
  squared singular value of the dimension divided by the sum of the
  squared singular values of the `dim` retained dimensions. The
  proportions therefore sum to 1 regardless of how much of the full
  spectrum is retained, unless all retained singular values are zero. In
  that case, as for a network without edges, all proportions are zero
  and the embedding contains no variance.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
emb <- honem(hon(seqs, max_order = 2), dim = 2)
hg_get(emb)
#>     node      dim1          dim2
#> 1      a -0.366535 -4.082483e-01
#> 2 a -> b -0.428539 -4.082483e-01
#> 3      b -0.428539 -7.424642e-16
#> 4      c -0.366535 -4.082483e-01
#> 5      d -0.366535  4.082483e-01
#> 6      x -0.366535  4.082483e-01
#> 7 x -> b -0.428539  4.082483e-01
hg_get(emb, what = "variance")
#>   dimension singular_value proportion
#> 1         1       1.088329  0.5422208
#> 2         2       1.000000  0.4577792
```
