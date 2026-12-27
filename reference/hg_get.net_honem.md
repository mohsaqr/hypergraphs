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
emb <- honem(hon(ring_sequences, max_order = 2), dim = 2)
head(hg_get(emb))
#>         node       dim1       dim2
#> 1       p1_1 -0.1677482 -0.2145834
#> 2 p1_1 -> s1 -0.2268539 -0.2803414
#> 3 p1_1 -> s2 -0.2254194 -0.2754817
#> 4       p1_2 -0.1616274 -0.2064707
#> 5 p1_2 -> s1 -0.2185804 -0.2687612
#> 6 p1_2 -> s2 -0.2199620 -0.2646492
hg_get(emb, what = "variance")
#>   dimension singular_value proportion
#> 1         1       1.309169    0.53895
#> 2         2       1.210864    0.46105
```
