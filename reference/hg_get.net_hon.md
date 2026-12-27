# Extract tables from a higher-order network

Extract tables from a higher-order network

## Usage

``` r
# S3 method for class 'net_hon'
hg_get(
  x,
  what = c("rules", "nodes", "pathways"),
  ...,
  order_min = NULL,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `net_hon` object created by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md).

- what:

  Character string specifying the table to return: `"rules"` (default)
  for the extracted rules, `"nodes"` for the nodes of the higher-order
  network topology, or `"pathways"` for rules with contexts of order two
  or higher. Pathways are returned in decreasing order of frequency and
  are expressed as the context states followed by the next state (e.g.
  `"a b -> c"`), in the format that
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
  converts to simplices.

- ...:

  Additional filtering arguments, available only when
  `what = "pathways"`.

  **Pathway filters**

  `min_count`

  :   Minimum rule count. Defaults to `1`.

  `min_prob`

  :   Minimum rule probability. Defaults to `0`.

  `order`

  :   A single context order to retain. Use `NULL` to include all
      orders.

- order_min:

  Integer or `NULL`. Minimum source context order of the rules to
  retain. Use `2` to retain only genuinely higher-order rules.
  Specifying this argument for a value of `what` other than `"rules"`
  causes a `hypergraphs_bad_input` error.

- sort_by:

  Sorting criterion: `NULL` (default) preserves construction order,
  while `"count"` and `"probability"` sort rules in decreasing order of
  the corresponding value. Ties are resolved using `from` and `to` to
  ensure deterministic ordering. Specifying this argument for a value of
  `what` other than `"rules"` causes a `hypergraphs_bad_input` error.

- top:

  Integer or `NULL`. Maximum number of rows to return. Applied after
  filtering and sorting, so it can be combined with `sort_by` to select
  the highest-ranked rows. Defaults to `NULL`, which returns all rows.

## Value

A data frame whose structure depends on `what`:

- `"rules"`: one row per rule edge, with columns `path`, `from`, `to`,
  `count`, `probability`, `from_order` and `to_order`.

- `"nodes"`: one row per higher-order node, with columns `id` and
  `node`.

- `"pathways"`: one row per higher-order rule, with a single column
  `pathway`.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
net <- hon(seqs, max_order = 2)
hg_get(net, order_min = 2)
#>          path   from to count probability from_order to_order
#> 1 a -> b -> c a -> b  c     4           1          2        1
#> 2 x -> b -> d x -> b  d     4           1          2        1
hg_get(net, what = "nodes")
#>   id   node
#> 1  1      a
#> 2  2 a -> b
#> 3  3      b
#> 4  4      c
#> 5  5      d
#> 6  6      x
#> 7  7 x -> b
hg_get(net, what = "pathways")
#>    pathway
#> 1 a b -> c
#> 2 x b -> d
```
