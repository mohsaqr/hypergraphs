# Higher-order network (HON) from sequences

Builds a higher-order network: a state is split into memory nodes
(`"a -> b"`: state `b` reached from `a`) wherever the next-state
distribution depends on where the sequence came from, as decided by the
BuildHON / BuildHON+ rule extraction.

## Usage

``` r
hon(
  data,
  max_order = 5L,
  min_freq = 1L,
  collapse_repeats = FALSE,
  method = "hon+",
  action = NULL,
  actor = NULL,
  time = NULL,
  session = NULL,
  time_threshold = 900,
  timezone = "UTC",
  group = NULL
)
```

## Arguments

- data:

  Sequences in any form described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table (with `action`), a wide data.frame, a list of
  vectors, or a model object carrying its sequences.

- max_order:

  Integer. Highest order considered. Default `5`.

- min_freq:

  Integer. Transitions observed fewer times are treated as zero. Default
  `1`.

- collapse_repeats:

  Logical. Collapse adjacent repeated states before extraction. Default
  `FALSE`.

- method:

  `"hon+"` (default, parameter-free BuildHON+) or `"hon"` (the original
  eager BuildHON).

- action:

  For a long event table, name the column of observed states. Leave the
  column arguments `NULL` for wide tables, lists or models.

- actor:

  Column name or names identifying an actor. With `NULL`, events are
  pooled across actors.

- time:

  Column of timestamps, Unix times or positions. The default `NULL`
  keeps row order.

- session:

  Column name or names that separate sessions within each actor. The
  default `NULL` uses no session identifier.

- time_threshold:

  Start a sequence when a time gap exceeds this many seconds. The
  default is `900` (15 minutes). Use `FALSE` to disable gap splitting.

- timezone:

  Time zone for timestamps that lack one. The default is `"UTC"`.

- group:

  `NULL` (default) for one network, or the grouping of the sequences for
  a group model: the name of a column of `data` (long or wide format),
  or a vector with one label per row of a data frame (per sequence of a
  wide frame, per event of a long table) or per element of a list. When
  `actor`, `session` or `time` defines sequences, all events in a
  sequence must have the same group. Give each separate session its own
  identifier to prevent transitions across session boundaries. A
  `netobject_group` is already grouped. A group model holds one network
  per group and the data of each group; it is the input of
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  and can be passed to
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  and
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

## Value

A `net_hon` object (also a `cograph_network`, so it plots directly).
Read its tables with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md):
the rules (`what = "rules"`, the default), the memory nodes (`"nodes"`)
and the higher-order pathways (`"pathways"`).

## References

Xu, J., Wickramarathne, T. L., & Chawla, N. V. (2016). Representing
higher-order dependencies in networks. *Science Advances*, 2(5),
e1600028.
[doi:10.1126/sciadv.1600028](https://doi.org/10.1126/sciadv.1600028)

Saebi, M., Xu, J., Kaplan, L. M., Ribeiro, B., & Chawla, N. V. (2020).
Efficient modeling of higher-order dependencies in networks: from
algorithm to application for anomaly detection. *EPJ Data Science*, 9,
15.
[doi:10.1140/epjds/s13688-020-00233-y](https://doi.org/10.1140/epjds/s13688-020-00233-y)

## See also

[`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md),
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md),
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
net <- hon(seqs, max_order = 2)
hg_get(net)
#>          path   from to count probability from_order to_order
#> 1      a -> b      a  b     4         1.0          1        2
#> 2 a -> b -> c a -> b  c     4         1.0          2        1
#> 3      b -> c      b  c     4         0.5          1        1
#> 4      b -> d      b  d     4         0.5          1        1
#> 5      c -> a      c  a     2         1.0          1        1
#> 6      d -> x      d  x     2         1.0          1        1
#> 7      x -> b      x  b     4         1.0          1        2
#> 8 x -> b -> d x -> b  d     4         1.0          2        1

# the same network from a long event table
events <- data.frame(
  who  = rep(c("s1", "s2", "s3", "s4"), each = 6),
  step = rep(1:6, 4),
  what = unlist(seqs)
)
hg_get(hon(events, action = "what", actor = "who", time = "step",
           max_order = 2), what = "nodes")
#>   id   node
#> 1  1      a
#> 2  2 a -> b
#> 3  3      b
#> 4  4      c
#> 5  5      d
#> 6  6      x
#> 7  7 x -> b
```
