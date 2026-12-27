# Construct a higher-order network (HON) from sequences

Constructs a higher-order network in which states are represented by
memory nodes when the distribution of the next state depends on the
preceding states. For example, `"a -> b"` represents state `b` reached
from state `a`. Higher-order dependencies are identified using the
BuildHON or BuildHON+ rule extraction algorithm.

## Usage

``` r
hon(
  data,
  max_order = 5L,
  min_freq = 1L,
  collapse_repeats = FALSE,
  method = "hon",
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

  Sequences in any format described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table (with `action` specified), a wide data frame, a
  list of vectors, or a model object containing its sequences.

- max_order:

  Integer. Maximum order considered. Defaults to `5`.

- min_freq:

  Integer. Minimum transition frequency. Transitions observed fewer than
  this many times are treated as having zero frequency. Defaults to `1`.

- collapse_repeats:

  Logical. Whether to collapse consecutive occurrences of the same state
  before extracting rules. Defaults to `FALSE`.

- method:

  Rule extraction algorithm: `"hon"` (default) for BuildHON or `"hon+"`
  for the lazy rule extraction used by BuildHON+. The two methods
  generally retain the same rules. When their results differ, `"hon+"`
  may omit rules retained by `"hon"`, and its results may depend on the
  order of the input sequences.
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  and
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  use the `"hon"` rules.

- action:

  Name of the column containing the observed states in a long event
  table. Leave the column arguments at `NULL` when supplying a wide data
  frame, a list, or a model object.

- actor:

  Column name or names identifying actors. If `NULL`, the default,
  events are pooled across actors.

- time:

  Name of the column containing timestamps, Unix times, or positions. If
  `NULL`, the default, the original row order is used.

- session:

  Column name or names identifying sessions within each actor. If
  `NULL`, the default, no session identifier is used.

- time_threshold:

  Maximum time gap, in seconds, between consecutive events in a
  sequence. A longer gap starts a new sequence. Defaults to `900` (15
  minutes). Set to `FALSE` to disable splitting by time gaps.

- timezone:

  Time zone to use for timestamps without time zone information.
  Defaults to `"UTC"`.

- group:

  Group membership of the sequences. Use `NULL` (default) to construct a
  single network. To construct a group model, specify a column name in
  `data` or a vector of group labels with one label per row of a data
  frame (sequence in wide format or event in long format), or per
  element of a list. When sequences are defined by `actor`, `session`,
  or `time`, all events within a sequence must belong to the same group.
  Assign a distinct identifier to each separate session to prevent
  transitions across session boundaries. A `netobject_group` object is
  already grouped. A group model contains a separate network and its
  associated data for each group. It is the input of
  [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  and can be passed to
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  and
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

## Value

A `net_hon` object, which also inherits from `cograph_network` and can
be plotted directly. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the rules (`what = "rules"`, the default), memory nodes
(`what = "nodes"`), or higher-order pathways (`what = "pathways"`).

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
