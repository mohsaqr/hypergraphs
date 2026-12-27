# Build a hypergraph from event windows

`hypergraph(type = "window")`, or equivalently `hypergraph_window()`,
constructs a hypergraph from sequences, an event log or coded events. A
fixed-size window moves along each sequence, and the set of distinct
states observed within each window forms a hyperedge.

By default, windows containing the same set of states are combined into
a single hyperedge. Its weight is the number of such windows, stored in
`window_counts`. Each incidence matrix entry records the total number of
occurrences of a state across the windows represented by that hyperedge.
These entries provide edge-dependent vertex weights used directly by
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
with `type = "random_walk"`. Window counts serve as the default
hyperedge weights in
[`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
and
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).

For sequences of states, `step = 1` (the default) produces sliding
windows, while `step = window` produces tumbling (non-overlapping)
windows. Only complete windows are formed. Sequences shorter than
`window` contribute no windows. Missing states (`NA`) are excluded from
the member set, and windows containing only missing states are skipped.
The printed hypergraph reports the numbers of windows and sequences.

Coded events, such as chat messages assigned multiple codes, are
represented by one row per event and one column per code. The code
columns are specified using `codes`. A code is active if its value is
positive (for example, an indicator, count or rank) or `TRUE`. Zero and
missing values are treated as inactive.

Events are grouped and ordered into sequences using `actor`, `session`,
`time` and `time_threshold`, as for a long event table. Each window
consists of consecutive event rows, and its hyperedge contains all codes
active within those rows.

With coded events, `mode = "non-overlapping"` (the default) divides each
sequence into consecutive blocks of `window` rows, retaining any
remaining rows as a final, possibly shorter block.
`mode = "overlapping"` advances the window by one row at a time and
retains only complete windows. Sequences shorter than `window` therefore
contribute no windows in overlapping mode.

To construct a single unordered set of events per actor, use
`hypergraph(events, action = "event", actor = "person")` or
`hypergraph_membership(events, node = "event", hyperedge = "person")`.

## Usage

``` r
hypergraph_window(
  data,
  window = 3L,
  step = 1L,
  action = NULL,
  actor = NULL,
  time = NULL,
  session = NULL,
  time_threshold = 900,
  timezone = "UTC",
  min_size = 1L,
  min_weight = 1L,
  collapse = TRUE,
  codes = NULL,
  mode = c("non-overlapping", "overlapping")
)
```

## Arguments

- data:

  Sequences in any of the formats described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table, a wide data frame or character matrix with one
  sequence per row and trailing `NA`s removed, or a list of character
  vectors. If the list is named, its names identify the sequences and
  must be unique and non-empty. Otherwise, a `hypergraphs_bad_input`
  error is raised.

- window:

  Integer of at least 2 specifying the window size in sequence
  positions, or in event rows when `codes` is supplied. Defaults to `3`.

- step:

  Integer of at least 1 specifying the distance between successive
  window starts. Use `1` for sliding windows or `window` for tumbling
  windows. Applies only to sequences of states. When `codes` is
  supplied, windows are controlled by `mode`, and specifying `step`
  raises a `hypergraphs_bad_input` error.

- action:

  Name of the column containing observed states in a long event table.
  Leave as `NULL` for wide tables, lists or coded events with separate
  code columns. When `codes` is supplied, `actor`, `session` and `time`
  are still used to identify and order events within sequences.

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

- min_size:

  Integer of at least 1 specifying the minimum number of distinct states
  in a hyperedge after combining identical windows. Smaller hyperedges
  are discarded. Defaults to `1`, retaining hyperedges of all sizes.

- min_weight:

  Integer of at least 1 specifying the minimum number of windows that
  must share a member set for the corresponding hyperedge to be
  retained. This filters state combinations by their frequency,
  analogously to `min_freq` in rule extraction. Defaults to `1`,
  retaining all observed combinations. With `min_size` and `min_weight`
  at their defaults, the sum of the `weight` column returned by
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  equals the number of non-empty full windows.

- collapse:

  Logical. If `TRUE` (the default), combine windows with identical
  member sets into a single hyperedge weighted by the number of windows
  it represents. If `FALSE`, retain each window as a separate hyperedge,
  ordered by sequence and then by position. Hyperedge names identify the
  window positions, for example `"1-3"` for a single sequence or
  `"sequence_2:1-3"` for multiple sequences. The hyperedge metadata
  (`edge_data`) records the `sequence`, `start` and `end` positions of
  each window. All window counts are 1, and `min_weight` does not apply.
  The ordered windows of a single sequence can be used with
  `plot(type = "storyline")`.

- codes:

  `NULL` (the default) or a character vector specifying at least two
  code columns in a data frame with one row per event. Code columns must
  contain numeric or logical values, with no negative values. Cannot be
  used with `action`.

- mode:

  Windowing method for coded events: `"non-overlapping"` (the default)
  or `"overlapping"`. See the description above for details. Specifying
  `mode` without `codes` raises a `hypergraphs_bad_input` error.

## Value

A `net_hg` object, as returned by
[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
and
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md).
Its incidence matrix records the number of occurrences of each state
across the windows represented by each hyperedge.
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns one row per hyperedge, with a `weight` column giving the number
of windows that share its member set.

## Conditions

A `hypergraphs_bad_input` error is raised if an argument is outside its
permitted range, the input does not represent sequences, or a state
label contains the control character U+0001.

A `hypergraphs_empty_result` error, which also inherits from
`hypergraphs_bad_input`, is raised if no windows are formed or no
hyperedges remain.

## See also

[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)

## Examples

``` r
# the first 2,000 turns keep the example short
turns <- head(human_long, 2000)
hg <- hypergraph_window(turns, action = "code",
                        actor = "session_id", time = "timestamp",
                        window = 3L)
hg
#> Hypergraph: 9 nodes, 128 hyperedges (sizes 1: 9, 2: 35, 3: 84)
#> Source: windowed sequences, window = 3, step = 1
#>   (1831 windows from 87 sequences)
#>  hyperedge size                     members weight
#>         h1    1                     Command     26
#>         h2    2            Command, Correct     34
#>         h3    3 Command, Correct, Frustrate     11
#>         h4    3   Command, Correct, Inquire     19
#>         h5    3 Command, Correct, Interrupt     10
#>         h6    3    Command, Correct, Refine     13
#>         h7    3   Command, Correct, Request     14
#>         h8    3   Command, Correct, Specify     34
#>         h9    3    Command, Correct, Verify      6
#>        h10    2          Command, Frustrate     18
#> ... 118 more rows
hg_get(hg, sort_by = "weight", top = 6)
#>   hyperedge size                     members weight
#> 1       h35    2            Command, Specify    107
#> 2       h33    3   Command, Request, Specify    104
#> 3      h119    2             Refine, Specify     79
#> 4      h123    2            Request, Specify     59
#> 5       h26    3 Command, Interrupt, Specify     48
#> 6      h110    3 Interrupt, Request, Specify     41

# Tumbling windows over wide-format sequences
wide <- data.frame(
  t1 = c("plan", "code"), t2 = c("code", "test"),
  t3 = c("test", "code"), t4 = c("plan", "debug")
)
hypergraph_window(wide, window = 2L, step = 2L)
#> Hypergraph: 4 nodes, 4 hyperedges (sizes 2: 4)
#> Source: windowed sequences, window = 2, step = 2 (4 windows from 2 sequences)
#>  hyperedge size     members weight
#>         h1    2 code, debug      1
#>         h2    2  code, plan      1
#>         h3    2  code, test      1
#>         h4    2  plan, test      1

# Coded chat messages: one row per message, one column per code
chat <- data.frame(
  group = c("g1", "g1", "g1", "g1", "g2", "g2"),
  sent = as.POSIXct("2024-01-01 10:00", tz = "UTC") +
    c(0, 60, 90, 200, 0, 30),
  plan = c(1, 0, 1, 0, 1, 0), monitor = c(1, 1, 0, 0, 0, 1),
  emotion = c(0, 0, 1, 1, 0, 1)
)
hypergraph_window(chat, codes = c("plan", "monitor", "emotion"),
                  actor = "group", time = "sent", window = 2)
#> Hypergraph: 3 nodes, 3 hyperedges (sizes 2: 2, 3: 1)
#> Source: windows of rows, window = 2, non-overlapping
#>   (3 windows from 2 sequences)
#>  hyperedge size                members weight
#>         h1    3 emotion, monitor, plan      1
#>         h2    2          emotion, plan      1
#>         h3    2          monitor, plan      1
```
