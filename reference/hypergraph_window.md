# Build a hypergraph of windows of events

`hypergraph(type = "window")`, or for short `hypergraph_window()`,
builds a hypergraph from sequences, an event log or coded events. A
fixed-size window moves over each sequence and the distinct states
observed inside one window form one hyperedge (Ding et al. 2020).
Windows whose distinct state sets coincide collapse into a single
hyperedge whose weight is the number of such windows (`window_counts`);
the incidence cells hold the total within-window occurrences of each
state, so the incidence matrix carries edge-dependent vertex weights
(Chitra & Raphael 2019) that
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
with `type = "random_walk"` uses directly. The window counts are the
default hyperedge weights of the whole Laplacian family
([`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)).

`step = 1` (default) gives sliding windows; `step = window` gives
tumbling (non-overlapping) windows. Only full windows are formed: a
sequence shorter than `window` contributes none. `NA` states are
excluded from a window's set, and a window containing only `NA`s is
skipped. The printed hypergraph reports how many windows were formed
from how many sequences.

Coded events, such as chat messages coded for several processes at once,
are given as one row per event with one column per code (`codes`). A
code is active in a row when its column holds a positive value (a 1, a
count or a rank) or `TRUE`; zero and `NA` are inactive. The rows are put
into sequences as a long event table is, by `actor`, `session`, `time`
and `time_threshold`, and a window is then `window` consecutive rows
whose active codes form the hyperedge (the moving stanza windows of
Siebert-Evenstone et al. 2017). `mode = "non-overlapping"` (default)
cuts each sequence into consecutive blocks of `window` rows, the last
block holding the rows that remain. `mode = "overlapping"` forms one
window per row (step 1) and only full windows, so a sequence shorter
than `window` contributes none.

For one unordered set per actor, use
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

  Sequences in any form described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table, a wide data.frame or character matrix (one
  sequence per row, trailing `NA`s stripped), or a list of character
  vectors. A list's names, when it has them, identify its sequences and
  must be unique and non-empty (`hypergraphs_bad_input` otherwise).

- window:

  Integer of at least 2 (default `3`). Count sequence positions, or rows
  when `codes` is given.

- step:

  Integer \>= 1. Offset between consecutive window starts: `1` slides,
  `window` tumbles. For sequences of states only; with `codes`, `mode`
  sets the windows and `step` raises `hypergraphs_bad_input`.

- action:

  Column of observed states for a long event table. Leave `NULL` for
  wide tables, lists or messages with separate `codes` columns. With
  `codes`, `actor`, `session` and `time` still identify and order the
  messages in each sequence.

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

- min_size:

  Integer \>= 1. Drop hyperedges with fewer distinct states after
  collapsing. The default `1` keeps everything.

- min_weight:

  Integer \>= 1. Drop hyperedges observed in fewer than `min_weight`
  windows, keeping only recurrent state combinations (the role
  `min_freq` plays in rule extraction). The default `1` keeps
  everything. With `min_size` and `min_weight` at their defaults, the
  `weight` column of
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  sums to the number of non-empty full windows.

- collapse:

  `TRUE` (default) merges windows with the same set of states into one
  hyperedge weighted by its number of windows. `FALSE` keeps every
  window as a hyperedge of its own, in sequence order and in order of
  position, named by its positions (`"1-3"`, or `"sequence_2:1-3"` when
  there are several sequences); the edge metadata (`edge_data`) then
  records each window's `sequence`, `start` and `end` position, every
  window count is 1, and `min_weight` does not apply. The ordered
  windows of one sequence are the input of `plot(type = "storyline")`.

- codes:

  `NULL` (default) or the names of at least two code columns of a
  data.frame with one row per event: numeric or logical, never negative.
  Not used with `action`.

- mode:

  With `codes`: `"non-overlapping"` (default) or `"overlapping"`, as
  described above. Given without `codes`, it raises
  `hypergraphs_bad_input`.

## Value

A `net_hg`, as from
[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
and
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
whose incidence holds the number of occurrences of each state within the
windows of a hyperedge.
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns one row per hyperedge, with `weight`, the number of windows that
share its member set.

## Conditions

`hypergraphs_bad_input` for an argument out of range, an input that is
not sequences, or a state label holding the control character U+0001;
`hypergraphs_empty_result` (also a `hypergraphs_bad_input`) when no
window or no hyperedge remains.

## References

Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
Hypergraph attention networks for inductive text classification.
*Proceedings of EMNLP 2020*, 4927-4936.
[doi:10.18653/v1/2020.emnlp-main.399](https://doi.org/10.18653/v1/2020.emnlp-main.399)

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *Proceedings of the 36th International
Conference on Machine Learning*, PMLR 97, 1172-1181.

Siebert-Evenstone, A. L., Arastoopour Irgens, G., Collier, W., Swiecki,
Z., Ruis, A. R., & Williamson Shaffer, D. (2017). In search of
conversational grain size: Modelling semantic structure using moving
stanza windows. *Journal of Learning Analytics*, 4(3), 123-139.
[doi:10.18608/jla.2017.43.7](https://doi.org/10.18608/jla.2017.43.7)

## See also

[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)

## Examples

``` r
hg <- hypergraph_window(human_long, action = "code",
                        actor = "session_id", time = "timestamp",
                        window = 3L)
hg
#> Hypergraph: 9 nodes, 129 hyperedges (sizes 1: 9, 2: 36, 3: 84)
#> Source: windowed sequences, window = 3, step = 1 (9762 windows from 526 sequences)
#>  hyperedge size                     members weight
#>         h1    1                     Command    163
#>         h2    2            Command, Correct    140
#>         h3    3 Command, Correct, Frustrate     55
#>         h4    3   Command, Correct, Inquire     70
#>         h5    3 Command, Correct, Interrupt     38
#>         h6    3    Command, Correct, Refine     42
#>         h7    3   Command, Correct, Request     53
#>         h8    3   Command, Correct, Specify    152
#>         h9    3    Command, Correct, Verify     35
#>        h10    2          Command, Frustrate    113
#> ... 119 more rows
hg_get(hg, sort_by = "weight", top = 6)
#>   hyperedge size                     members weight
#> 1       h35    2            Command, Specify    707
#> 2       h33    3   Command, Request, Specify    575
#> 3       h26    3 Command, Interrupt, Specify    334
#> 4      h124    2            Request, Specify    333
#> 5      h120    2             Refine, Specify    293
#> 6      h111    3 Interrupt, Request, Specify    258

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
  sent = as.POSIXct("2024-01-01 10:00", tz = "UTC") + c(0, 60, 90, 200, 0, 30),
  plan = c(1, 0, 1, 0, 1, 0), monitor = c(1, 1, 0, 0, 0, 1),
  emotion = c(0, 0, 1, 1, 0, 1)
)
hypergraph_window(chat, codes = c("plan", "monitor", "emotion"),
                  actor = "group", time = "sent", window = 2)
#> Hypergraph: 3 nodes, 3 hyperedges (sizes 2: 2, 3: 1)
#> Source: windows of rows, window = 2, non-overlapping (3 windows from 2 sequences)
#>  hyperedge size                members weight
#>         h1    3 emotion, monitor, plan      1
#>         h2    2          emotion, plan      1
#>         h3    2          monitor, plan      1
```
