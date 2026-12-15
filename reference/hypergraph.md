# Build a hypergraph

A hyperedge is a set of nodes that belong together. For example, each
paper in an authorship table is one hyperedge, and its authors are the
nodes. The same author can belong to several papers.

In an event log, you can group events by trial or by their order. For
example,
`hypergraph(tutoring_events, action = "event", session = "trial")`
groups the event types in each trial. Adding `window = 3` groups the
event types in each run of three consecutive events within a trial.

## Usage

``` r
hypergraph(data, type = NULL, ...)
```

## Arguments

- data:

  A data frame, a list of character sequences, a matrix, a network
  (`netobject`, `cograph_network` or `tna`), a topic model from
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
  or clustered sequences (`net_clustering`, `net_mmm` or
  `netobject_group`). Give column names as strings.

- type:

  How to form hyperedges. The default `NULL` selects a construction from
  the input and the arguments (see Details).

  `"membership"`

  :   One set per identifier, such as a paper or a trial. Supply `node`
      and `hyperedge`. See
      [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md).

  `"temporal"`

  :   Memberships at an instant or over an interval. Supply `time` or
      `start` and `end`. See
      [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

  `"window"`

  :   The distinct states or codes in consecutive events within a
      sequence. See
      [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md).

  `"cliques"`

  :   Groups of mutually connected nodes in a pairwise network. See
      [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md).

- ...:

  Named arguments for the chosen construction. For example, `top = 6`
  selects frequent sets, `window = 3` sets the number of events in a
  window, and `max_size = 6` limits the size of a clique.

  **Membership and temporal tables**

  `node`, `hyperedge`

  :   Columns naming the member and the set it belongs to. With
      `node = "event", hyperedge = "step"`, each distinct event type is
      a node and each step is a hyperedge.

  `from`, `to`

  :   For an edge list, give the two endpoint columns in place of `node`
      and `hyperedge`. Each row defines one hyperedge.

  `separator`

  :   A literal string that separates members within one cell of `node`,
      such as `";"` in `"Ana; Ben"`. Surrounding spaces and empty
      entries are removed.

  `weight`

  :   Numeric column of membership weights. Static membership is binary
      by default. With `weight`, repeated entries for a node in the same
      hyperedge are summed.

  `nodes`

  :   Vector of all node names, including those with no memberships. For
      temporal data you can also give a data frame of names in the first
      column and entry times in a `start` column.

  `sparse`

  :   Set to `TRUE` to store the incidence matrix, or the incidence
      matrices of temporal snapshots, in sparse form. Default `FALSE`.

  **Event logs**

  `action`

  :   Column holding one state per row, such as `"event"`. For one
      unordered set per session or actor, leave `type = NULL` and supply
      `session`, `actor` or both. Omit the clock and window arguments.
      You can apply the set counts below.

  `actor`

  :   Column identifying whose events belong together. With
      `actor = "child"` alone as the identifier, each child contributes
      one set.

  `session`

  :   Column identifying a sequence, such as `"trial"`. When both
      identifiers are given, the same session label for different actors
      identifies separate sequences. Windows also respect these
      boundaries.

  **Counting repeated sets**

  On a membership table or unordered event log, supplying `top`,
  `min_share` or `group` counts identical sets of distinct nodes.
  Otherwise, two trials with the same events remain separate hyperedges.
  Use `hg_get(x, what = "sets")` to read the counts and shares.

  `group`

  :   Column for counting sets separately, such as `"outcome"`. Its
      value must be constant within each original hyperedge. With
      `group = "outcome", top = 6` each outcome gets its own ranking of
      up to six sets.

  `top`

  :   A positive integer keeps that many of the most frequent sets. A
      fraction between zero and one keeps the shortest ranked list
      covering that fraction of eligible observations. For example,
      `top = 0.95` covers at least 95 percent, `top = 1` keeps just the
      most frequent set, and `top = Inf` keeps all eligible sets. Ties
      are broken by set name. The default when counting is eight per
      group unless `min_share` is supplied.

  `min_share`

  :   Minimum proportion of observations in the group with this exact
      set, in (0, 1\]. For example, `min_share = 0.01` retains sets
      found in at least one percent of trials. Without `top`, all
      qualifying sets are kept.

  `states`

  :   Vector of state or topic names to retain before counting. By
      default all are used.

  `min_size`

  :   Minimum number of distinct nodes in a counted set (default `1`).
      Shares use all observations in the group as the denominator, even
      after filtering.

  `threshold`

  :   For weighted membership data, a positive minimum summed weight for
      a node to belong to a hyperedge. Applied before counting. For a
      topic model, the required minimum topic share in a document, in
      (0, 1\].

  Counted tables accept `weight` only with `threshold` and do not accept
  a custom `nodes` vector or sparse storage. Topic models count sets of
  topics per document and can use `group` from the document table.
  Clustered sequences count sets within each cluster and accept `top`,
  `min_share` and `states`.

  **Windows of events or coded messages**

  `window`

  :   Number of consecutive positions or message rows per window. An
      integer of at least two, default `3`. Repeated states occupy
      positions but appear only once in the set.

  `time`

  :   Column ordering events within each sequence, such as a timestamp
      or a position. Defaults to row order.

  `time_threshold`

  :   A gap longer than this many seconds starts a new sequence when
      `time` is given. Default `900` (15 minutes). Use `FALSE` to
      disable splitting at gaps.

  `timezone`

  :   Time zone for timestamps without one. Default `"UTC"`. See
      [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md).

  `step`

  :   Number of positions between starts of state windows. The default
      `1` slides one position at a time. Set it equal to `window` for
      disjoint blocks. Only full state windows count.

  `codes`

  :   Names of at least two numeric or logical code columns, in place of
      `action`. Positive values and `TRUE` mark active codes. Zero and
      `NA` mark inactive codes.

  `mode`

  :   For `codes`, use this instead of `step`. `"non-overlapping"`
      (default) includes the last partial block. `"overlapping"` slides
      one row at a time and keeps full windows.

  `collapse`

  :   By default (`TRUE`), windows with the same set become one
      hyperedge weighted by the number of such windows. `FALSE` keeps
      each window and records its sequence and positions.

  `min_size`

  :   Minimum number of distinct states or active codes in a window.
      Default `1`.

  `min_weight`

  :   Minimum number of windows containing the same exact set. Default
      `1`. For example, `min_weight = 1000` keeps sets observed in at
      least 1,000 windows. Values above one require `collapse = TRUE`.

  **Temporal data**

  `time`

  :   Column giving the instant of each contact. Members of the same
      hyperedge can have different contact times.

  `start`, `end`

  :   Columns giving the first and last times a membership is active,
      including both endpoints. A missing end value extends to the end
      of observation. Supplying only the `start` column gives
      instantaneous contacts.

  `time_unit`

  :   Unit for calendar times. Choose `"auto"` (default), `"seconds"`,
      `"minutes"`, `"hours"`, `"days"` or `"weeks"`. Numeric times keep
      their original scale.

  `observation_start`, `observation_end`

  :   Optional bounds on the observation period. Supply values on the
      stored time scale or dates for calendar data. Omitted bounds come
      from the data.

  **Cliques of a pairwise network**

  `threshold`

  :   Minimum absolute edge weight for two nodes to be connected.
      Default `0` keeps nonzero edges.

  `include_pairwise`

  :   Include qualifying pairs as hyperedges (default `TRUE`). Use
      `FALSE` to keep only cliques of size three or more.

  `max_size`

  :   Largest clique size to consider. An integer of at least two,
      default `3`. With `max_size = 6` and `include_pairwise = FALSE`,
      sizes three through six are eligible.

  `p`

  :   Probability of including each clique of size three or more, from
      zero to one. Default `1` keeps them all.

  `seed`

  :   Optional integer seed for sampling when `0 < p < 1`.

## Value

A static `net_hg`, or a `net_temporal_hypergraph` for temporal data. Use
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
to extract a static time slice. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to inspect the hyperedges, nodes or memberships and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to draw the
result.

## Details

**How the default type is selected**

For a data frame, `window`, `step`, `time_threshold`, `min_weight`,
`codes` or `mode` selects windows first. Otherwise, `action` selects
unordered event sets. Next, any of `time`, `start`, `end`, `time_unit`,
`observation_start` or `observation_end` selects temporal data. Other
data frames use membership. Use `type = "window"` for a wide sequence
table with one sequence per row.

A list of sequences selects windows. A network or matrix selects cliques
unless windows are requested. For windows, supply a character matrix of
sequences or a model carrying sequences. Sparse matrices are converted
to dense matrices before clique enumeration. Topic models and clustered
sequences select membership.

For unordered event sets, the `action` shortcut requires `type = NULL`.
With explicit `type = "membership"`, use `node` and `hyperedge` instead.

## Conditions

Unsupported input classes and incompatible types raise
`hypergraphs_bad_input`. Unordered event sets require an actor or a
session and reject clock arguments. Each constructor also checks its own
arguments.

## References

Battiston, F., Cencetti, G., Iacopini, I., Latora, V., Lucas, M.,
Patania, A., Young, J.-G., & Petri, G. (2020). Networks beyond pairwise
interactions: Structure and dynamics. *Physics Reports*, 874, 1-92.
[doi:10.1016/j.physrep.2020.05.004](https://doi.org/10.1016/j.physrep.2020.05.004)

## See also

[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
for a corpus;
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
for the pairwise network of a hypergraph.

## Examples

``` r
# Each paper binds its authors
authorships <- data.frame(
  paper = c("p1", "p1", "p1", "p2", "p2", "p3", "p3", "p3", "p3"),
  author = c("Ana", "Ben", "Cai", "Ana", "Dee", "Ben", "Cai", "Dee", "Eli"))
papers <- hypergraph(authorships, type = "membership", node = "author",
                     hyperedge = "paper")
papers
#> Hypergraph: 5 nodes, 3 hyperedges (sizes 2: 1, 3: 1, 4: 1)
#> Source: group membership (node = author, hyperedge = paper)
#>  hyperedge size            members
#>         p1    3      Ana, Ben, Cai
#>         p2    2           Ana, Dee
#>         p3    4 Ben, Cai, Dee, Eli

# The same papers, with the authors of a paper in one cell
records <- data.frame(
  paper = c("p1", "p2", "p3"),
  authors = c("Ana; Ben; Cai", "Ana; Dee", "Ben; Cai; Dee; Eli"))
hypergraph(records, node = "authors", hyperedge = "paper", separator = ";")
#> Hypergraph: 5 nodes, 3 hyperedges (sizes 2: 1, 3: 1, 4: 1)
#> Source: group membership (node = authors, hyperedge = paper)
#>  hyperedge size            members
#>         p1    3      Ana, Ben, Cai
#>         p2    2           Ana, Dee
#>         p3    4 Ben, Cai, Dee, Eli

# Events: the pages of each visit form one hyperedge
visits <- data.frame(
  user = c("u1", "u1", "u1", "u1", "u2", "u2"),
  visit = c(1, 1, 2, 2, 1, 1),
  page = c("home", "cart", "home", "help", "home", "cart"))
hypergraph(visits, action = "page", actor = "user", session = "visit")
#> Hypergraph: 3 nodes, 3 hyperedges (sizes 2: 3)
#> Source: group membership (node = page, hyperedge = visit)
#>  hyperedge size    members
#>       u1.1    2 cart, home
#>       u1.2    2 help, home
#>       u2.1    2 cart, home

# Count the most frequent page sets separately for each device.
visits$device <- c("phone", "phone", "laptop", "laptop", "phone", "phone")
sets <- hypergraph(visits, action = "page", actor = "user",
                   session = "visit", group = "device", top = 2)
hg_get(sets, what = "sets")
#>    group           hyperedge         set size count share
#> 1 laptop laptop: help + home help + home    2     1     1
#> 2  phone  phone: cart + home cart + home    2     2     1

# Cover at least 95 percent of trials with the most frequent event sets.
hypergraph(tutoring_events, action = "event", session = "trial", top = 0.95)
#> Hypergraph: 15 nodes, 16 hyperedges (sizes 3: 5, 4: 7, 5: 4)
#> Source: sets of event per trial, counted over all of them (cumulative 95% coverage per group)
#>                                              hyperedge size
#>           Attempt + Begin + Completed + Correct + Task    5
#>                     Attempt + Begin + Incorrect + Task    4
#>                   Attempt + Completed + Correct + Task    4
#>                             Attempt + Incorrect + Task    3
#>                             Comfort + GiveUp + Stopped    3
#>  Completed + Correct + Guidance + Question + Reattempt    5
#>             Completed + Correct + Guidance + Reattempt    4
#>    Completed + Correct + Guidance + Reattempt + Refute    5
#>     Completed + Correct + Order + Question + Reattempt    5
#>                Completed + Correct + Order + Reattempt    4
#>                                            members
#>           Attempt, Begin, Completed, Correct, Task
#>                    Attempt, Begin, Incorrect, Task
#>                  Attempt, Completed, Correct, Task
#>                           Attempt, Incorrect, Task
#>                           Comfort, GiveUp, Stopped
#>  Completed, Correct, Guidance, Question, Reattempt
#>            Completed, Correct, Guidance, Reattempt
#>    Completed, Correct, Guidance, Reattempt, Refute
#>     Completed, Correct, Order, Question, Reattempt
#>               Completed, Correct, Order, Reattempt
#> ... 6 more rows

# Keep each event set that appears in at least one percent of all trials.
hypergraph(tutoring_events, action = "event", session = "trial",
           min_share = 0.01)
#> Hypergraph: 13 nodes, 14 hyperedges (sizes 3: 4, 4: 7, 5: 3)
#> Source: sets of event per trial, counted over all of them (sets of at least 1% per group)
#>                                              hyperedge size
#>           Attempt + Begin + Completed + Correct + Task    5
#>                     Attempt + Begin + Incorrect + Task    4
#>                   Attempt + Completed + Correct + Task    4
#>                             Attempt + Incorrect + Task    3
#>                             Comfort + GiveUp + Stopped    3
#>  Completed + Correct + Guidance + Question + Reattempt    5
#>             Completed + Correct + Guidance + Reattempt    4
#>     Completed + Correct + Order + Question + Reattempt    5
#>                Completed + Correct + Order + Reattempt    4
#>             Completed + Correct + Question + Reattempt    4
#>                                            members
#>           Attempt, Begin, Completed, Correct, Task
#>                    Attempt, Begin, Incorrect, Task
#>                  Attempt, Completed, Correct, Task
#>                           Attempt, Incorrect, Task
#>                           Comfort, GiveUp, Stopped
#>  Completed, Correct, Guidance, Question, Reattempt
#>            Completed, Correct, Guidance, Reattempt
#>     Completed, Correct, Order, Question, Reattempt
#>               Completed, Correct, Order, Reattempt
#>            Completed, Correct, Question, Reattempt
#> ... 4 more rows

# Each page is present at the position when it was visited.
visits$position <- c(1, 2, 1, 2, 1, 2)
visits$id <- paste(visits$user, visits$visit, sep = ".")
timed <- hypergraph(visits, type = "temporal", node = "page",
                    hyperedge = "id", time = "position")
hg_snapshot(timed, at = 2, mode = "cumulative")
#> Hypergraph: 3 nodes, 3 hyperedges (sizes 2: 3)
#> Source: group membership (node = page, hyperedge = id)
#>  hyperedge size    members
#>       u1.1    2 cart, home
#>       u1.2    2 help, home
#>       u2.1    2 cart, home

# Retain the two-page sets that occur in at least two windows.
hypergraph(visits, type = "window", action = "page", actor = "user",
           session = "visit", time = "position", window = 2, min_weight = 2)
#> Hypergraph: 3 nodes, 1 hyperedges (sizes 2: 1)
#> Source: windowed sequences, window = 2, step = 1 (3 windows from 3 sequences)
#>  hyperedge size    members weight
#>         h1    2 cart, home      2

# Coded messages: the codes of two consecutive messages form one hyperedge
chat <- data.frame(
  group = c("g1", "g1", "g1", "g1", "g2", "g2"),
  sent = as.POSIXct("2024-01-01 10:00", tz = "UTC") + c(0, 60, 90, 200, 0, 30),
  plan = c(1, 0, 1, 0, 1, 0), monitor = c(1, 1, 0, 0, 0, 1),
  emotion = c(0, 0, 1, 1, 0, 1))
hypergraph(chat, codes = c("plan", "monitor", "emotion"), actor = "group",
           time = "sent", window = 2)
#> Hypergraph: 3 nodes, 3 hyperedges (sizes 2: 2, 3: 1)
#> Source: windows of rows, window = 2, non-overlapping (3 windows from 2 sequences)
#>  hyperedge size                members weight
#>         h1    3 emotion, monitor, plan      1
#>         h2    2          emotion, plan      1
#>         h3    2          monitor, plan      1

# Sequences: the states of two consecutive positions form one hyperedge
sessions <- list(c("a", "b", "c", "a"), c("b", "c", "d"))
hypergraph(sessions, window = 2)
#> Hypergraph: 4 nodes, 4 hyperedges (sizes 2: 4)
#> Source: windowed sequences, window = 2, step = 1 (5 windows from 2 sequences)
#>  hyperedge size members weight
#>         h1    2    a, b      1
#>         h2    2    a, c      1
#>         h3    2    b, c      2
#>         h4    2    c, d      1

# A network: its edges and its triangle become hyperedges
weights <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3, 3,
                  dimnames = list(c("x", "y", "z"), c("x", "y", "z")))
hypergraph(weights)
#> Hypergraph: 3 nodes, 4 hyperedges (sizes 2: 3, 3: 1)
#> Source: network cliques (p = 1.00, include_pairwise = TRUE, max_size = 3)
#>  hyperedge size members
#>         h1    2    y, z
#>         h2    2    x, y
#>         h3    2    x, z
#>         h4    3 x, y, z
# Keep only the triangle.
hypergraph(weights, type = "cliques", threshold = 0.5,
           max_size = 3, include_pairwise = FALSE)
#> Hypergraph: 3 nodes, 1 hyperedges (sizes 3: 1)
#> Source: network cliques (p = 1.00, include_pairwise = FALSE, max_size = 3)
#>  hyperedge size members
#>         h1    3 x, y, z
```
