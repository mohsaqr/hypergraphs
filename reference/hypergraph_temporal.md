# Build a temporal hypergraph

`hypergraph(type = "temporal")` and its shorthand
`hypergraph_temporal()` construct a hypergraph in which hyperedges and
their memberships are associated with time. Three input formats are
supported:

- **Edge list:** Each row defines a pairwise relation using the columns
  specified by `from` and `to`. Each relation forms a hyperedge of size
  two, allowing ordinary temporal networks to be represented as temporal
  hypergraphs.

- **Membership data:** Each row associates a node with a hyperedge using
  the columns specified by `node` and `hyperedge`. Nodes sharing the
  same hyperedge identifier belong to the same hyperedge.

- **Sequence data:** Each session defines a hyperedge whose members are
  the states observed during that session.

Relational data support two temporal formats, and the clock arguments
given select the format:

- Interval:

  The `start` and `end` columns define the closed interval during which
  a hyperedge is active. A missing `end` indicates that the hyperedge
  remains active through the end of the observation window.

- Contact:

  The `time` column defines the instant at which a hyperedge occurs. A
  contact hyperedge is active only at that instant. To retain hyperedges
  after their first occurrence, use `mode = "cumulative"` in
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md),
  [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md)
  or
  [`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md).
  Cumulative aggregation is a property of the snapshot rather than the
  underlying data.

Sequence data may be supplied as a wide table with one row per session
and one column per state position, a list of character vectors, or a
`tna` or `netobject` model constructed from such data. A table is
automatically recognized as sequence data when no column roles are
specified, all columns are categorical, and the column names do not
suggest relational or temporal data, such as `from`, `time`, or the
combination of `actor` and `group`. Tables with such names require
explicit column specification; otherwise, a `hypergraphs_bad_input`
error is raised.

Each session forms a hyperedge containing the states observed in its
sequence. Each state occurrence defines a contact membership at its
corresponding position, from 1 to the length of the session. Time is
therefore measured in `"step"` units and represents sequence order.

In all input formats, individual memberships may have their own temporal
information. For example, an attendance log may record a different time
for each participant rather than a single time for the entire group. In
this case, the hyperedge spans the period from its earliest to its
latest membership, while each membership is active only during its own
interval or at its own contact time.

Snapshots retain the memberships present within the specified temporal
window, whatever the input shape. For sequence data, for example,
`mode = "cumulative"` at step `t` includes all states observed in each
session up to and including that step, and `window = 3` at step `t`
includes states observed from `t` to `t + 2`. When every membership
carries the time of its hyperedge, as in a tribunal or a citation block,
the snapshots are the same as with hyperedge-level times.

Column roles must be specified explicitly for relational data. Supplied
column names must match the names in `data` exactly.

Times may be supplied as numeric values, `Date` or `POSIXct` objects, or
character strings representing dates or date-times. Numeric times are
retained unchanged and expressed in `"step"` units. Calendar times are
converted to elapsed time relative to the earliest time in the data. The
unit is selected automatically according to the temporal span (`"days"`
for spans exceeding three days), or specified through `time_unit`. Both
the time unit and the origin are stored in the object and displayed by
[`print()`](https://rdrr.io/r/base/print.html).

Subsequent temporal arguments, including `at`, `start`, `end` and the
observation bounds, may be specified as numeric values on the stored
time scale or, for calendar-based hypergraphs, as dates. All `time`
columns in returned results use the stored time scale.

The observation window may be specified independently of the data using
`observation_start` and `observation_end`. These bounds determine the
range of snapshot times and the temporal measurement grid. Open-ended
hyperedges remain active through `observation_end`. The observation
bounds do not modify the stored memberships, and
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the original membership spells. By default, the observation
window extends from the earliest to the latest time in the data.

Memberships with missing or empty node identifiers, hyperedge
identifiers or times, or with missing weights, are omitted. A
`hypergraphs_dropped_rows` warning reports the number of affected input
rows. Missing `end` values are permitted and indicate open-ended
intervals. Temporal strings that cannot be parsed raise a
`hypergraphs_unparsed_time` error.

Additional columns whose values are constant within each hyperedge are
retained as hyperedge attributes in the edge metadata. These attributes
can be used to color hyperedges in
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to identify
the source of a citation block in
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).
Columns whose values vary within a hyperedge are not retained.

## Usage

``` r
hypergraph_temporal(
  data,
  from = NULL,
  to = NULL,
  node = NULL,
  hyperedge = NULL,
  time = NULL,
  start = NULL,
  end = NULL,
  weight = NULL,
  nodes = NULL,
  time_unit = "auto",
  observation_start = NULL,
  observation_end = NULL,
  sparse = FALSE,
  separator = NULL
)

# S3 method for class 'net_temporal_hypergraph'
print(x, n = 10L, ...)

# S3 method for class 'net_temporal_hypergraph'
summary(object, ...)
```

## Arguments

- data:

  A data frame with one row per relation or membership, a wide sequence
  table, a list of character vectors, or a `tna` or `netobject` model
  constructed from sequence data.

- from, to:

  Column names identifying the endpoints of pairwise relations. Both
  must be specified when supplying an edge list. Relational data require
  either `from` and `to` or `node` and `hyperedge`; otherwise, a
  `hypergraphs_bad_input` error is raised.

- node, hyperedge:

  Column names identifying nodes and their hyperedge memberships,
  respectively. Nodes with the same hyperedge identifier belong to the
  same hyperedge. Both arguments must be specified when supplying
  membership data.

- time:

  Column name identifying the occurrence time of a contact hyperedge.

- start, end:

  Column names identifying the beginning and end of an interval. If
  `start` is specified without `end`, the data are treated as contact
  data.

- weight:

  Optional column name identifying membership weights.

- nodes:

  Optional specification of the node universe, either as a character
  vector of node names or as a data frame whose first column contains
  the node names. An optional `start` column specifies each node's entry
  time on the same time scale as `data`. Nodes that never belong to a
  hyperedge are retained as zero-degree nodes in every snapshot.
  [`hg_growth()`](https://pak.dynasite.org/hypergraphs/reference/hg_growth.md)
  counts each node from its specified entry time. The node universe must
  contain all nodes observed in `data`.

- time_unit:

  Time unit for calendar-based data. One of `"auto"` (the default),
  `"seconds"`, `"minutes"`, `"hours"`, `"days"` or `"weeks"`. Numeric
  times are retained unchanged and expressed in `"step"` units.

- observation_start, observation_end:

  Optional lower and upper bounds of the observation window,
  respectively. Supply numeric values on the stored time scale or dates
  for calendar-based hypergraphs. If either bound is omitted, the
  corresponding temporal limit of the data is used.

- sparse:

  Logical. If `TRUE`, the incidence matrix of each snapshot is stored as
  a sparse `Matrix`. Defaults to `FALSE`.

- separator:

  Optional string used to split values in the `node` column into
  separate membership rows before constructing the hypergraph. This is
  useful when multiple members are stored in a single delimited cell, as
  in the `citationcelex` and `eurovoc` fields of EUR-Lex data or the
  reference and keyword fields of Scopus and Web of Science exports. For
  example, `separator = ";"` splits semicolon-delimited values. Leading
  and trailing whitespace is removed from each member, and empty values
  are discarded. Rows with no remaining members do not contribute a
  hyperedge.

- x:

  A `net_temporal_hypergraph` object (for
  [`print()`](https://rdrr.io/r/base/print.html)).

- n:

  Number of membership rows to display. Defaults to `10`.

- ...:

  Additional arguments. Ignored.

- object:

  A `net_temporal_hypergraph` (for `summary`).

## Value

An object of class `net_temporal_hypergraph` containing:

- The membership table, with columns `node`, `edge`, `start`, `end` and
  `weight`.

- The hyperedge metadata, with columns `edge`, `start`, `end` and any
  retained hyperedge attributes.

- The node universe and node entry times.

- The sorted event times.

- The temporal `format`, either `"interval"` or `"contact"`.

- The `time_unit` and temporal `origin`.

- The `observation` bounds.

Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
with `what = "memberships"`, `what = "edges"` or `what = "nodes"` to
retrieve the corresponding table.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a one-row
summary of the hypergraph.

The [`print()`](https://rdrr.io/r/base/print.html) method returns `x`
invisibly. The [`summary()`](https://rdrr.io/r/base/summary.html) method
returns a one-row `data.frame` with the following columns:

- `n_nodes`:

  Number of nodes.

- `n_hyperedges`:

  Number of hyperedges.

- `n_event_times`:

  Number of event times.

- `first_time`, `last_time`:

  First and last times.

- `n_memberships`:

  Number of memberships.

- `mean_edge_size`, `median_edge_size`:

  Mean and median numbers of distinct members per hyperedge.

- `mean_duration`:

  Mean duration, or `NA` for a contact log.

- `format`:

  Temporal hypergraph format.

- `time_unit`:

  Time unit of the hypergraph.

## Examples

``` r
seats <- data.frame(
  case = c("A", "A", "A", "B", "B", "B"),
  arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
  constituted = c(1, 1, 1, 2, 2, 2), concluded = c(4, 4, 4, 5, 5, 5),
  sector = c("oil", "oil", "oil", "gas", "gas", "gas")
)
thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                           start = "constituted", end = "concluded")
thg
#> Temporal hypergraph: 5 nodes, 2 hyperedges, 4 event times
#> Format: interval (a hyperedge is active from its start to its end)
#> Time: time (numeric steps); observed from 1 to 5
#>  edge start end members   
#>     A     1   4 p1, a1, a2
#>     B     2   5 p2, a1, a3
hg_snapshot(thg, at = 3)
#> Hypergraph: 5 nodes, 2 hyperedges (sizes 3: 2)
#> Source: group membership (node = arbitrator, hyperedge = case)
#>  hyperedge size    members
#>          A    3 a1, a2, p1
#>          B    3 a1, a3, p2

# a contact log on a calendar: instants at each date, cumulative on request
contact_dates <- as.Date(c("2024-01-01", "2024-01-05", "2024-01-09"))
contacts <- data.frame(from = c("a", "b", "c"), to = c("b", "c", "a"),
                       date = contact_dates)
calls <- hypergraph_temporal(contacts, from = "from", to = "to",
                             time = "date")
calls
#> Temporal hypergraph: 3 nodes, 3 hyperedges, 3 event times
#> Format: contact (a hyperedge is an instantaneous event; mode = "cumulative"
#>   keeps every hyperedge once it appears)
#> Time: days since 2024-01-01; observed from 2024-01-01 to 2024-01-09
#>  edge      start members
#>    e1 2024-01-01    a, b
#>    e2 2024-01-05    b, c
#>    e3 2024-01-09    c, a
hg_snapshot(calls, at = as.Date("2024-01-05"))
#> Hypergraph: 2 nodes, 1 hyperedge (sizes 2: 1)
#> Source: group membership (node = node, hyperedge = edge)
#>  hyperedge size members
#>         e2    2    b, c
hg_snapshot(calls, at = as.Date("2024-01-05"), mode = "cumulative")
#> Hypergraph: 3 nodes, 2 hyperedges (sizes 2: 2)
#> Source: group membership (node = node, hyperedge = edge)
#>  hyperedge size members
#>         e1    2    a, b
#>         e2    2    b, c
```
