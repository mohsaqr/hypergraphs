# Construct a hypergraph from different data structures

`hypergraph()` constructs a hypergraph from a supported data structure.
A hypergraph consists of a set of nodes and a collection of hyperedges,
where each hyperedge can contain any number of nodes. Unlike an ordinary
network, which represents relationships between pairs of nodes, a
hypergraph preserves relationships involving multiple nodes as a single
unit.

For example, a paper and its authors can be represented as one hyperedge
containing all contributing authors. Similarly, a trial and the
different types of events observed during that trial can form a single
hyperedge. Representing these relationships as an ordinary network would
require converting them into pairs, thereby losing the information that
the nodes originally belonged to the same group.

The `hypergraph()` function provides a unified interface for
constructing hypergraphs from different types of data. Depending on the
input and supplied arguments, it selects one of four construction
methods: membership, temporal, window-based, or clique-based
construction. Alternatively, the construction method can be specified
explicitly through `type`.

The function delegates construction to
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
[`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md),
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
or
[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
and returns their result unchanged.

## Usage

``` r
hypergraph(data, type = NULL, ...)
```

## Arguments

- data:

  An object containing the information from which the hypergraph is
  constructed. Supported inputs include:

  - A data frame in long format, with one row per membership or event.

  - A list of character vectors, where each vector represents a
    sequence.

  - A square numeric matrix containing edge weights.

  - A network object of class `netobject`, `cograph_network`, or `tna`.

  - A topic model created with
    [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
    where documents are represented as hyperedges over their topics.

  - A clustered sequence object of class `net_clustering`, `net_mmm`, or
    `netobject_group`, where sets are counted within each cluster.

- type:

  An optional character string specifying the construction method.
  Supported values are `"membership"`, `"temporal"`, `"window"`, and
  `"cliques"`. When `NULL`, the construction method is inferred from the
  input class and supplied arguments.

  If the requested construction is incompatible with the input, the
  function raises an error indicating the construction types supported
  by that input.

- ...:

  Additional arguments passed to the selected construction function.
  These arguments specify the node and hyperedge identifiers, temporal
  information, sequence windows, edge thresholds, counting rules, and
  other construction-specific options.

## Value

A hypergraph object of class `net_hg`, or an object of class
`net_temporal_hypergraph` when temporal information is included.

The returned object contains the nodes, hyperedges, and their membership
information. Depending on the construction method, it may also contain
temporal information, weights, frequencies, or sequence positions.

Printing the object displays its hyperedges, their sizes, and their
members.

The resulting hypergraph can be examined using
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
which retrieves hyperedges, nodes, or memberships as a data frame. The
generic [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
visualizes each hyperedge as a region surrounding its member nodes.

For temporal hypergraphs,
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
extracts a static hypergraph at a specified instant or over a specified
period.

## Construction methods

The function supports four methods for defining hyperedges. Each method
represents a different interpretation of what constitutes a group of
nodes.

### Membership hypergraphs

Membership construction creates one hyperedge for each distinct group
identified in the data. It is appropriate when the input explicitly
records which nodes belong to which group.

For a data frame, the `node` argument identifies the column containing
node names, while `hyperedge` identifies the column containing group
identifiers. Each distinct hyperedge identifier defines one hyperedge
containing all associated nodes.

For example, an authorship table can represent papers as hyperedges and
authors as nodes. All authors associated with the same paper belong to
one hyperedge.

Membership construction can also use an edge list. In this case, `from`
and `to` identify the endpoint columns, and each row defines a
hyperedge.

When multiple members are stored in a single cell, `separator` specifies
the literal character separating their names. Surrounding whitespace and
empty entries are removed.

Membership data can optionally include weights through `weight`. By
default, membership is binary. When weights are supplied, repeated
entries for the same node within a hyperedge are summed.

### Temporal hypergraphs

Temporal construction represents memberships together with their
associated times. It is used when the presence of nodes within
hyperedges changes over time.

The `time` argument identifies the instant at which a membership occurs.
Alternatively, `start` and `end` identify the beginning and end of a
membership interval. Both interval endpoints are included. A missing end
value indicates that the membership remains active until the end of the
observation period. Supplying only `start` represents instantaneous
contacts.

The temporal scale can be specified through `time_unit`, which accepts
`"auto"`, `"seconds"`, `"minutes"`, `"hours"`, `"days"`, or `"weeks"`.
Numeric times retain their original scale.

The observation period can be restricted using `observation_start` and
`observation_end`. If these values are omitted, the observation
boundaries are inferred from the data.

Temporal construction returns an object of class
`net_temporal_hypergraph`. The resulting object can be examined at a
particular instant or over a period using
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md).

### Window-based hypergraphs

Window construction identifies hyperedges from consecutive events or
states in a sequence. It is appropriate when the relationship between
nodes is determined by their proximity in an observed sequence rather
than by an explicitly recorded group.

The `window` argument determines the number of consecutive positions or
message rows included in each window. Its default value is three, and it
must be an integer of at least two.

The `step` argument specifies the distance between the starting
positions of successive windows. Its default value is one, producing
overlapping windows. Setting `step` equal to `window` produces
non-overlapping blocks.

When a sequence contains repeated states, each state occupies its
original position in the window but appears only once in the resulting
hyperedge.

The `time` argument can specify the ordering of events within each
sequence. When it is omitted, the original row order is used. If a time
column is supplied, `time_threshold` determines the maximum permitted
gap between consecutive events before a new sequence is started. Its
default value is 900 seconds. Setting it to `FALSE` disables this
splitting behavior.

By default, identical hyperedges generated from different windows are
collapsed into one hyperedge, with their frequency recorded as a weight.
Setting `collapse = FALSE` retains individual windows and records their
corresponding sequence and positions.

The `min_size` argument specifies the minimum number of distinct states
required in a window. The `min_weight` argument specifies the minimum
number of windows in which an identical set must occur. Values greater
than one for `min_weight` require `collapse = TRUE`.

Window construction also supports numeric or logical code columns
through `codes`. Positive numeric values and `TRUE` indicate active
codes, while zero and `NA` indicate inactive codes. In this case, `mode`
determines whether windows are overlapping or non-overlapping.

### Clique-based hypergraphs

Clique construction derives hyperedges from a pairwise network. Each
clique becomes a hyperedge containing all nodes in that clique.

A clique represents a set of nodes in which every pair of nodes is
connected. Consequently, clique-based construction provides a way of
deriving higher-order structures from an existing network.

The `threshold` argument specifies the minimum absolute edge weight
required for two nodes to be considered connected. Its default value is
zero, retaining nonzero edges.

By default, qualifying pairs are also included as hyperedges. Setting
`include_pairwise = FALSE` retains only cliques containing three or more
nodes.

The `max_size` argument determines the largest clique size considered.
Its default value is three, and it must be an integer of at least two.

For cliques of size three or greater, `p` specifies the probability of
retaining each clique. Its default value is one, meaning that all
eligible cliques are retained. When sampling is used, `seed` can specify
an integer random seed.

An important distinction is that a clique-derived hyperedge represents a
structural property of the network. It indicates that all pairs of nodes
are connected, but does not establish that these nodes were observed
participating together in an actual group or event.

## Automatic construction

When `type = NULL`, `hypergraph()` determines the construction method
from the input and its arguments.

For data frames, the following rules are applied in order:

1.  If any of `window`, `step`, `time_threshold`, `min_weight`, `codes`,
    or `mode` is supplied, window construction is selected.

2.  Otherwise, if `action` is supplied, unordered event-set construction
    is selected.

3.  Otherwise, if any of `time`, `start`, `end`, `time_unit`,
    `observation_start`, or `observation_end` is supplied, temporal
    construction is selected.

4.  Otherwise, membership construction is selected.

A wide data frame containing one sequence per row does not automatically
trigger window construction. In this case, specify `type = "window"`
explicitly.

A list of character vectors always produces a window-based hypergraph. A
matrix or network object produces a clique-based hypergraph unless a
window argument is supplied and the input contains the required sequence
information. Sparse matrices are converted to dense matrices before
clique construction.

Topic models and clustered sequences use membership construction.

## Counting unordered event sets

When `type = NULL`, an event log can be interpreted as a collection of
unordered event sets by supplying `action` together with `session`,
`actor`, or both.

The `action` argument identifies the column containing the event or
state observed at each row. The `session` argument identifies the
sequence to which an event belongs, while `actor` identifies the entity
associated with the events.

When only `actor` is supplied, each actor contributes one set. When both
`actor` and `session` are supplied, session identifiers are interpreted
separately for each actor.

Unlike window construction, unordered event-set construction does not
preserve event order or require consecutive observations. It creates one
set of distinct events for each identified actor or session.

The resulting sets can be counted and filtered using `top`, `min_share`,
`group`, and `min_size`. Identical sets are counted separately within
their respective groups. The resulting frequencies and proportions can
be retrieved using `hg_get(x, what = "sets")`.

## Set-counting arguments

The following arguments control the selection and counting of identical
sets in membership data, unordered event logs, topic models, and
clustered sequences.

- `group`: A column used to count sets separately within different
  groups. Its value must remain constant within each original hyperedge.
  For example, specifying `group = "outcome"` and `top = 6` produces a
  separate ranking of up to six sets for each outcome.

- `top`: A positive integer specifying the maximum number of the most
  frequent sets to retain. A value between zero and one specifies the
  proportion of eligible observations that the retained sets must cover.
  For example, `top = 0.95` retains the shortest ranked list of sets
  covering at least 95 percent of eligible observations. Setting
  `top = 1` retains only the most frequent set, while `top = Inf`
  retains all eligible sets.

  When counting is performed, the default is eight sets per group unless
  `min_share` is supplied. Ties are resolved by set name.

- `min_share`: The minimum proportion of observations in a group that
  must contain an identical set for it to be retained. Values must be in
  the interval `(0, 1]`. For example, `min_share = 0.01` retains sets
  occurring in at least one percent of observations in the group. When
  `top` is not supplied, all sets satisfying this criterion are
  retained.

- `states`: A vector of state or topic names to retain before counting.
  By default, all available states are included.

- `min_size`: The minimum number of distinct nodes required in a counted
  set. Its default value is one. When calculating shares, all
  observations in the group are used as the denominator, including
  observations excluded by filtering.

- `threshold`: For weighted membership data, specifies the minimum
  summed weight required for a node to belong to a hyperedge. The
  threshold is applied before counting. For topic models, it specifies
  the minimum topic share within a document and must be between zero and
  one.

Counted tables accept `weight` only when `threshold` is supplied. They
do not support a custom `nodes` vector or sparse storage.

## Additional arguments

- `nodes`:

  A vector containing all node names to include in the hypergraph,
  including nodes without memberships. For temporal data, this argument
  can also be a data frame containing node names in its first column and
  entry times in a column named `start`.

- `sparse`:

  Logical. If `TRUE`, the incidence matrix, or the incidence matrices of
  temporal snapshots, are stored in sparse form. The default is `FALSE`.

- `timezone`:

  The time zone used for timestamps without an explicitly specified time
  zone. The default is `"UTC"`.

## See also

[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
[`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md),
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
and
[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
for the individual construction methods.

[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
for extracting temporal snapshots;
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
for retrieving hypergraph data;
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
for describing hypergraph structure;
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
for deriving a pairwise network from a hypergraph; and
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
for constructing hypergraphs from a text corpus.

## Examples

``` r
# ---- Membership construction ----
# Each paper is represented as a hyperedge containing its authors.
authorships <- data.frame(
  paper = c("p1", "p1", "p1", "p2", "p2",
            "p3", "p3", "p3", "p3"),
  author = c("Ana", "Ben", "Cai", "Ana", "Dee",
             "Ben", "Cai", "Dee", "Eli")
)

papers <- hypergraph(
  authorships,
  node = "author",
  hyperedge = "paper"
)

papers
#> Hypergraph: 5 nodes, 3 hyperedges (sizes 2: 1, 3: 1, 4: 1)
#> Source: group membership (node = author, hyperedge = paper)
#>  hyperedge size            members
#>         p1    3      Ana, Ben, Cai
#>         p2    2           Ana, Dee
#>         p3    4 Ben, Cai, Dee, Eli

# The same information can be represented with multiple authors stored in
# a single cell.
records <- data.frame(
  paper = c("p1", "p2", "p3"),
  authors = c(
    "Ana; Ben; Cai",
    "Ana; Dee",
    "Ben; Cai; Dee; Eli"
  )
)

hypergraph(
  records,
  node = "authors",
  hyperedge = "paper",
  separator = ";"
)
#> Hypergraph: 5 nodes, 3 hyperedges (sizes 2: 1, 3: 1, 4: 1)
#> Source: group membership (node = authors, hyperedge = paper)
#>  hyperedge size            members
#>         p1    3      Ana, Ben, Cai
#>         p2    2           Ana, Dee
#>         p3    4 Ben, Cai, Dee, Eli

# ---- Unordered event sets ----
# An event log can be converted into hyperedges representing the distinct
# event types observed in each trial. The `top` argument retains the four
# most frequent sets.
trial_sets <- hypergraph(
  tutoring_events,
  action = "event",
  session = "trial",
  top = 4
)

hg_get(trial_sets, what = "sets")
#>        group                                    hyperedge
#> 1 All trials         Attempt + Completed + Correct + Task
#> 2 All trials                   Attempt + Incorrect + Task
#> 3 All trials Attempt + Begin + Completed + Correct + Task
#> 4 All trials             Guidance + Incorrect + Reattempt
#>                                            set size count      share
#> 1         Attempt + Completed + Correct + Task    4  7229 0.35047998
#> 2                   Attempt + Incorrect + Task    3  2932 0.14215068
#> 3 Attempt + Begin + Completed + Correct + Task    5  2245 0.10884321
#> 4             Guidance + Incorrect + Reattempt    3   975 0.04727044

# ---- Window construction ----
# Hyperedges from windows of three consecutive events within each trial.
# Only sets occurring in at least 1,000 windows are retained.
hypergraph(
  tutoring_events,
  action = "event",
  session = "trial",
  time = "position",
  window = 3,
  min_weight = 1000
)
#> Hypergraph: 15 nodes, 10 hyperedges (sizes 2: 1, 3: 9)
#> Source: windowed sequences, window = 3, step = 1
#>   (43104 windows from 20626 sequences)
#>  hyperedge size                        members weight
#>         h1    3           Attempt, Begin, Task   2848
#>         h2    3    Attempt, Completed, Correct   9474
#>         h3    3         Attempt, Correct, Task   9474
#>         h4    3       Attempt, Incorrect, Task   3835
#>         h5    2                Comfort, GiveUp   1231
#>         h6    3  Completed, Correct, Reattempt   3163
#>         h7    3   Correct, Guidance, Reattempt   1087
#>         h8    3   Correct, Question, Reattempt   1561
#>         h9    3 Guidance, Incorrect, Reattempt   1087
#>        h10    3 Incorrect, Question, Reattempt   1616

# A list of sequences can also be supplied directly. Each sequence
# produces windows of two consecutive positions.
hypergraph(
  list(
    c("a", "b", "c", "a"),
    c("b", "c", "d")
  ),
  window = 2
)
#> Hypergraph: 4 nodes, 4 hyperedges (sizes 2: 4)
#> Source: windowed sequences, window = 2, step = 1 (5 windows from 2 sequences)
#>  hyperedge size members weight
#>         h1    2    a, b      1
#>         h2    2    a, c      1
#>         h3    2    b, c      2
#>         h4    2    c, d      1

# ---- Temporal construction ----
# Website visits as temporal memberships. Each visit is a hyperedge
# containing the pages opened during that visit.
visits <- data.frame(
  visit = c("u1.1", "u1.1", "u1.2",
            "u1.2", "u2.1", "u2.1"),
  page = c("home", "cart", "home",
           "help", "home", "cart"),
  position = c(1, 2, 1, 2, 1, 2)
)

timed <- hypergraph(
  visits,
  node = "page",
  hyperedge = "visit",
  time = "position"
)

hg_snapshot(
  timed,
  at = 2,
  mode = "cumulative"
)
#> Hypergraph: 3 nodes, 3 hyperedges (sizes 2: 3)
#> Source: group membership (node = page, hyperedge = visit)
#>  hyperedge size    members
#>       u1.1    2 cart, home
#>       u1.2    2 help, home
#>       u2.1    2 cart, home

# ---- Clique construction ----
# A pairwise network can be converted into a hypergraph by identifying its
# cliques.
weights <- matrix(
  c(0, 1, 1,
    1, 0, 1,
    1, 1, 0),
  3, 3,
  dimnames = list(
    c("x", "y", "z"),
    c("x", "y", "z")
  )
)

hypergraph(weights)
#> Hypergraph: 3 nodes, 4 hyperedges (sizes 2: 3, 3: 1)
#> Source: network cliques (p = 1.00, include_pairwise = TRUE, max_size = 3)
#>  hyperedge size members
#>         h1    2    y, z
#>         h2    2    x, y
#>         h3    2    x, z
#>         h4    3 x, y, z

# To retain only cliques of size three or greater, exclude pairwise
# hyperedges.
hypergraph(
  weights,
  include_pairwise = FALSE
)
#> Hypergraph: 3 nodes, 1 hyperedge (sizes 3: 1)
#> Source: network cliques (p = 1.00, include_pairwise = FALSE, max_size = 3)
#>  hyperedge size members
#>         h1    3 x, y, z
```
