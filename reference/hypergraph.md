# Build a hypergraph

`hypergraph()` builds a hypergraph from a data frame, a list of
sequences, a network or a fitted model, and returns a `net_hg`, the
object every `hg_*()` verb reads. A hyperedge binds any number of nodes
at once: the authors of a paper, the codes of a chat message, the states
of a window of a sequence. The arguments given declare what the nodes
and the hyperedges are; column names are never read as roles.

Each type of hypergraph has its own arguments, given here by name and
described on the page of its type, as in
`hypergraph(authorships, type = "membership", node = "author", hyperedge = "paper")`.
The result is that type's result. Print it for an overview;
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns one row per hyperedge, node or membership, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) plots the
hyperedges.

## Usage

``` r
hypergraph(data, type = NULL, ...)
```

## Arguments

- data:

  The input: a data frame; a list of sequences, each a character vector;
  a network (a weight matrix, a sparse matrix, a `netobject`, a
  `cograph_network` or a `tna` model); a topic model from
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md);
  or a clustering of sequences (`net_clustering`, `net_mmm`,
  `netobject_group`). Any other class raises `hypergraphs_bad_input`.

- type:

  What the hyperedges are. Each type has its own page with its
  arguments:

  |  |  |  |
  |----|----|----|
  | `"membership"` | each value of a column binds the nodes of its rows, such as the authors of a paper | see [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md) for details |
  | `"temporal"` | membership with a time on each hyperedge | see [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md) for details |
  | `"window"` | consecutive events, or coded messages, in windows | see [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md) for details |
  | `"cliques"` | the cliques of a pairwise network | see [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md) for details |

  Default `NULL` reads the type from the input and the arguments given:
  a network is `"cliques"` and a list of sequences `"window"`; a data
  frame is `"window"` with `window` or `codes`, `"temporal"` with
  `time`, `start` or `end`, and `"membership"` otherwise. Event data
  named with `action` and `session` (or `actor`) are membership data:
  the states of each session form one hyperedge. A topic model or a
  clustering of sequences is `"membership"`. A type the input cannot be
  built as raises `hypergraphs_bad_input`.

- ...:

  The arguments of the type, by name, as listed on its page, such as
  `node` and `hyperedge`, `action` and `session`, or `codes` and
  `window`.

## Value

A `net_hg` (a `net_temporal_hypergraph` for data with a time), identical
to the result of the type's function, such as
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md).

## Conditions

`hypergraphs_bad_input` for an input of another class, for event data
given `time` without `window` (the states of a session form an unordered
set), and the conditions of the constructor called.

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
```
