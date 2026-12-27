# Build a hypergraph from membership data

`hypergraph(type = "membership")`, or equivalently
`hypergraph_membership()`, constructs a hypergraph from observed group
memberships. The input contains one row per node belonging to a
hyperedge. Nodes that share the same hyperedge identifier form a single
hyperedge, representing, for example, the authors of a paper, the
members of a team or the decisions in a citation block.

Alternatively, the input can be a pairwise edge list specified by `from`
and `to`, with each row representing a hyperedge of size two. An
optional weight column allows the construction of a weighted incidence
matrix.

## Usage

``` r
hypergraph_membership(
  data,
  node = NULL,
  hyperedge = NULL,
  weight = NULL,
  nodes = NULL,
  sparse = FALSE,
  separator = NULL,
  from = NULL,
  to = NULL,
  top = NULL,
  states = NULL,
  threshold = NULL,
  min_size = 1L,
  group = NULL,
  min_share = NULL
)

group_hypergraph(
  data,
  node = NULL,
  hyperedge = NULL,
  weight = NULL,
  nodes = NULL,
  sparse = FALSE,
  separator = NULL,
  from = NULL,
  to = NULL,
  top = NULL,
  states = NULL,
  threshold = NULL,
  min_size = 1L,
  group = NULL,
  min_share = NULL
)
```

## Arguments

- data:

  A data frame in long format, with one row per node-hyperedge
  membership or per pairwise edge; a fitted mixed-membership topic
  model; or a sequence clustering object. Supported clustering objects
  include mixture Markov models (`net_mmm`), distance-based clusterings
  (`net_clustering`) and the corresponding groups of networks
  (`netobject_group`). See the sections below.

- node:

  Character. Name of the column containing the node identifiers, such as
  people, events, words or items.

- hyperedge:

  Character. Name of the column containing the hyperedge identifiers,
  such as sessions, trials, teams or citation blocks. Column roles are
  not inferred from column names. Specify either `node` and `hyperedge`
  or `from` and `to`; otherwise, a `hypergraphs_bad_input` error is
  raised.

- weight:

  Character or `NULL`. Name of the column containing membership weights.
  Weights are summed for each node-hyperedge pair to construct a
  weighted incidence matrix. The default, `NULL`, constructs a binary
  incidence matrix with entries of zero or one.

- nodes:

  Optional vector specifying the complete set of nodes. Nodes without
  observed memberships are retained as rows of zeros in the incidence
  matrix. This is needed, for example, in citation hypergraphs, where
  every decision is a node but some are never cited.

- sparse:

  Logical. Whether to store the incidence matrix as a sparse `Matrix`
  object. Sparse storage is recommended for large, sparse data sets,
  such as the full GFCC citation-block corpus.

- separator:

  Character string used to split entries in the `node` column into
  individual members before constructing the hypergraph. This is useful
  for bibliographic data in which multiple members are stored in a
  single delimited field, such as the EUR-Lex `citationcelex` and
  `eurovoc` fields or the reference and keyword fields of Scopus and Web
  of Science exports. For semicolon-delimited data, use
  `separator = ";"`. Whitespace is trimmed from the resulting members,
  empty members are discarded, and rows containing no remaining members
  contribute no hyperedge.

- from, to:

  Character. Names of the columns containing the endpoints of a pairwise
  edge list, as an alternative to `node` and `hyperedge`.

- top:

  Controls how many of the most frequent sets are retained. A positive
  whole number specifies the maximum number of sets to retain. A
  fraction in (0, 1) retains the smallest number of sets, ranked by
  decreasing frequency, whose cumulative counts account for at least
  that fraction of eligible transactions. For example, `top = 0.95`
  retains sets covering at least 95 percent of eligible transactions.
  Selection is performed separately within each value of `group`, or
  across all hyperedges if `group` is not specified. Use `Inf` to retain
  all eligible sets or `1` to retain only the most frequent set.
  Eligibility is determined by `states`, `min_size` and `min_share`
  before selection, but returned shares are calculated relative to all
  transactions. Ties are resolved by set name. For data frames,
  specifying `top`, `group` or `min_share` enables frequency-based
  counting of sets (see "Frequent sets within groups"). If none is
  specified, each distinct value of `hyperedge` defines a separate
  hyperedge. For sequence clustering objects and topic models, the
  default is `8`.

- states:

  For counted sets, the states to retain. All other states are removed
  from each set before counting, and sequences with no remaining states
  are excluded from the counts. The default, `NULL`, retains all states.
  For topic models, specifies the topics to retain.

- threshold:

  Membership threshold. For topic models, a required single number in
  (0, 1\] specifying the minimum topic share at which a topic is
  considered present in a document. For data frames, a positive number
  specifying the minimum summed weight required for a node-hyperedge
  pair to be retained. In this case, `weight` must also be specified. If
  `group`, `top` or `min_share` is specified, sets are counted after
  applying the threshold. For example, applying `threshold = 0.2` to a
  data frame of topic shares by document produces the same sets as
  applying the threshold to the corresponding topic model. Sequence
  clustering objects are refused.

- min_size:

  Minimum number of distinct members required for a set to be eligible
  for selection when counting sets, that is, when `group`, `top` or
  `min_share` is specified or when the input is a topic model. The
  default is `1`. Use `min_size = 2` to retain only sets containing at
  least two members. Shares are still calculated relative to all sets in
  the group.

- group:

  Character. Name of the column used to group transactions when counting
  frequent sets, such as an outcome, cluster or year. The column must be
  constant within each value of `hyperedge`. Each hyperedge identifier
  defines a set of node values, and the most frequent sets are selected
  separately within each group according to `top`. See "Frequent sets
  within groups". For topic models, specifies a column in the fitted
  hypergraph's documents table.

- min_share:

  Minimum support for counted sets, expressed as a single number in (0,
  1\]. Only sets whose share within their group is at least this value
  are eligible for selection. Specifying `min_share` enables
  frequency-based counting, as does `top`. If `top` is not specified,
  all sets meeting the minimum support are retained. The default,
  `NULL`, applies no minimum support requirement.

## Value

An object of class `net_hg`, as returned by
[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md).
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns one row per hyperedge. Use `what = "edge_data"` to retrieve
hyperedge attributes retained from `data` (see Details). For counted
sets, use `what = "sets"` to retrieve set frequencies and
`what = "state_counts"` to retrieve state frequencies.

## Details

The bipartite representation preserves group memberships without
projecting them onto a pairwise network. For example, a group containing
nodes A, B and C is represented by a single hyperedge of size three,
rather than by three pairwise edges AB, AC and BC. This preserves
information about the original groups when group interactions are the
primary unit of analysis.

Whereas
[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
constructs hyperedges from the clique structure of a network,
`hypergraph_membership()` constructs hyperedges directly from observed
memberships. The appropriate constructor depends on the available data:

- `hypergraph_membership()`: group memberships are observed directly, as
  in sessions, transactions or co-authorships.

- [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md):
  only pairwise interactions are observed, and triadic structure must be
  inferred from triangles in the network.

Rows containing `NA` in the node, hyperedge or weight column, or in the
`group` column when counting sets, are discarded with a
`hypergraphs_dropped_rows` warning reporting the number of discarded
rows. If no rows remain, a `hypergraphs_bad_input` error is raised.

Arguments that do not apply to the supplied input raise a
`hypergraphs_bad_input` error rather than being silently ignored. These
include `weight`, `nodes` and `sparse` when counting sets, and column
specification, weight and storage arguments when the input is a topic
model or a sequence clustering object.

`group_hypergraph()` is another name for `hypergraph_membership()`: the
same function, with the same arguments and result.

## Note

The dense and sparse implementations are tested for exact equality. The
sparse implementation is also tested using the full GFCC reproduction
from the Legal Hypergraphs Zenodo archive, containing 3,618 nodes,
46,165 hyperedges and 77,187 nonzero incidences.

A dense incidence matrix with more than `.Machine$integer.max` entries
exceeds the range supported by the flat cell index. In practice, memory
would be exhausted well before reaching this limit. Rather than
attempting to allocate such a matrix, the constructor raises a
`hypergraphs_dense_too_large` error. Use `sparse = TRUE` for data sets
of this size.

## Frequent sets within groups

If `group`, `top` or `min_share` is specified, the rows of a data frame
are interpreted as transaction membership records. Each distinct value
of `hyperedge`, such as a trial, session or basket, defines one
transaction consisting of its distinct node values.

Identical sets are counted separately within each value of `group`,
which must be constant within a transaction. The most frequent sets,
selected according to `top`, become hyperedges. Sets are counted by
exact membership, as described in "Clustered sequences".

Use `hg_get(hg, what = "sets")` to retrieve the selected sets, including
their frequencies (`count`) and proportions (`share`) within each group.
If `group` is not specified, all transactions are counted together in a
single group named after the `hyperedge` column, for example,
`"All sessions"`.

To plot the sets belonging to a particular group, specify that group
using the `group` argument of
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). Node sizes
represent the number of sets containing each node. Use `states` to
restrict the node values included in each set and `min_size` to exclude
sets below a specified size.

## Topic combinations

For a mixed-membership topic model fitted by
[`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md),
each document is represented by the set of topics whose shares in that
document are at least `threshold`. For example, a document in which the
topics love, hate and romance all meet the threshold is represented by a
set containing those three topics.

Each document is treated as one transaction, and identical topic sets
are counted as described in "Clustered sequences". The selected sets
become hyperedges, with topics as nodes. Use `top = Inf` to retain all
eligible sets and `min_size = 2` to retain only combinations of two or
more topics.

The `group` argument can specify a column in the fitted hypergraph's
documents table, such as publication year or author. Sets are then
counted separately within each value of that column. The default,
`group = NULL`, counts sets across all documents. Documents in which no
topic meets the threshold are excluded from the counts.

Use `hg_get(hg, what = "sets")` to retrieve the selected topic sets. The
`count` column gives the number of documents containing exactly that
set, and `share` gives its proportion of the group's documents.

## Clustered sequences

For sequence clustering objects, each sequence is reduced to its set of
distinct states, disregarding their order and repetition and ignoring
`NA` values and empty cells. Each sequence is treated as one
transaction. Within each group, sets are ranked by the number of
sequences containing exactly the same set of states, and the `top` most
frequent eligible sets become hyperedges. Counts therefore represent
exact matches rather than occurrences as subsets of larger sets.

Ties in frequency are resolved by set name, formed by sorting the states
and joining them with `" + "`. For `net_mmm` and `net_clustering`
objects, groups are named `"Cluster 1"`, `"Cluster 2"`, and so on. For
`netobject_group` objects, the group names are taken from the list
names, preserving any user-defined names.

Numeric model states are treated as literal values. Integer-coded states
are decoded only if their encoding is specified by a `labels` or
`alphabet` attribute. Clustering objects are interpreted directly from
their structure, without requiring the package used to fit them.

Hyperedges are named `"<group>: <set>"` and have the attributes `group`,
`set` and `count`, where `count` is the number of sequences containing
exactly that set.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) uses these
counts for hyperedge colours and titles, with `"sequences"` as their
unit. Use `plot(hg, group = "Cluster 1")` to display the sets of a
particular group, with node sizes representing the number of sequences
in that group containing each state.

Use `hg_get(hg, what = "sets")` to retrieve a table with one row per
hyperedge, containing its group, set, size, count and share of the
group's sequences. Use `hg_get(hg, what = "state_counts")` to retrieve a
table with one row per group and state.

Malformed clustering objects, including objects without a `$data`
component, objects with assignments that do not match the data and
groups of unnamed networks, raise a `hypergraphs_bad_input` error.

All remaining columns of a membership data frame that are constant
within each hyperedge are retained as hyperedge attributes. Examples
include the date of a session or the department of a team. These
attributes are stored in the `edge_data` table, with one row per
hyperedge, and can be used by the `where` argument of
[`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
and the `edge_source` argument of
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).
Columns that vary within a hyperedge describe individual memberships
rather than hyperedges and are not retained.

## See also

[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
for constructing hypergraphs from network cliques;
[`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
for constructing hypergraphs from the same types of input with temporal
information.

## Examples

``` r
df <- data.frame(
  person = c("Alice", "Bob", "Carol", "Alice", "Bob",
             "Dave", "Carol", "Dave", "Eve"),
  session = c("S1", "S1", "S1", "S2", "S2",
              "S3", "S3", "S3", "S3")
)
hg <- hypergraph_membership(df, node = "person", hyperedge = "session")
print(hg)
#> Hypergraph: 5 nodes, 3 hyperedges (sizes 2: 1, 3: 2)
#> Source: group membership (node = person, hyperedge = session)
#>  hyperedge size           members
#>         S1    3 Alice, Bob, Carol
#>         S2    2        Alice, Bob
#>         S3    3  Carol, Dave, Eve
summary(hg)
#> Hypergraph summary
#>   Nodes:         5
#>   Hyperedges:    3
#>   Distinct sets: 3
#>   Mean size:     2.67
#>   Max size:      3

contacts <- data.frame(from = c("a", "b"), to = c("b", "c"))
hypergraph_membership(contacts, from = "from", to = "to")
#> Hypergraph: 3 nodes, 2 hyperedges (sizes 2: 2)
#> Source: group membership (node = actor, hyperedge = edge)
#>  hyperedge size members
#>         e1    2    a, b
#>         e2    2    b, c

# a clustering of sequences, shaped as a mixture Markov fit (net_mmm)
fit <- structure(list(
  data = data.frame(V1 = c("a", "a", "b", "a", "c"),
                    V2 = c("b", "b", "c", "c", "a"),
                    V3 = c("a", NA, "a", "b", "b")),
  assignments = c(1L, 1L, 2L, 1L, 2L), k = 2L
), class = "net_mmm")
sets <- hypergraph_membership(fit, top = 3)
hg_get(sets, what = "sets")
#>       group            hyperedge       set size count     share
#> 1 Cluster 1     Cluster 1: a + b     a + b    2     2 0.6666667
#> 2 Cluster 1 Cluster 1: a + b + c a + b + c    3     1 0.3333333
#> 3 Cluster 2 Cluster 2: a + b + c a + b + c    3     2 1.0000000
plot(sets, group = "Cluster 1")

```
