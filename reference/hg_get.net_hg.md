# Extract tables from a hypergraph

Extract hyperedges, nodes, memberships or other information from a
hypergraph as a data frame. By default, returns one row per hyperedge
with its identifier, size, member states and weight.

## Usage

``` r
# S3 method for class 'net_hg'
hg_get(
  x,
  what = c("edges", "nodes", "memberships", "sets", "state_counts", "edge_data"),
  ...,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `net_hg` object.

- what:

  Character string specifying the table to return: `"edges"` (default)
  for hyperedges, `"nodes"` for nodes, or `"memberships"` for nonzero
  entries of the incidence matrix. Hypergraphs constructed by applying
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  to clustered sequences also provide `"sets"` and `"state_counts"`. Use
  `"edge_data"` to retrieve hyperedge attributes supplied by the
  constructor.

- ...:

  Must be empty. Unknown arguments raise `hypergraphs_bad_input`.

- sort_by:

  Character string specifying the column by which to sort rows in
  decreasing order. Valid values are `"size"`, or `"weight"` and
  `"multiplicity"` where those columns exist, for `"edges"`, `"degree"`
  for `"nodes"`, and `"weight"` for `"memberships"`. The default,
  `NULL`, preserves the construction order. The `"sets"`,
  `"state_counts"` and `"edge_data"` tables have a fixed order, and
  `sort_by` is refused for them.

- top:

  Integer specifying the maximum number of rows to return, or `NULL`
  (default) to return all rows. Applied after filtering and sorting.
  Combine with `sort_by` to retrieve the highest-ranked rows.

## Value

A `data.frame` whose rows and columns depend on `what`:

- `"edges"`: One row per hyperedge, with columns `hyperedge` (character
  identifier), `size` (integer number of distinct members), `members`
  (comma-separated member nodes). Hypergraphs constructed with
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
  also have `weight`, the number of windows with exactly that member
  set. The other constructors give no `weight` column. A snapshot taken
  by
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md)
  with `multiedges = FALSE` also has `multiplicity`, the number of
  hyperedges with that member set that were combined into the row.

- `"nodes"`: One row per node, with columns `node` and `degree` (the
  number of hyperedges containing the node). Also includes `block` for
  hypergraphs with planted blocks constructed with
  [`random_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/random_hypergraph.md)
  using `type = "sbm"`.

- `"memberships"`: One row per nonzero entry of the incidence matrix,
  with columns `node`, `hyperedge` and `weight`. The weight is the
  incidence value: 1 for binary hypergraphs and the summed membership
  weight for weighted hypergraphs. Rows are in hyperedge order unless
  sorted by weight.

- `"sets"`: One row per hyperedge, with columns `group`, `hyperedge`,
  `set` (member states joined by `" + "`), `size`, `count` (the number
  of sequences in the group with exactly that set of states) and `share`
  (the count divided by the total number of sequences in the group).
  Rows are ordered by group and decreasing count within each group.

- `"state_counts"`: One row per combination of group and state, with
  columns `group`, `node`, `count` (the number of sequences in the group
  containing the state) and `share` (the proportion of sequences in the
  group containing the state).

- `"edge_data"`: One row per hyperedge, with column `edge` and
  additional columns containing hyperedge attributes. Raises
  `hypergraphs_bad_input` if the hypergraph has no attribute table.

## Examples

``` r
hg <- hypergraph_window(list(s1 = c("a", "b", "a", "c")), window = 2L)
hg_get(hg)
#>   hyperedge size members weight
#> 1        h1    2    a, b      2
#> 2        h2    2    a, c      1
hg_get(hg, sort_by = "weight")
#>   hyperedge size members weight
#> 1        h1    2    a, b      2
#> 2        h2    2    a, c      1
hg_get(hg, sort_by = "weight", top = 3)
#>   hyperedge size members weight
#> 1        h1    2    a, b      2
#> 2        h2    2    a, c      1
hg_get(hg, what = "nodes", sort_by = "degree")
#>   node degree
#> 1    a      2
#> 2    b      1
#> 3    c      1
hg_get(hg, what = "memberships")
#>   node hyperedge weight
#> 1    a        h1      2
#> 2    b        h1      2
#> 3    a        h2      1
#> 4    c        h2      1
```
