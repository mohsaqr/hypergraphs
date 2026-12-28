# Backbone of a hypergraph by minimum description length

Finds a set of hyperedges from which the other hyperedges of a
hypergraph can be described in few bits and returns it as a hypergraph,
the backbone. A hyperedge that shares most of its nodes with a hyperedge
of the backbone is left out when it takes fewer bits to describe it from
that hyperedge than to describe it on its own.

## Usage

``` r
hg_backbone(
  hg,
  edge_weights = NULL,
  prior = c("geometric", "poisson"),
  gamma = 0.5,
  drop_isolated = TRUE
)

# S3 method for class 'net_hg_backbone'
hg_get(x, what = NULL, ..., role = NULL, sort_by = NULL, top = NULL)

# S3 method for class 'net_hg_backbone'
print(x, n = 10L, ...)

# S3 method for class 'net_hg_backbone'
summary(object, ...)
```

## Arguments

- hg:

  A `net_hg` hypergraph, such as one created by
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md).

- edge_weights:

  The weights of the hyperedges. `NULL` (default) gives the unweighted
  backbone. `"count"` weights each distinct hyperedge by the number of
  hyperedges in `hg` with its members, or by its window count in a
  hypergraph created by
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md).
  A numeric vector gives one whole number of at least 1, and at most the
  largest integer, per hyperedge, in the order of the hyperedges of
  `hg`; the weights of hyperedges with the same members are added.

- prior:

  The distribution of the weights, `"geometric"` (default) or
  `"poisson"`. The geometric prior has the heavier tail, so it charges
  less for a few very large weights. Used only with `edge_weights`.

- gamma:

  The ratio of the prior mean weight of a child to that of a parent,
  each less 1: one number above 0 and at most 1 (default `0.5`). Smaller
  values keep more of the heavy hyperedges in the backbone. Used only
  with `edge_weights`.

- drop_isolated:

  If `TRUE` (default), a node that belongs to no hyperedge of the
  backbone is removed from it. If `FALSE`, the backbone keeps every node
  of `hg`.

- x:

  A `net_hg_backbone` object.

- what:

  The table to read. `"roles"` and `"summary"` are the tables of the
  backbone described under Value. Any other value, and `NULL`, reads the
  backbone as the hypergraph it is; see
  [`hg_get.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hg.md).

- ...:

  For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  further arguments of the hypergraph tables. Must be empty for
  `"roles"` and `"summary"`. Ignored by
  [`print()`](https://rdrr.io/r/base/print.html).

- role:

  For `what = "roles"`, keep the rows with this role, `"parent"` or
  `"child"`. `NULL` (default) keeps all rows.

- sort_by:

  For `what = "roles"`, order the rows from the largest value of this
  column down: `"saved"`, `"bits"`, `"size"`, `"weight"` or `"overlap"`.
  `NULL` (default) keeps the order of the hyperedges.

- top:

  For `what = "roles"`, keep the first `top` rows after filtering and
  ordering. `NULL` (default) keeps all rows.

- n:

  The number of hyperedges to print.

- object:

  A `net_hg_backbone` object.

## Value

A hypergraph of class `net_hg_backbone`: the backbone, a sub-hypergraph
of `hg` with one hyperedge for each distinct parent. That hyperedge is
the first hyperedge of `hg` with those members, with its membership
weights unchanged, and its multiplicity is the number of hyperedges of
`hg` with those members. The backbone keeps the classes of `hg` and is
read and analyzed as `hg` is. Two further tables are read with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

`hg_get(x, what = "summary")` has one row with the columns

- `n_hyperedges`:

  The number of distinct hyperedges of `hg`.

- `n_backbone`:

  The number of hyperedges in the backbone.

- `length`:

  The description length with the backbone, in bits.

- `baseline`:

  The description length when every hyperedge is described on its own,
  in bits.

- `compression`:

  `length / baseline`, between 0 and 1. A value of 1 means that no
  hyperedge was described from another; lower values mean more
  redundancy among the hyperedges.

`hg_get(x, what = "roles")` has one row per distinct hyperedge of `hg`
with the columns

- `hyperedge`:

  The name of the hyperedge.

- `size`:

  Its number of nodes.

- `weight`:

  Its weight, 1 without `edge_weights`.

- `role`:

  `"parent"` for a hyperedge of the backbone, `"child"` otherwise.

- `parent`:

  For a child, the hyperedge it is described from; `NA` for a parent.

- `overlap`:

  For a child, the number of nodes it shares with its parent; `NA` for a
  parent.

- `bits`:

  The bits the hyperedge takes in the description. The column sums to
  `length`.

- `saved`:

  The bits saved by describing a child from its parent in place of
  describing it on its own; 0 for a parent.

For [`print()`](https://rdrr.io/r/base/print.html), `x`, invisibly.

For [`summary()`](https://rdrr.io/r/base/summary.html), the table of the
nodes of the backbone and their degrees, invisibly, as for any
hypergraph. The line on the backbone is printed above the summary of the
hypergraph.

## Details

The hypergraph is described in two parts. The hyperedges of the
backbone, the parents, are described one by one: a parent of size
\\\|p\|\\ among \\N\\ nodes takes \$\$H(p) = \log_2 L + \log_2 {N
\choose \|p\|}\$\$ bits, where \\L\\ is the number of distinct hyperedge
sizes. Every other hyperedge, a child, is described from one parent that
shares at least one node with it. A child of size \\\|c\|\\ that shares
\\o\\ nodes with its parent takes \$\$H(c \mid p) = \log_2 L + \log_2
\min(\|p\|, \|c\|) + \log_2 {\|p\| \choose o} + \log_2 {N - \|p\|
\choose \|c\| - o}\$\$ bits. The description length of a backbone is the
sum over all hyperedges, and the backbone is chosen to make it small. A
hyperedge is a child only when that saves bits, that is, when \\H(c) -
H(c \mid p)\\ is positive. The saving is large for a child that lies
almost entirely inside a parent with few nodes. It is small, and can be
negative, when the parent holds a large share of the nodes, even for a
child nested in it, because little is learned from knowing that the
child lies inside such a parent. No threshold or significance level is
set.

The description length is computed on the distinct hyperedges.
Hyperedges with the same members count as one hyperedge, and a hyperedge
without members is left out. \\N\\ is the number of nodes that belong to
at least one hyperedge.

The shortest description cannot be found by trying every subset of a
large hypergraph. The search is greedy. Pairs of overlapping hyperedges
are taken from the largest saving down, and a pair is accepted when each
child keeps one parent and no parent becomes a child. Savings that agree
to five decimals of a nat count as equal. Equal savings are taken by the
sizes of the two hyperedges and then in the order of the node names, so
the result does not depend on the order of the hyperedges or of the
nodes in `hg`.

The description found is short, and it is not guaranteed to be the
shortest. On small random hypergraphs, where every subset can be tried,
it was less than 2 percent longer than the shortest one on average and
up to 11 percent longer in single cases. Without weights it was the
shortest one in about two thirds of the cases. A compression of 1
therefore means that the search found no saving.

A backbone is a summary of the overlap structure. A child is redundant
for this description only: it may still be a separate event, such as a
second meeting of the same group, and the backbone does not test whether
a hyperedge is more frequent than chance.

## Weights

With `edge_weights`, a hyperedge that occurs often is more likely to
stay in the backbone. Each weight is described under a prior that
depends on the role of the hyperedge, with a larger mean for parents
than for children. `gamma` is the ratio of the two means after 1 is
subtracted from each, so a small `gamma` makes it expensive to describe
a heavy hyperedge as a child. At `gamma = 1` the two priors are equal, a
weight takes the same bits in either role, and the savings are those of
the unweighted description. The mean weight over both roles is the mean
weight of the hypergraph.

A weight is a whole number of at least 1. A weight of 1 adds no bits in
either role. The weights of hyperedges with the same members are added,
and if every distinct hyperedge then has weight 1, the result is that of
the unweighted backbone.

The search differs when a weight above 1 is present. The saving then
depends on which hyperedge of a pair is the child, and the first
accepted pair between two undecided hyperedges fixes both roles. A
hyperedge that saves no bits as the parent of any hyperedge it overlaps
is kept in the backbone. For these reasons the backbone at `gamma = 1`
may differ from the unweighted backbone.

## Conditions

An error of class `hypergraphs_bad_input` is raised if `hg` is not a
`net_hg`, if it has no hyperedge with a member, if `edge_weights` is not
`NULL`, `"count"` or one whole number of at least 1 per hyperedge, if a
weight, or the sum of the weights of hyperedges with the same members,
is above the largest integer, if `prior` is not `"geometric"` or
`"poisson"`, if `gamma` is not one number above 0 and at most 1, or if
an argument of
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
does not apply to the requested table.

A warning of class `hypergraphs_undefined_statistic` is given, and
`compression` is `NA`, when the baseline is 0 bits. This occurs when the
only distinct hyperedge holds every node.

## See also

[`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
to keep hyperedges by name, size or attribute,
[`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
to test overlap against a null model, and
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
for the size and overlap of the hyperedges.

## Examples

``` r
# tribunals nested in, or nearly equal to, another tribunal are left out
tribunals <- hypergraph(icsid_tribunals, node = "arbitrator",
                        hyperedge = "case")
backbone <- hg_backbone(tribunals)
backbone
#> Backbone: 137 of 722 hyperedges, compression 0.77 (13,157.0 of 17,154.1 bits)
#> Hypergraph: 206 nodes, 137 hyperedges (sizes 3: 137)
#> Source: group membership (node = arbitrator, hyperedge = case)
#>     hyperedge size
#>    ADHOC/17/1    3
#>  ARB(AF)/05/2    3
#>  ARB(AF)/07/2    3
#>  ARB(AF)/08/1    3
#>  ARB(AF)/09/1    3
#>  ARB(AF)/13/1    3
#>  ARB(AF)/16/5    3
#>  ARB(AF)/18/1    3
#>  ARB(AF)/18/6    3
#>  ARB(AF)/19/3    3
#>                                                                    members
#>    Jean Engelmayer KALICKI, Klaus REICHERT, Laurence BOISSON DE CHAZOURNES
#>                         David D. CARON, Donald M. MCRAE, Michael C. PRYLES
#>                             Donald M. MCRAE, Julian D.M. LEW, Laurent LÉVY
#>             Alejandro M. GARRO, Andreas F. LOWENFELD, Bernardo M. CREMADES
#>                  David A.R. WILLIAMS, Piero BERNARDINI, Pierre-Marie DUPUY
#>                            Bernard HANOTIAU, John R. CROOK, Philippe SANDS
#>     José A. MARTÍNEZ DE HOZ, Luca G. RADICATI DI BROZOLO, Rodrigo OREAMUNO
#>                J. Christopher THOMAS, Laurent LÉVY, Stanimir A. ALEXANDROV
#>  Antolín FERNÁNDEZ ANTUÑA, Horacio A. GRIGERA NAÓN, Juan FERNÁNDEZ-ARMESTO
#>                       Hi-Taek SHIN, Mohamed S. ABDEL WAHAB, Álvaro GALINDO
#>  multiplicity
#>             2
#>             1
#>             1
#>             1
#>             1
#>             1
#>             1
#>             1
#>             1
#>             1
#> ... 127 more rows
hg_get(backbone, what = "summary")
#>   n_hyperedges n_backbone   length baseline compression
#> 1          722        137 13156.96 17154.08   0.7669875

# the hyperedges that were described most cheaply from another
hg_get(backbone, what = "roles", role = "child", sort_by = "saved",
       top = 5)
#>      hyperedge size weight  role    parent overlap     bits   saved
#> 1     ADM/23/1    3      1 child ARB/18/28       2 11.94471 11.8144
#> 2 ARB(AF)/04/3    3      1 child  ARB/04/6       2 11.94471 11.8144
#> 3 ARB(AF)/04/5    3      1 child ARB/12/28       2 11.94471 11.8144
#> 4 ARB(AF)/04/6    3      1 child ARB/12/12       2 11.94471 11.8144
#> 5 ARB(AF)/06/2    3      1 child  ARB/12/2       2 11.94471 11.8144

# weights: a set of members that occurs often is kept
meetings <- data.frame(
  person = c("Ana", "Ben", "Cai", "Ana", "Ben", "Ana", "Ben",
             "Ana", "Ben", "Cai", "Dee", "Dee", "Eli"),
  meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3",
              "m4", "m4", "m5", "m5", "m6", "m6")
)
groups <- hypergraph(meetings, node = "person", hyperedge = "meeting")
plain <- hg_backbone(groups)
weighted <- hg_backbone(groups, edge_weights = "count", gamma = 0.1)
hg_get(plain, what = "roles")
#>   hyperedge size weight   role parent overlap     bits     saved
#> 1        m1    3      1 parent   <NA>      NA 4.321928 0.0000000
#> 2        m2    2      1  child     m1       2 3.584963 0.7369656
#> 3        m5    2      1 parent   <NA>      NA 4.321928 0.0000000
#> 4        m6    2      1 parent   <NA>      NA 4.321928 0.0000000
hg_get(weighted, what = "roles")
#>   hyperedge size weight   role parent overlap     bits saved
#> 1        m1    3      1 parent   <NA>      NA 4.321928     0
#> 2        m2    2      3 parent   <NA>      NA 7.395593     0
#> 3        m5    2      1 parent   <NA>      NA 4.321928     0
#> 4        m6    2      1 parent   <NA>      NA 4.321928     0
```
