# Minimum description length backbone of a hypergraph

Extracts a subset of hyperedges that provides a compact description of a
hypergraph. The resulting hypergraph is called its backbone. A hyperedge
is omitted from the backbone when it can be described using fewer bits
relative to a retained hyperedge than on its own.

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

  Hyperedge weights. `NULL` (default) computes an unweighted backbone.
  `"count"` weights each distinct hyperedge by the number of hyperedges
  in `hg` with identical membership, or by its window count if `hg` was
  created by
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md).
  Alternatively, a numeric vector supplies one positive integer per
  hyperedge, in the order of the hyperedges in `hg`. Each weight must
  not exceed the largest representable integer. Weights of hyperedges
  with identical membership are summed.

- prior:

  Prior distribution of the weights: `"geometric"` (default) or
  `"poisson"`. The geometric distribution has a heavier tail and assigns
  a lower description cost to a small number of very large weights. Used
  only when `edge_weights` is supplied.

- gamma:

  Ratio of the child prior mean minus 1 to the parent prior mean
  minus 1. A single number greater than 0 and no greater than 1 (default
  `0.5`). Smaller values favor retaining heavily weighted hyperedges in
  the backbone. Used only when `edge_weights` is supplied.

- drop_isolated:

  Logical. If `TRUE` (default), nodes that do not belong to any backbone
  hyperedge are removed. If `FALSE`, all nodes of `hg` are retained.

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

A hypergraph of class `net_hg_backbone`, containing one hyperedge for
each distinct parent. Each retained hyperedge is the first hyperedge in
`hg` with that membership, with its membership weights unchanged. Its
multiplicity is the number of hyperedges in `hg` with identical
membership. The returned object retains the classes of `hg` and can be
accessed and analyzed in the same way. Two additional tables are
available through
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

`hg_get(x, what = "summary")` returns a one-row table with the following
columns:

- `n_hyperedges`:

  Number of distinct hyperedges in `hg`.

- `n_backbone`:

  Number of hyperedges in the backbone.

- `length`:

  Total description length using the backbone, in bits.

- `baseline`:

  Total description length when each hyperedge is described
  individually, in bits.

- `compression`:

  Ratio of `length` to `baseline`, between 0 and 1. A value of 1
  indicates that no hyperedge was described relative to another. Lower
  values indicate greater redundancy among hyperedges.

`hg_get(x, what = "roles")` returns one row per distinct hyperedge in
`hg`, with the following columns:

- `hyperedge`:

  Hyperedge name.

- `size`:

  Number of nodes in the hyperedge.

- `weight`:

  Hyperedge weight, or 1 when `edge_weights` is `NULL`.

- `role`:

  `"parent"` for a retained hyperedge or `"child"` for an omitted
  hyperedge.

- `parent`:

  Name of the parent relative to which a child is described; `NA` for
  parents.

- `overlap`:

  Number of nodes shared by a child and its parent; `NA` for parents.

- `bits`:

  Description length of the hyperedge in bits. The sum of this column
  equals `length`.

- `saved`:

  Reduction in description length, in bits, obtained by describing a
  child relative to its parent rather than individually; 0 for parents.

For [`print()`](https://rdrr.io/r/base/print.html), `x`, invisibly.

For [`summary()`](https://rdrr.io/r/base/summary.html), the table of the
nodes of the backbone and their degrees, invisibly, as for any
hypergraph. The line on the backbone is printed above the summary of the
hypergraph.

## Details

The description consists of two parts. Hyperedges retained in the
backbone (parents) are described individually. Describing a parent of
size \\\|p\|\\ among \\N\\ nodes requires \$\$H(p) = \log_2 L + \log_2
{N \choose \|p\|}\$\$ bits, where \\L\\ is the number of distinct
hyperedge sizes. Each remaining hyperedge (child) is described relative
to a single parent with which it shares at least one node. Describing a
child of size \\\|c\|\\ that shares \\o\\ nodes with its parent requires
\$\$H(c \mid p) = \log_2 L + \log_2 \min(\|p\|, \|c\|) + \log_2 {\|p\|
\choose o} + \log_2 {N - \|p\| \choose \|c\| - o}\$\$ bits.

The objective is to minimize the total description length across all
hyperedges. A hyperedge can be assigned as a child only if doing so
reduces the description length, that is, if \\H(c) - H(c \mid p) \> 0\\.
Savings are generally large when a child shares nearly all its nodes
with a relatively small parent. When a parent contains a large
proportion of all nodes, the savings may be small or negative, even if
the child is entirely contained within it. This is because membership in
a large parent provides relatively little information about the child's
members. No threshold or significance level is required.

Description lengths are computed using distinct hyperedges. Hyperedges
with identical membership are treated as a single hyperedge, and empty
hyperedges are excluded. Here, \\N\\ is the number of nodes belonging to
at least one hyperedge.

Because exhaustive search is impractical for large hypergraphs, a greedy
algorithm is used. Pairs of overlapping hyperedges are considered in
decreasing order of savings, subject to the constraints that each child
has only one parent and no parent is also a child. Savings that agree to
five decimal places when expressed in nats are treated as ties. Ties are
resolved by hyperedge sizes and then by node names, making the result
independent of the ordering of hyperedges and nodes in `hg`.

The greedy algorithm produces a compact description but does not
guarantee a global minimum. In small random hypergraphs for which
exhaustive search was feasible, the resulting description lengths were
less than 2 percent above the minimum on average and up to 11 percent
above it in individual cases. In the unweighted case, the algorithm
found the minimum in approximately two thirds of the cases. A
compression ratio of 1 therefore indicates that the algorithm found no
reduction in description length.

The backbone summarizes the overlap structure of a hypergraph.
Classification as a child indicates redundancy in this description only.
A child may still represent a distinct event, such as a second meeting
of the same group. The method does not test whether hyperedges occur
more frequently than expected by chance.

## Weights

When `edge_weights` is supplied, frequently occurring hyperedges are
more likely to be retained in the backbone. Hyperedge weights are
encoded using role-specific prior distributions, with a higher mean for
parents than for children. `gamma` specifies the ratio of the child
prior mean minus 1 to the parent prior mean minus 1. Smaller values
increase the cost of describing a heavily weighted hyperedge as a child.
At `gamma = 1`, the two priors are identical, so encoding a weight costs
the same for either role and the savings are identical to those of the
unweighted description. The mean weight across both roles equals the
mean hyperedge weight.

Weights must be positive integers. A weight of 1 adds no bits for either
role. Weights of hyperedges with identical membership are summed. If
every distinct hyperedge has a weight of 1 after aggregation, the result
is identical to the unweighted backbone.

The search algorithm differs when any weight exceeds 1. The savings
depend on which hyperedge in a pair is assigned as the child, and
accepting a pair of hyperedges whose roles have not yet been assigned
fixes both roles. A hyperedge that yields no savings as a parent of any
overlapping hyperedge is retained in the backbone. Consequently, the
weighted backbone at `gamma = 1` may differ from the unweighted
backbone.

## Conditions

An error of class `hypergraphs_bad_input` is raised if:

- `hg` is not a `net_hg` object or contains no nonempty hyperedges.

- `edge_weights` is neither `NULL`, `"count"`, nor a vector containing
  one positive integer per hyperedge.

- An individual weight or the sum of weights for hyperedges with
  identical membership exceeds the largest representable integer.

- `prior` is neither `"geometric"` nor `"poisson"`.

- `gamma` is not a single number in the interval \\(0, 1\]\\.

- An argument supplied to
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  does not apply to the requested table.

A warning of class `hypergraphs_undefined_statistic` is issued and
`compression` is set to `NA` when the baseline description length is
zero. This occurs when the only distinct hyperedge contains every node.

## See also

[`hg_subset()`](https://pak.dynasite.org/hypergraphs/reference/hg_subset.md)
for selecting hyperedges by name, size or attribute;
[`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
for testing overlap against a null model; and
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
for measures of hyperedge size and overlap.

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
