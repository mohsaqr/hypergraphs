# Memory-network communities with the map equation

Identifies communities (modules) in a higher-order network by minimizing
the map equation for memory networks.

The method assigns higher-order state nodes to modules while encoding
flow in terms of physical nodes. For example, the state node `"a -> b"`
represents the physical node `b` reached from `a`. State nodes
representing the same physical node share a codeword if they belong to
the same module.

Unlike ordinary first-order Infomap applied to the state-node network,
this approach distinguishes between state nodes and physical nodes when
encoding flow. A physical node may belong to several modules if its
state nodes are assigned to different modules. The resulting communities
of physical nodes may therefore overlap.

A community search is also performed on a first-order network
constructed by projecting the memory network's link flow onto its
physical nodes. Comparing the resulting codelengths indicates whether a
memory-network description provides a more compact representation of
flow than a first-order description.

## Usage

``` r
# S3 method for class 'net_hon'
hg_communities(
  x,
  partition = NULL,
  trials = 10L,
  teleportation = 0.15,
  seed = NULL,
  ...
)
```

## Arguments

- x:

  A `net_hon` object returned by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md).

- partition:

  `NULL` (the default) to search for a partition, or an existing
  partition of state nodes to evaluate without searching. Supply either
  a named vector of community assignments, with state-node labels as
  names (as returned by `hg_get(hon, what = "nodes")`), or a
  `data.frame` with columns `node` and `community`.

- trials:

  Number of independent community search trials. Defaults to `10`. If
  `partition` is supplied, this argument applies only to the first-order
  community search.

- teleportation:

  Numeric teleportation probability \\\tau \in \[0, 1)\\. Defaults to
  `0.15`, the default used by Infomap.

- seed:

  A whole number that seeds the random ordering of nodes during the
  search, or `NULL` (the default) to draw that number from the current
  random number stream, so that a session seeded with
  [`set.seed()`](https://rdrr.io/r/base/Random.html) gives the same
  communities each time. With a seed supplied, the caller's random
  number stream is restored on exit. With `NULL` it moves on by one
  draw. The seed that was used is printed with the result.

- ...:

  Must be empty. Supplying an argument specific to the hypergraph method
  raises a `hypergraphs_bad_input` error.

## Value

A `hypergraphs_memory_communities` object. Its components can be
extracted with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
using the following values of `what`:

- `"states"`:

  State-node assignments, with one row per state node.

- `"physical"`:

  Physical-node assignments, with one row per physical node and module
  combination.

- `"modules"`:

  Module-level results.

- `"trials"`:

  Results of the community search trials.

- `"first_order"`:

  Results for the projected first-order network.

- `"codelength"`:

  Codelength results.

See
[`hg_get.hypergraphs_memory_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hypergraphs_memory_communities.md)
for details.

## Details

**Flow.** State-node visit rates are obtained from the stationary
distribution of a random walk on the higher-order network, with
transition probabilities \\P\_{\alpha\beta} =
w\_{\alpha\beta}/w\_\alpha\\, where \\w\_{\alpha\beta}\\ is the weight
of the directed link from state node \\\alpha\\ to state node \\\beta\\,
and \\w\_\alpha\\ is the total outgoing link weight of state node
\\\alpha\\.

With probability `teleportation` (\\\tau\\), or whenever the walker
reaches a state node with no outgoing links, the walker restarts at the
source of a link selected with probability proportional to its weight
(teleportation to links).

Teleportation is unrecorded: only transitions along network links
contribute to the encoded flow. The link flows \\f\_{\alpha\beta} =
\pi\_\alpha P\_{\alpha\beta}\\ are normalized to sum to one, and each
state node's flow is given by the sum of its incoming link flows.

This is the directed flow model used by Infomap. The resulting node
flows and codelengths match those of the Python `infomap` package,
version 2.15.1. Setting `teleportation = 0` uses the stationary
distribution without teleportation and requires an irreducible Markov
chain.

**Codelength.** Let \\q^{in}\_m\\ and \\q^{out}\_m\\ denote the rates of
flow entering and leaving module \\m\\, respectively. The flow
associated with physical node \\i\\ within module \\m\\ is \\\pi\_{i
\cap m} = \sum\_{\beta_i \in m} \pi\_{\beta_i}\\, obtained by summing
the flows of its state nodes assigned to that module.

The map equation gives the codelength of a partition \\M\\ as \$\$L(M) =
q^{in} H(Q) + \sum_m p_m H(P_m),\$\$ where \\q^{in} = \sum_m q^{in}\_m\\
is the total module entry rate and \\H(Q)\\ is the entropy of the
normalized module entry rates \\q^{in}\_m / q^{in}\\.

For each module, \\p_m = q^{out}\_m + \sum_i \pi\_{i \cap m}\\ is the
rate of use of its codebook, and \\H(P_m)\\ is the entropy of the exit
and physical-node flows \\\\q^{out}\_m, \pi\_{i \cap m}\\\\, normalized
by \\p_m\\. The codelength of a partition containing a single module is
the entropy of the physical-node flow distribution.

**Search.** Initially, each state node is assigned to its own module.
State nodes are then visited sequentially in random order and moved to
the neighboring module or a new module that yields the greatest decrease
in codelength.

Modules are subsequently aggregated into nodes, and the procedure is
repeated until the codelength no longer decreases. This multilevel
search uses the node aggregation strategy of the Louvain algorithm.

The partition is fine-tuned by restarting the aggregation procedure from
individual state nodes while retaining their current module assignments.
Coarse-tuning is not implemented.

The search is repeated for `trials` independent runs using a single
seeded random-number stream. The partition with the shortest codelength
is retained. The results of all trials, including their agreement with
the retained partition as measured by the adjusted Rand index, can be
obtained with `hg_get(x, what = "trials")`.

**First-order comparison.** The memory network's link flows are
aggregated by physical node to construct a weighted first-order network:
\$\$w\_{ij} = \sum\_{\alpha_i, \beta_j} f\_{\alpha\beta}.\$\$ Here, the
sum is over state nodes representing physical nodes \\i\\ and \\j\\,
respectively. The resulting network is analyzed using the same flow
model and number of search trials as the memory network.

## Conditions

A `hypergraphs_bad_input` error is raised if `x` is not a `net_hon`
object, an argument is invalid, or the supplied partition does not cover
every state node.

A `hypergraphs_not_ergodic` error is raised if `teleportation = 0` and
the random walk has no unique stationary flow.

## Examples

``` r
seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
             c("c", "h", "d", "c", "h", "d", "c"),
             c("a", "h", "b", "a", "h", "b"),
             c("c", "h", "d", "c", "h", "d"))
hon <- hon(seqs, max_order = 2L)
comm <- hg_communities(hon, trials = 3L, seed = 1)
comm
#> Memory-network communities (map equation)
#>   Memory nodes: 7 | states: 5 | communities: 3
#>   (1 community holds only nodes with zero flow, reached by teleportation alone)
#>   States in more than one community: 1
#>   Codelength memory:      1.6061 bits (one module 2.2589)
#>   Codelength first-order: 2.2525 bits (one module 2.2525; communities: 1)
#>   Runs: 3 (teleportation 0.15, seed 1)
#>    node state community      flow
#>       a     a         1 0.1664584
#>  a -> h     h         1 0.1629182
#>       b     b         1 0.1706234
#>       c     c         2 0.1664584
#>  c -> h     h         2 0.1629182
#>       d     d         2 0.1706234
#>       h     h         3 0.0000000
summary(comm)
#> Memory-network communities (map equation)
#> Tables: states, physical, modules, trials, first_order, codelength
#> 
#> states (7 rows)
#>    node state community      flow
#>       a     a         1 0.1664584
#>  a -> h     h         1 0.1629182
#>       b     b         1 0.1706234
#>       c     c         2 0.1664584
#>  c -> h     h         2 0.1629182
#> 
#> physical (6 rows)
#>  state community      flow share n_communities
#>      a         1 0.1664584   1.0             1
#>      b         1 0.1706234   1.0             1
#>      c         2 0.1664584   1.0             1
#>      d         2 0.1706234   1.0             1
#>      h         1 0.1629182   0.5             2
#> 
#> modules (3 rows)
#>  community n_nodes n_states flow  exit_flow enter_flow
#>          1       3        3  0.5 0.00000000 0.01071429
#>          2       3        3  0.5 0.00000000 0.01071429
#>          3       1        1  0.0 0.02142857 0.00000000
#> 
#> trials (3 rows)
#>  run codelength n_communities ari_to_best  best
#>    1   1.606134             3           1  TRUE
#>    2   1.606134             3           1 FALSE
#>    3   1.606134             3           1 FALSE
#> 
#> first_order (5 rows)
#>  state community      flow
#>      a         1 0.1668403
#>      b         1 0.1669077
#>      c         1 0.1668403
#>      d         1 0.1669077
#>      h         1 0.3325040
#> 
#> codelength (2 rows)
#>        model codelength index_codelength module_codelength one_level_codelength
#>       memory   1.606134       0.02142857          1.584705             2.258869
#>  first_order   2.252456       0.00000000          2.252456             2.252456
#>  savings_bits savings_pct n_communities
#>      0.652735    28.89654             3
#>      0.000000     0.00000             1
hg_get(comm)
#>     node state community      flow
#> 1      a     a         1 0.1664584
#> 2 a -> h     h         1 0.1629182
#> 3      b     b         1 0.1706234
#> 4      c     c         2 0.1664584
#> 5 c -> h     h         2 0.1629182
#> 6      d     d         2 0.1706234
#> 7      h     h         3 0.0000000
hg_get(comm, what = "physical")
#>   state community      flow share n_communities
#> 1     a         1 0.1664584   1.0             1
#> 2     b         1 0.1706234   1.0             1
#> 3     c         2 0.1664584   1.0             1
#> 4     d         2 0.1706234   1.0             1
#> 5     h         1 0.1629182   0.5             2
#> 6     h         2 0.1629182   0.5             2
```
