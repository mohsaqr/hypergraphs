# Print the pairwise network of a hypergraph

Prints the number of nodes and edges, the range of the weights and the
strongest edges of a network returned by
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

## Usage

``` r
# S3 method for class 'net_hg_pairwise'
print(x, n = 10L, ...)
```

## Arguments

- x:

  A `net_hg_pairwise` from
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- n:

  The number of strongest edges shown. Default `10`.

- ...:

  Unused.

## Value

`x`, invisibly.

## Examples

``` r
meetings <- data.frame(
  person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
  meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
meeting_network <- pairwise_network(hypergraph(meetings, node = "person",
                                         hyperedge = "meeting"))
meeting_network
#> Pairwise network of a hypergraph: 5 nodes, 4 edges (undirected)
#> Weights: 1 to 2
#> Strongest edges (4 of 4):
#>   from    to weight
#>  Alice   Bob      2
#>  Alice Carol      1
#>    Bob Carol      1
#>   Dave   Eve      1
#> hg_get() lists every edge; hg_get(what = "nodes") the nodes.
```
