# Planted communities of the simulated ring sequences

The true community memberships of all nodes with an unambiguous
community assignment in a second-order network constructed from
[ring_sequences](https://pak.dynasite.org/hypergraphs/reference/ring_sequences.md).

## Usage

``` r
ring_communities
```

## Format

A data frame with 56 rows (one per node) and 2 columns:

- node:

  Character. A node label as
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
  writes it.

- community:

  Integer. The planted group, 1 to 4.

## Source

Built with
[ring_sequences](https://pak.dynasite.org/hypergraphs/reference/ring_sequences.md)
by `data-raw/ring_sequences.R`.

## Details

A second-order node of the form `"u -> v"` belongs to the community
containing both actions `u` and `v`. A first-order node representing an
action unique to one community, such as `"p1_1"`, belongs to that
community. First-order nodes representing shared actions, such as
`"s1"`, do not have a unique community membership and are therefore
excluded.

## Examples

``` r
head(ring_communities)
#>           node community
#> 1         p1_1         1
#> 2 p1_1 -> p1_2         1
#> 3   p1_1 -> s1         1
#> 4   p1_1 -> s2         1
#> 5         p1_2         1
#> 6 p1_2 -> p1_1         1
table(ring_communities$community)
#> 
#>  1  2  3  4 
#> 14 14 14 14 
```
