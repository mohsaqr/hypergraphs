# Simulated sequences with planted memory-dependent communities

Simulated random walks from a process with four overlapping communities
whose structure can only be distinguished by accounting for memory. The
four communities are arranged in a ring. Each community contains four
actions and shares one action with each of its two neighboring
communities. The shared actions are `s1`, ..., `s4`. The remaining two
actions in community \\k\\, denoted by `p<k>_1` and `p<k>_2`, are unique
to that community.

## Usage

``` r
ring_sequences
```

## Format

A list of 200 character vectors, one walk each, 40 actions long, over
the 12 actions `s1`-`s4` and `p1_1`-`p4_2`.

## Source

Simulated with seed 1 by `data-raw/ring_sequences.R`.

## Details

Each walk starts in a randomly selected community at a randomly selected
action within that community. At each step, the walk moves to another
randomly selected action in the current community. When the walk reaches
a shared action, it switches to the neighboring community with
probability 0.05.

A first-order network represents both communities of a shared action
equally and cannot distinguish between them. A second-order state, such
as `"p1_1 -> s2"`, retains information about the preceding action and
therefore identifies the community from which the walk arrived. The
planted community memberships are provided in
[ring_communities](https://pak.dynasite.org/hypergraphs/reference/ring_communities.md).

## See also

[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
for recovering the four planted communities from the simulated
sequences.

## Examples

``` r
length(ring_sequences)
#> [1] 200
ring_hon <- hon(ring_sequences, max_order = 2L)
ring_hon
#> Higher-order network: 12 states, 36 nodes, 189 rules
#>   (highest order 2, min_freq 1, 200 sequences)
#>                path       from   to count probability from_order to_order
#>          p1_1 -> s1       p1_1   s1   166 0.317399618          1        2
#>          p1_1 -> s2       p1_1   s2   176 0.336520076          1        2
#>        p1_1 -> p1_2       p1_1 p1_2   181 0.346080306          1        1
#>  p1_1 -> s1 -> p1_1 p1_1 -> s1 p1_1    51 0.310975610          2        1
#>  p1_1 -> s1 -> p1_2 p1_1 -> s1 p1_2    56 0.341463415          2        1
#>  p1_1 -> s1 -> p4_1 p1_1 -> s1 p4_1     2 0.012195122          2        1
#>  p1_1 -> s1 -> p4_2 p1_1 -> s1 p4_2     1 0.006097561          2        1
#>    p1_1 -> s1 -> s2 p1_1 -> s1   s2    49 0.298780488          2        2
#>    p1_1 -> s1 -> s4 p1_1 -> s1   s4     5 0.030487805          2        2
#>  p1_1 -> s2 -> p1_1 p1_1 -> s2 p1_1    59 0.341040462          2        1
#> ... 179 more rows
```
