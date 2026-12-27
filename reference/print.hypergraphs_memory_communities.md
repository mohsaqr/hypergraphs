# Print a memory-network community result

Print a memory-network community result

## Usage

``` r
# S3 method for class 'hypergraphs_memory_communities'
print(x, n = 10L, ...)
```

## Arguments

- x:

  A `hypergraphs_memory_communities` object.

- n:

  Number of rows of the default table to print. Defaults to `10`.

- ...:

  Ignored.

## Value

The object `x`, invisibly.

## Examples

``` r
# sequences simulated with four planted communities
ring_hon <- hon(ring_sequences, max_order = 2L)
comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
print(comm, n = 6)
#> Memory-network communities (map equation)
#>   Memory nodes: 36 | states: 12 | communities: 8
#>   (4 communities hold only nodes with zero flow, reached by teleportation alone)
#>   States in more than one community: 4
#>   Codelength memory:      2.2676 bits (one module 3.5052)
#>   Codelength first-order: 3.4960 bits (one module 3.4960; communities: 1)
#>   Runs: 2 (teleportation 0.15, seed 1)
#>        node state community       flow
#>        p1_1  p1_1         1 0.06489573
#>  p1_1 -> s1    s1         1 0.01883070
#>  p1_1 -> s2    s2         1 0.01996508
#>        p1_2  p1_2         1 0.06725765
#>  p1_2 -> s1    s1         1 0.02150731
#>  p1_2 -> s2    s2         1 0.02036936
#> ... 30 more rows
```
