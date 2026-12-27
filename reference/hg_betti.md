# Betti numbers of a simplicial complex

Computes the Betti numbers of a simplicial complex as the ranks of its
homology groups with rational coefficients. The zeroth Betti number
\\\beta_0\\ counts connected components, the first \\\beta_1\\ counts
independent loops, and the second \\\beta_2\\ counts independent voids.

## Usage

``` r
hg_betti(sc)
```

## Arguments

- sc:

  A `simplicial_complex` object returned by
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md).

## Value

A named integer vector of Betti numbers, with elements named `b0`, `b1`,
and so on.

## Details

Unlike
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md),
this function uses rational rather than Z/2 coefficients. The resulting
Betti numbers agree for most complexes but differ in the presence of
torsion. For example, for the six-vertex triangulation of the real
projective plane (RP2), `hg_betti()` returns `(1, 0, 0)`, whereas the
final Betti numbers obtained from
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
are `(1, 1, 1)`. Use
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)
to obtain Betti numbers over Z/2.

## See also

[`hg_euler()`](https://pak.dynasite.org/hypergraphs/reference/hg_euler.md),
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
hg_betti(simplicial(adj))
#> b0 b1 b2 
#>  1  0  0 
```
