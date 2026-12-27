# Extract tables from a memory-network community result

Extract tables from a memory-network community result

## Usage

``` r
# S3 method for class 'hypergraphs_memory_communities'
hg_get(
  x,
  what = c("states", "physical", "modules", "trials", "first_order", "codelength"),
  ...,
  community = NULL,
  overlapping = FALSE
)
```

## Arguments

- x:

  A `hypergraphs_memory_communities` object.

- what:

  Character string specifying the table to return:

  `"states"` (default)

  :   One row per memory node, with columns `node` (the memory node,
      e.g. `"a -> b"`), `state` (its physical state, e.g. `b`),
      `community`, and `flow`.

  `"physical"`

  :   One row per physical state and community combination, with columns
      `state`, `community`, `flow` (\\\pi\_{i \cap m}\\), `share` (the
      proportion of the state's flow assigned to the community), and
      `n_communities` (values greater than 1 indicate overlapping
      states).

  `"modules"`

  :   One row per community, with columns `community`, `n_nodes` (number
      of memory nodes), `n_states`, `flow`, `exit_flow`, and
      `enter_flow`.

  `"trials"`

  :   One row per search run, with columns `run`, `codelength`,
      `n_communities`, `ari_to_best` (the adjusted Rand index relative
      to the retained partition), and `best`.

  `"first_order"`

  :   One row per physical state, with columns `state`, `community` (its
      community in the best first-order partition), and `flow` (its
      first-order flow).

  `"codelength"`

  :   One row per model (`memory` and `first_order`), with columns
      `codelength`, `index_codelength`, `module_codelength`,
      `one_level_codelength`, `savings_bits`, `savings_pct`, and
      `n_communities`. When the one-module codelength is zero, as for a
      single state, `savings_pct` is set to zero because no reduction is
      possible.

- ...:

  Must be empty. Unsupported arguments raise a `hypergraphs_bad_input`
  condition.

- community:

  Integer vector of community identifiers to retain, or `NULL` to retain
  all communities. Applies to `"states"`, `"physical"`, and `"modules"`.

- overlapping:

  Logical. If `TRUE`, retain only physical states that belong to more
  than one community. Applies only when `what = "physical"`. Defaults to
  `FALSE`.

## Value

A base R data frame with the columns described under `what`.

## Examples

``` r
# sequences simulated with four planted communities
ring_hon <- hon(ring_sequences, max_order = 2L)
comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
hg_get(comm, what = "modules")
#>   community n_nodes n_states      flow   exit_flow  enter_flow
#> 1         1       8        4 0.2603994 0.006126658 0.011853231
#> 2         2       8        4 0.2512280 0.006850177 0.011201047
#> 3         3       8        4 0.2454728 0.006344436 0.009832029
#> 4         4       8        4 0.2428998 0.007792179 0.010893810
#> 5         5       1        1 0.0000000 0.004166667 0.000000000
#> 6         6       1        1 0.0000000 0.004166667 0.000000000
#> 7         7       1        1 0.0000000 0.004166667 0.000000000
#> 8         8       1        1 0.0000000 0.004166667 0.000000000
# the states that two communities share
hg_get(comm, what = "physical", overlapping = TRUE)
#>   state community       flow     share n_communities
#> 1    s1         1 0.06332948 0.5176364             2
#> 2    s1         4 0.05901408 0.4823636             2
#> 3    s2         1 0.06491652 0.5099546             2
#> 4    s2         3 0.06238211 0.4900454             2
#> 5    s3         2 0.06316929 0.5109690             2
#> 6    s3         3 0.06045716 0.4890310             2
#> 7    s4         2 0.06207761 0.5133584             2
#> 8    s4         4 0.05884689 0.4866416             2
```
