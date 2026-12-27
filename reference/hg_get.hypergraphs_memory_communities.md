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
seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
             c("c", "h", "d", "c", "h", "d", "c"))
comm <- hg_communities(hon(seqs, max_order = 2L), trials = 2L)
hg_get(comm, what = "modules")
#>   community n_nodes n_states flow exit_flow enter_flow
#> 1         1       5        5    1         0          0
hg_get(comm, what = "physical", overlapping = TRUE)
#> [1] state         community     flow          share         n_communities
#> <0 rows> (or 0-length row.names)
```
