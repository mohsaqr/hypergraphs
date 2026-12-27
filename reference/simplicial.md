# Construct a simplicial complex

Constructs a simplicial complex from a hypergraph, sequences, a network,
a memory network, distances or points. The construction method
determines which sets of nodes form simplices. Every face of every
simplex is included.

## Usage

``` r
simplicial(
  x,
  type = "clique",
  threshold = 0,
  max_dim = 10L,
  max_pathways = NULL,
  anomaly = c("all", "over", "under"),
  max_scale = NULL,
  verify = TRUE,
  direction = c("either", "both"),
  window = 3L,
  min_count = 1L,
  validate = FALSE,
  alpha = 0.05,
  null = c("swap", "hypergeometric"),
  n_null = NULL,
  seed = NULL,
  action = NULL,
  actor = NULL,
  time = NULL,
  session = NULL,
  time_threshold = 900,
  timezone = "UTC",
  ...
)

# S3 method for class 'hypergraphs_simplicial'
plot(
  x,
  y,
  dismantled = FALSE,
  top = NULL,
  type = c("simplices", "summary"),
  ...
)

# S3 method for class 'hypergraphs_simplicial'
hg_get(x, ...)

# S3 method for class 'hypergraphs_simplicial'
print(x, n = 10L, ...)
```

## Arguments

- x:

  Input data. The supported inputs depend on `type`:

  - `"hypergraph"`: a hypergraph constructed with
    [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md).

  - `"window"`: sequences in any of the formats described in
    [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md).

  - `"clique"`: a square weighted matrix, a network object containing
    such a matrix (`netobject` or `tna`), or sequences.

  - `"pathway"`: a memory network constructed with
    [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
    [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
    on sequences or
    [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
    or a `netobject` or `tna` object containing sequence data.

  - `"vr"` or `"rips"`: a distance matrix, a `dist` object or point
    coordinates.

  Supply point coordinates as a non-square table or matrix with one row
  per point and one numeric column per coordinate, or as a data frame of
  numeric coordinates. The data frame may contain one character column
  specifying the point names. Euclidean distances are calculated from
  the coordinates. A square numeric matrix is interpreted as a distance
  matrix.

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method, a `simplicial_complex` object.

- type:

  Character string specifying the construction or plotting method.

  For `simplicial()`:

  - `"clique"`: clique complex (default for networks and sequences).

  - `"hypergraph"`: simplicial closure of a hypergraph (default for
    hypergraphs).

  - `"window"`: window complex.

  - `"pathway"`: pathway complex.

  - `"vr"` or `"rips"`: Vietoris-Rips complex.

  Arguments specifying columns in long-format event data apply to
  `"window"` and to `"clique"` when constructed from sequences.

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):

  - `"simplices"` (default): plot the maximal simplices.

  - `"summary"`: plot face counts, Betti numbers and simplicial degrees.

  The `dismantled` and `top` arguments apply only to
  `type = "simplices"`.

- threshold:

  For `type = "clique"`, the minimum absolute edge weight required to
  retain an edge. Defaults to `0`, retaining all non-zero edges.

- max_dim:

  Integer. Maximum simplex dimension, where a k-dimensional simplex
  contains k + 1 nodes. Defaults to `10`.

- max_pathways:

  For `type = "pathway"`, the maximum number of pathways to retain,
  ranked by count for HON or by ratio for HYPA. If `NULL`, all pathways
  are retained.

- anomaly:

  For a HYPA pathway complex, the types of pathways to retain: `"all"`
  (default), `"over"` or `"under"`.

- max_scale:

  For `type = "vr"`, the maximum edge length. If `NULL`, the largest
  distance is used.

- verify:

  Logical. Whether to check the resulting clique complex as described in
  Details. For a hypergraph complex, only the Euler-Poincare identity is
  checked. Defaults to `TRUE`. Set to `FALSE` to skip verification for
  very large complexes.

- direction:

  For `type = "clique"` with a directed network, the rule for converting
  directed edges to undirected edges. With `"either"` (default), the
  larger of the two edge weights must reach `threshold`. With `"both"`,
  both edge weights must reach `threshold`, as in `tna::cliques()`.

- window:

  For `type = "window"`, the number of consecutive actions in each
  window. Defaults to `3`.

- min_count:

  For `type = "window"`, the minimum number of windows in which a set of
  actions must occur to form a simplex. Ignored when `validate = TRUE`.
  For `type = "hypergraph"`, the minimum number of hyperedges containing
  exactly a given set of nodes for that set to form a simplex. Defaults
  to `1`.

- validate:

  Logical. For `type = "window"`, whether to use statistical validation
  instead of a minimum count threshold. See Details. Defaults to
  `FALSE`.

- alpha:

  For `validate = TRUE`, the false discovery rate. Defaults to `0.05`.

- null:

  For `validate = TRUE`, the null model used for statistical validation:
  `"swap"` (default) or `"hypergeometric"`. See Details.

- n_null:

  For `null = "swap"`, the number of randomized datasets. The smallest
  attainable p-value is `1 / (n_null + 1)`. For a set to be validated on
  its own, this value must not exceed `alpha` divided by the number of
  possible sets of the same size.

  If `NULL` (default), the smallest number of randomized datasets
  satisfying this requirement for every set size is used, with a minimum
  of 999. If the supplied value does not satisfy this requirement, the
  warning `hypergraphs_low_resolution` is issued, indicating the
  required value.

- seed:

  For `null = "swap"`, a random seed for the randomization. The seed is
  applied locally, and the global random state is restored afterwards.
  If `NULL` (default), the current random state is used.

- action:

  Name of the column containing the observed states in a long event
  table. Leave the column arguments at `NULL` when supplying a wide data
  frame, a list, or a model object.

- actor:

  Column name or names identifying actors. If `NULL`, the default,
  events are pooled across actors.

- time:

  Name of the column containing timestamps, Unix times, or positions. If
  `NULL`, the default, the original row order is used.

- session:

  Column name or names identifying sessions within each actor. If
  `NULL`, the default, no session identifier is used.

- time_threshold:

  Maximum time gap, in seconds, between consecutive events in a
  sequence. A longer gap starts a new sequence. Defaults to `900` (15
  minutes). Set to `FALSE` to disable splitting by time gaps.

- timezone:

  Time zone to use for timestamps without time zone information.
  Defaults to `"UTC"`.

- ...:

  Additional arguments. For `simplicial()`, these arguments apply only
  to `type = "pathway"` when `x` is a `netobject` or `tna` object
  containing sequences. Omit these arguments when supplying an already
  fitted memory network. For arguments to
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  see
  [`hg_get.simplicial_complex()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.simplicial_complex.md).

  **Pathway construction**

  `method`

  :   Memory network model to fit before extracting pathways: `"hon"`
      (default), `"hypa"` or `"mogen"`.

  `max_order`

  :   Maximum order considered when fitting HON or MOGen. Defaults to
      `5`.

  `min_freq`

  :   Minimum transition frequency for HON. Defaults to `1`.

  `collapse_repeats`

  :   Logical. Whether to combine consecutive identical states before
      fitting HON. Defaults to `FALSE`.

  `order`

  :   Path order for HYPA. Defaults to `2`. Use this argument instead of
      the deprecated `k`.

  `p_adjust`

  :   Multiple testing correction method for HYPA. Defaults to `"none"`.
      To specify custom values of `alpha` or `min_count`, fit the model
      with
      [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
      first and supply the fitted model as `x`.

  `criterion`

  :   Order selection criterion for MOGen: `"aic"` (default), `"bic"` or
      `"lrt"`.

  `lrt_alpha`

  :   Significance level for the MOGen likelihood-ratio test. Defaults
      to `0.01`.

  `dof`

  :   Method for calculating degrees of freedom: possible paths
      (`"paths"`, default) or observed transitions (`"observed"`).

  **Plotting a complex**

  `combined`

  :   Logical. With `type = "summary"`, whether to combine the panels
      into a single plot (`TRUE`, default) or return separate ggplot
      objects (`FALSE`).

  `ncol`

  :   Number of columns when plotting dismantled simplices. Determined
      automatically by default.

  `layout`

  :   Node layout for plotting simplices. Defaults to `"circle"`.

  `node_size`

  :   Node size in simplex plots. Defaults to `22`, or `12` when there
      are more than 12 nodes.

  `label_size`

  :   Node label size. Defaults to `5`, or `3.2` when there are more
      than 12 nodes.

  `blob_colors`

  :   Fill colors for the plotted simplices.

  `title`

  :   Custom plot title, replacing the default title indicating the
      number of maximal simplices displayed. See
      [`cograph::plot_simplicial()`](https://sonsoles.me/cograph/reference/plot_simplicial.html)
      for additional styling arguments.

- y:

  Unused.

- dismantled:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `TRUE`
  plots each maximal simplex in its own panel; `FALSE` (default) plots
  them together on one layout.

- top:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  number of maximal simplices to draw, in the order described under
  Value. `NULL` (default) plots all of them.

- n:

  Number of rows of the default table to print. Default `10`.

## Value

`simplicial()` returns a `simplicial_complex` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to retrieve its components:

- `"simplices"` (default): one row per simplex.

- `"f_vector"`: face counts by dimension.

- `"degree"`: simplicial degree of each node.

- `"validation"`: one row per tested set of actions, available for
  statistically validated window complexes.

- `"betti"`: Betti numbers calculated with rational coefficients, as in
  [`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md).

With `type = "simplices"`, the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method displays
the maximal simplices, that is, simplices not contained in any larger
simplex, as regions surrounding their nodes. Plotting is performed by
[`cograph::plot_simplicial()`](https://sonsoles.me/cograph/reference/plot_simplicial.html),
whose additional arguments can be supplied through `...`.

Simplices are displayed in decreasing order of size. Within each size,
their order depends on the construction method:

- Validated window complexes: decreasing validation z-score.

- Other window complexes: decreasing frequency.

- Vietoris-Rips complexes: closest simplices first.

- Other complexes: by node names.

When plotting dismantled simplices, the return value is a gtable object
if gridExtra is installed and a list of ggplot objects otherwise.

With `type = "summary"`, the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method produces
four panels showing the face counts by dimension, Betti numbers,
simplicial degree of each node, and simplicial degree of each node by
dimension. The combined plot requires gridExtra. Set `combined = FALSE`
to return the four ggplot objects separately without requiring
gridExtra.

## Details

**Window complex**

With `type = "window"`, simplices represent the co-occurrence of actions
within windows of consecutive actions in a sequence. Each window
contains `window` consecutive actions and is represented by the set of
its distinct actions. A set that occurs in at least `min_count` windows
forms a simplex together with all its subsets. The maximum possible
simplex dimension is `window - 1`.

**Hypergraph complex**

With `type = "hypergraph"` (the default for hypergraphs), the simplicial
complex is the simplicial closure of the hypergraph. Each distinct set
of nodes contained in a hyperedge forms a simplex together with all its
subsets. Consequently, a set of nodes can form a simplex only if some
hyperedge contains all its nodes. In contrast, a clique complex
constructed from the corresponding pairwise network can also include
sets whose pairs all occur together but which are not contained in any
single hyperedge.

The count of a set is the number of hyperedges containing exactly that
set of nodes. For a hypergraph constructed with
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
this is the number of corresponding windows. Only sets with a count of
at least `min_count` are retained. In both hypergraph and window
complexes, the count assigned to a simplex is the largest count among
the retained sets containing it. These counts define the filtration used
by
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md).

**Statistical validation of window complexes**

With `validate = TRUE`, statistical validation replaces the minimum
count threshold. A set of actions is retained if its observed
co-occurrence frequency is significantly greater than expected under the
specified null model.

The following null models are available:

- `"swap"` (default): randomizes the assignments of actions to windows
  using checkerboard swaps. Randomization preserves the number of
  distinct actions in each window and the number of windows containing
  each action, but changes which actions occur together. The p-value is
  the proportion of randomized datasets in which the set occurs at least
  as often as observed, including the observed dataset itself in the
  calculation. A total of `n_null` randomized datasets is generated.

- `"hypergeometric"`: uses a statistically validated hypergraph model. A
  set of n actions is tested using only windows containing exactly n
  distinct actions. The model assumes that each action occurs in these
  windows independently of the other actions and provides an exact
  p-value.

The hypergeometric model does not account for the constraint that each
window contains exactly n distinct actions. It is suitable for sparse
co-occurrence data, where most possible sets of actions are rare or
absent and the expected count of each set is less than one, such as data
on many actors meeting in small groups. For dense co-occurrence data,
such as a small number of actions that frequently occur together, the
model expects more co-occurrence than the windows can hold and validates
few sets. If the median expected count of the tested sets of a given
size is at least one, the warning `hypergraphs_dense_cooccurrence` is
issued.

For both null models, p-values are adjusted separately for each set size
using the Benjamini-Hochberg procedure, with the number of all possible
sets of that size used for the correction. A set is retained if its
adjusted p-value is at most `alpha`. All faces of retained sets are
included, and every action is retained as a vertex regardless of the
validation results. Use `hg_get(x, what = "validation")` to retrieve the
test results.

**Clique complex**

With `type = "clique"`, every clique in the thresholded network forms a
simplex. The resulting complex is also known as a flag complex.

For directed networks, `direction` determines how the network is
converted to an undirected network. With `direction = "either"`
(default), two nodes are connected if the larger of their two edge
weights reaches `threshold`. With `direction = "both"`, both edge
weights must reach the threshold.

The latter rule produces the same cliques as `tna::cliques()` with the
same threshold: cliques of size three correspond to triangles, cliques
of size four to tetrahedra, and so on.

When sequences are supplied instead of a network, the clique complex is
constructed from their transition network, using the relative transition
probabilities estimated by the tna family of functions.

By default (`verify = TRUE`), the resulting clique complex is checked in
two ways:

- If igraph is installed, the simplices are compared with the cliques
  enumerated by igraph for the same thresholded network.

- The Euler characteristic calculated from the face counts is compared
  with the alternating sum of the Betti numbers (the Euler-Poincare
  identity).

If either check fails, the warning `hypergraphs_simplicial_unverified`
is issued. The complex is returned regardless of the outcome of the
checks.

**Pathway complex**

With `type = "pathway"`, simplices are constructed from the higher-order
pathways of a memory network.

**Vietoris-Rips complex**

With `type = "vr"` (or `"rips"`), a Vietoris-Rips complex is constructed
from a distance matrix. Alternatively, distances can be calculated from
the coordinates of a set of points.

## See also

[`hg_betti()`](https://pak.dynasite.org/hypergraphs/reference/hg_betti.md),
[`hg_euler()`](https://pak.dynasite.org/hypergraphs/reference/hg_euler.md),
[`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md),
[`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)

## Examples

``` r
adj <- matrix(c(0, 1, 1, 0,
                1, 0, 1, 1,
                1, 1, 0, 1,
                0, 1, 1, 0), 4, 4,
              dimnames = list(letters[1:4], letters[1:4]))
sc <- simplicial(adj)
hg_get(sc)
#>    simplex dimension size members
#> 1        1         0    1       c
#> 2        2         0    1       b
#> 3        3         1    2    b, c
#> 4        4         0    1       d
#> 5        5         1    2    b, d
#> 6        6         2    3 b, c, d
#> 7        7         1    2    c, d
#> 8        8         0    1       a
#> 9        9         1    2    a, b
#> 10      10         2    3 a, b, c
#> 11      11         1    2    a, c
hg_get(sc, what = "f_vector")
#>   dimension count
#> 1         0     4
#> 2         1     5
#> 3         2     2
hg_get(sc, what = "simplices", dimension = 1)
#>   simplex dimension size members
#> 1       3         1    2    b, c
#> 2       5         1    2    b, d
#> 3       7         1    2    c, d
#> 4       9         1    2    a, b
#> 5      11         1    2    a, c
panels <- plot(sc, type = "summary", combined = FALSE)
```
