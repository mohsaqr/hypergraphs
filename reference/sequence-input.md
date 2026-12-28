# Common sequence input formats

Common sequence input formats

## Sequence input

Functions that accept sequences use the following common input formats
and conventions:

- Long event table:

  A data frame with one event per row. Specify `action` to identify the
  state column, `actor` to identify the column or columns defining
  actors, and `session` to identify the column or columns dividing each
  actor's events into sessions. The `time` argument identifies the
  column used to order events. This column may contain timestamps in
  common date-time formats, Unix timestamps or sequence positions. If
  `time = NULL`, events are ordered by row position. Column roles must
  be specified explicitly; they are not inferred from column names. A
  column named `action` that has not been declared raises an error of
  class `hypergraphs_long_format`. Undeclared columns named `time`,
  `session` or `session_id` in a table containing an `action` column are
  identified in a message of class `hypergraphs_column_role` and are not
  used. When `time` is specified, consecutive events separated by more
  than `time_threshold` seconds are assigned to different sequences. The
  default threshold is `900` seconds (15 minutes). Set
  `time_threshold = FALSE` to retain each actor or session as a single
  sequence regardless of the time between events. `timezone` specifies
  the time zone for timestamps that do not include one (default
  `"UTC"`). Missing actor or session identifiers raise an error of class
  `hypergraphs_bad_input`. Missing actions are retained as gaps in their
  sequences. When only `action` is specified, all events form a single
  sequence. Sequences can also be separated without specifying `actor`,
  either by supplying `session` or by supplying `time` with gaps
  exceeding `time_threshold`. A message of class
  `hypergraphs_single_sequence` is issued when only one sequence is
  constructed.

- Wide data frame or character matrix:

  One sequence per row, with columns representing successive positions.
  Trailing `NA` values mark the end of a sequence.

- List:

  One character vector per sequence.

- Model object:

  A `netobject`, `netobject_group`, `tna` or `cograph_network` object
  containing its original sequence data. Literal state values, including
  numeric state values, are retained for `netobject` objects. Positional
  integer codes are decoded for `tna` objects and for converted
  `cograph_network` data that explicitly contain a tna encoding
  alphabet.
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)
  and
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)
  fit a separate model for each group in a `netobject_group`.
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) and
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
  do not accept `netobject_group` objects and raise an error of class
  `hypergraphs_bad_input`. For grouped analysis with
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md), use
  its `group` argument instead. These functions also reject model
  objects that do not contain their sequence data.

These conventions are shared with the tna family of packages. The same
input and arguments construct the same sequences in both.

Missing states, other than trailing `NA` values in wide input, are
treated as gaps. The memory network functions
[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md),
[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
[`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
and
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
split sequences at gaps into contiguous runs of observed states.
Transitions into or across gaps are not counted, and missing values do
not create a state named `"NA"`. The literal character value `"NA"` is
treated as an ordinary state.

[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
and
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
resample complete original sequences, including all their runs, rather
than individual runs. Repeated states are collapsed within runs.
Functions that use paths as labels reject state names containing
`" -> "`, the separator used in memory node names, with an error of
class `hypergraphs_bad_input`.

To prevent event metadata from being interpreted as sequence states,
data frames with event-like column names (such as `code`, `state`,
`user` or `timestamp`) raise an error of class
`hypergraphs_long_format`, a subclass of `hypergraphs_bad_input`, when
passed without specifying `action` and without an `action` column.

The same error is raised for other data frames that contain neither a
single column nor exclusively numbered sequence positions such as `T1`,
`T2`, and so on. Columns containing only zeros and ones are also
rejected because they may represent one-hot encodings rather than
sequences.

For long input, specify column roles explicitly using `action` and the
relevant accompanying arguments. For wide input, supply only the
sequence positions, a character matrix or a list of sequences. Supplying
`actor`, `time` or `session` without specifying an action column raises
an error of class `hypergraphs_bad_input`.
