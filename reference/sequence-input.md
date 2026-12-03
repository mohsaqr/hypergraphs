# Sequence input shared by the sequence verbs

Sequence input shared by the sequence verbs

## Sequence input

Every verb that reads sequences reads them the same way:

- Long event table:

  a data.frame with one event per row. `action` names the state column,
  `actor` the column (or columns) that identify whose events they are,
  `session` the column (or columns) that split an actor's events into
  sessions, and `time` the column that orders them: timestamps in any
  common date-time format, Unix times, or positions; row order when
  `NULL`. Column names give no role: a column called `action` that is
  not declared raises `hypergraphs_long_format`, and an undeclared
  `time`, `session` or `session_id` column beside `action` is named in a
  message of class `hypergraphs_column_role` and not used. When `time`
  is given, a gap of more than `time_threshold` seconds between
  consecutive events starts a new sequence (default `900`, fifteen
  minutes); `time_threshold = FALSE` keeps each actor or session in one
  sequence however long the gaps. `timezone` is the time zone of
  timestamps that carry none (default `"UTC"`). Events with a missing
  actor or session raise `hypergraphs_bad_input`; a missing action stays
  in its sequence as a gap. With `action` alone all events form one
  sequence; `session`, or a `time` gap above `time_threshold`, splits
  them without an `actor`. When one sequence is built, the message
  `hypergraphs_single_sequence` says so.

- Wide data.frame or character matrix:

  one sequence per row; trailing `NA`s end a sequence.

- List:

  one character vector per sequence.

- Model object:

  a `netobject`, `netobject_group`, `tna` or `cograph_network` that
  carries its sequence data. A `netobject` retains literal state values,
  including numeric states. Positional integer codes are decoded for
  `tna` models and converted `cograph_network` data explicitly carrying
  a tna encoding alphabet.
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)
  and
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)
  fit one model per group of a `netobject_group`;
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
  [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) and
  [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
  refuse one with `hypergraphs_bad_input` (pass `group =` to
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
  instead), as they refuse a model object without its sequence data.

These are the conventions of the tna family of packages, and the same
call builds the same sequences there.

A missing state anywhere but at the end of a wide row is a gap. The
memory verbs
([`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md),
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md),
[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md),
[`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md))
split a sequence at every gap into its runs of observed states: no
transition is counted across or into a gap and no state `"NA"` is
created (a state spelled `"NA"` is an ordinary state).
[`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
and
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
still resample the original sequences, each with all its runs. Repeats
are collapsed within a run. State labels containing `" -> "` (the
notation of memory nodes) are refused with `hypergraphs_bad_input` by
the verbs whose results name paths.

A data.frame with columns named like an event table (`code`, `state`,
`user`, `timestamp`, ...) that is passed without `action =` and has no
`action` column raises `hypergraphs_long_format` (a
`hypergraphs_bad_input`): read as wide, its actor ids and times would
silently become states. So does any other frame that is not one column
or nothing but a numbered run of positions (`T1`, `T2`, ...), and
columns of only 0 and 1 are refused because they could be one-hot codes:
declare the columns with `action`, or give a wide table's positions
alone, as a character matrix or a list of sequences. `actor`, `time` or
`session` without an action column raises `hypergraphs_bad_input`.
