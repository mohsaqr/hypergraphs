# Simulated event log of children with an AI mathematics tutor

A simulated event log of 200 children working through mathematics skills
with an AI tutor, one row per event. A skill session holds a series of
steps. In a step the child attempts an answer, the platform marks it
right or wrong, and the tutor responds: it praises a right answer, and
after a wrong one it gives a hint, asks a question, gives an order,
disproves the answer or reassures the child, and may offer to skip the
step. The step ends when an answer is right or when the child quits.

## Usage

``` r
tutor_events
```

## Format

A data frame with 40,073 rows and 8 columns:

- child:

  The child, 1 to 200 (integer).

- session:

  The skill session, unique over the data (`"<child>-<session>"`).

- step:

  The step, unique over the data (`"<child>-<session>-<step>"`).

- order:

  The position of the event among the child's events (integer).

- event:

  The state: the child's `Attempt` and `Quit`, the platform's `Right`
  and `Wrong`, and the tutor's `Praise`, `Hint`, `Question`, `Order`,
  `Disprove`, `Reassure` and `SkipOffer`.

- time:

  The time of the event (`POSIXct`, UTC), from 15 September to 16
  October 2025.

- vocabulary:

  The child's vocabulary score, `"high"` or `"low"` (105 and 95
  children).

- age:

  The child's age, 6 or 7 (101 and 99 children).

## Source

Simulated by `data-raw/tutor_events.R` from the event log of the Levebee
mathematics application (<https://levebee.com>).

## Details

The data are simulated from the event log of 200 Czech grade-1 children
who used the Levebee mathematics application. Each simulated child takes
one real child as a template: its skill sessions are drawn with
replacement from the template's sessions, with the states within each
step kept as recorded, and the sessions are placed on new days with the
gaps between events scaled by random noise. Each child's vocabulary
group and age are simulated so that children who answer wrongly less
often are more likely to have a high vocabulary score and to be 7: the
children of the high group solve 75% of their steps without a wrong
answer and those of the low group 60%, and the 7-year-olds 75% and the
6-year-olds 61%. No row describes a real child. Rebuilt by
`data-raw/tutor_events.R`.

## Examples

``` r
steps <- hypergraph(tutor_events, type = "membership", node = "event",
                    hyperedge = "step", group = "vocabulary", top = 3)
steps
#> Hypergraph: 6 nodes, 6 hyperedges (sizes 3: 2, 5: 2, 6: 2)
#> Source: sets of event per step, counted within each vocabulary (top 3 per group)
#>                                                 hyperedge size
#>  high: Attempt + Hint + Praise + Question + Right + Wrong    6
#>             high: Attempt + Hint + Praise + Right + Wrong    5
#>                            high: Attempt + Praise + Right    3
#>   low: Attempt + Hint + Praise + Question + Right + Wrong    6
#>              low: Attempt + Hint + Praise + Right + Wrong    5
#>                             low: Attempt + Praise + Right    3
#>                                        members
#>  Attempt, Hint, Praise, Question, Right, Wrong
#>            Attempt, Hint, Praise, Right, Wrong
#>                         Attempt, Praise, Right
#>  Attempt, Hint, Praise, Question, Right, Wrong
#>            Attempt, Hint, Praise, Right, Wrong
#>                         Attempt, Praise, Right
```
