# Event log of learners working with an AI tutor

An event log of 13,309 problem steps worked through by learners with an
AI tutor, with one row per event.

## Usage

``` r
tutoring_events
```

## Format

A data frame with 84,356 rows and 5 columns:

- step:

  Problem step number (integer).

- trial:

  Trial identifier, unique over the data (`"<step>.<n>"`).

- position:

  Position of the event within its step (integer).

- event:

  The event: the step's `Begin` and `Task`, the learner's `Attempt`,
  `Reattempt` and `GiveUp`, the answers `Correct` and `Incorrect`, the
  step's end `Completed` or `Stopped`, and the tutor's `Guidance`,
  `Question`, `Order`, `Refute`, `Reflect` and `Comfort`.

- outcome:

  `"completed"` for a step that ends with a correct answer, `"stopped"`
  for one that ends without.

## Source

Renamed by `data-raw/tutoring_events.R`.

## Details

In each step, the learner is presented with a task and attempts to
answer it. After an incorrect answer, the tutor provides guidance, asks
a question, gives an instruction, refutes the answer, prompts
reflection, or offers reassurance. The learner then attempts the task
again or gives up. A step ends with `Completed` if the learner answers
correctly, or `Stopped` otherwise.

A trial is the portion of a step between successive answers. A new trial
begins immediately after each `Incorrect` event, so the tutor's response
to an incorrect answer belongs to the subsequent trial.

The data contain observed events with simplified event names. Events are
renamed using words with equivalent meanings, similar events are
combined, and learner and skill identifiers are removed. The data are
prepared by `data-raw/tutoring_events.R`.

## Examples

``` r
# the first 8,000 events keep the example short
events <- head(tutoring_events, 8000)
step_sets <- hypergraph_membership(events, node = "event",
                                   hyperedge = "trial", group = "outcome",
                                   top = 4)
step_sets
#> Hypergraph: 12 nodes, 8 hyperedges (sizes 3: 5, 4: 2, 5: 1)
#> Source: sets of event per trial, counted within each outcome (top 4 per group)
#>                                                hyperedge size
#>  completed: Attempt + Begin + Completed + Correct + Task    5
#>            completed: Attempt + Begin + Incorrect + Task    4
#>          completed: Attempt + Completed + Correct + Task    4
#>                    completed: Attempt + Incorrect + Task    3
#>                      stopped: Attempt + Incorrect + Task    3
#>                      stopped: Comfort + GiveUp + Stopped    3
#>                stopped: Guidance + Incorrect + Reattempt    3
#>                stopped: Incorrect + Question + Reattempt    3
#>                                   members
#>  Attempt, Begin, Completed, Correct, Task
#>           Attempt, Begin, Incorrect, Task
#>         Attempt, Completed, Correct, Task
#>                  Attempt, Incorrect, Task
#>                  Attempt, Incorrect, Task
#>                  Comfort, GiveUp, Stopped
#>            Guidance, Incorrect, Reattempt
#>            Incorrect, Question, Reattempt
```
