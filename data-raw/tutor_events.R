# Build the bundled `tutor_events` dataset: a simulated
# event log of 200 children working with an AI mathematics tutor, derived with
# noise from the event log of 200 Czech grade-1 children (the real data are
# kept outside the package, in local_testing_and_equivalence/real-data/).
#
# Each simulated child takes one real child as a template, every real child
# serving once. The simulated child's skill sessions are drawn with
# replacement from the template's sessions, so the number of sessions is the
# template's and the states within each step are kept as recorded. The
# sessions are placed one after another from a random first day, separated by
# gaps drawn from the real gaps between sessions, and every gap between two
# events is scaled by a log-normal factor. Each child gets a vocabulary group
# (high or low) and an age (6 or 7), drawn so that children who answer wrongly
# less often are more likely to be high and 7. Identifiers are renumbered.
#
# Run from the package root: Rscript data-raw/tutor_events.R

set.seed(2026)
real_dir <- file.path("local_testing_and_equivalence", "real-data")
real <- read.csv(file.path(real_dir, "czech-g1-200-events.csv"),
                 stringsAsFactors = FALSE)
real_children <- read.csv(file.path(real_dir, "czech-g1-200-children.csv"),
                          stringsAsFactors = FALSE)[1L]
real <- real[order(real$studentDiagnosticsId, real$Event_Time,
                   real$Action_Sequence), ]
stopifnot("200 children" = nrow(real_children) == 200L,
          "every event has a child" = all(real$studentDiagnosticsId %in%
                                            real_children$studentDiagnosticsId))

# the real skill sessions: their rows, their child, and the gap before each
sessions <- split(seq_len(nrow(real)), real$SkillID)
session_child <- vapply(sessions, \(rows) real$studentDiagnosticsId[rows[1L]],
                        numeric(1L))
session_start <- vapply(sessions, \(rows) min(real$Event_Time[rows]),
                        numeric(1L))
session_end <- vapply(sessions, \(rows) max(real$Event_Time[rows]),
                      numeric(1L))
starts_by_child <- split(session_start, session_child)
ends_by_child <- split(session_end, session_child)
between <- unlist(Map(\(s, e) {
  o <- order(s)
  pmax(utils::tail(s[o], -1L) - utils::head(e[o], -1L), 0)
}, starts_by_child, ends_by_child), use.names = FALSE)
stopifnot("gaps between sessions" = length(between) > 100L)

templates <- sample(real_children$studentDiagnosticsId)
first_day <- as.numeric(as.POSIXct("2025-09-15 07:30:00", tz = "UTC")) * 1000
day_ms <- 24 * 3600 * 1000

simulate_child <- function(child, template) {
  own <- names(session_child)[session_child == template]
  drawn <- own[sample.int(length(own), length(own), replace = TRUE)]
  pieces <- lapply(seq_along(drawn), \(k) {
    rows <- sessions[[drawn[k]]]
    times <- real$Event_Time[rows]
    gaps <- c(0, diff(times)) * stats::rlnorm(length(rows), 0, 0.25)
    steps <- match(real$StepID[rows], unique(real$StepID[rows]))
    data.frame(session = k, step = steps, offset = cumsum(gaps),
               event = real$Event_Type[rows], stringsAsFactors = FALSE)
  })
  durations <- vapply(pieces, \(p) max(p$offset), numeric(1L))
  pauses <- between[sample.int(length(between), length(pieces),
                               replace = TRUE)] * stats::rlnorm(length(pieces),
                                                                0, 0.25)
  starts <- first_day + stats::runif(1L, 0, 20) * day_ms +
    cumsum(c(0, utils::head(durations, -1L) + utils::tail(pauses, -1L)))
  events <- do.call(rbind, Map(\(p, s) transform(p, ms = s + offset),
                               pieces, starts))
  data.frame(
    child = child,
    session = sprintf("%d-%02d", child, events$session),
    step = sprintf("%d-%02d-%02d", child, events$session, events$step),
    order = seq_len(nrow(events)),
    event = events$event,
    time = as.POSIXct(round(events$ms) / 1000, origin = "1970-01-01",
                      tz = "UTC"),
    stringsAsFactors = FALSE
  )
}

tutor_events <- do.call(rbind, Map(simulate_child, seq_along(templates),
                                   templates))
rownames(tutor_events) <- NULL

# Two attributes per child, related to how well the child does: the share of
# the child's steps without a wrong answer, standardised, raises the chance
# of a high vocabulary score (logistic, slope 1.5) and of being 7 rather than
# 6 years old (slope 1).
no_wrong <- tapply(tutor_events$event, tutor_events$step, \(e) !"Wrong" %in% e)
step_child <- tapply(tutor_events$child, tutor_events$step, `[`, 1L)
performance <- as.numeric(scale(tapply(no_wrong, step_child, mean)))
high <- stats::runif(length(performance)) < stats::plogis(1.5 * performance)
older <- stats::runif(length(performance)) < stats::plogis(performance)
tutor_events$vocabulary <- ifelse(high, "high", "low")[tutor_events$child]
tutor_events$age <- ifelse(older, 7L, 6L)[tutor_events$child]

stopifnot(
  "200 children" = length(unique(tutor_events$child)) == 200L,
  "the same states" = setequal(tutor_events$event, real$Event_Type),
  "no missing events or times" = !anyNA(tutor_events[c("event", "time")]),
  "events in time order within a child" =
    all(tapply(as.numeric(tutor_events$time), tutor_events$child,
               \(t) !is.unsorted(t))),
  "a step lies within one session" =
    all(tapply(tutor_events$session, tutor_events$step,
               \(s) length(unique(s))) == 1L),
  "one vocabulary group and one age per child" =
    all(tapply(paste(tutor_events$vocabulary, tutor_events$age),
               tutor_events$child, \(v) length(unique(v))) == 1L)
)

dir.create("data", showWarnings = FALSE)
save(tutor_events, file = file.path("data", "tutor_events.rda"),
     compress = "xz")
cat("events:", nrow(tutor_events), "| sessions:",
    length(unique(tutor_events$session)), "| steps:",
    length(unique(tutor_events$step)), "| size:",
    file.size(file.path("data", "tutor_events.rda")), "bytes\n")
print(sort(table(tutor_events$event), decreasing = TRUE))
print(range(tutor_events$time))
child_attributes <- unique(tutor_events[c("child", "vocabulary", "age")])
print(table(child_attributes$vocabulary, child_attributes$age))
solved <- tapply(no_wrong, step_child, mean)
print(round(tapply(solved, child_attributes$vocabulary, mean), 3))
print(round(tapply(solved, child_attributes$age, mean), 3))
