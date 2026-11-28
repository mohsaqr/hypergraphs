test_that("contact hypergraphs are instantaneous, and cumulative on request", {
  dat <- data.frame(
    member = c("a", "b", "b", "c", "c", "d"),
    event = rep(c("e1", "e2", "e3"), each = 2),
    year = rep(1:3, each = 2),
    source = rep(c("s1", "s2", "s3"), each = 2)
  )
  thg <- hypergraph_temporal(dat, node = "member", hyperedge = "event",
                             time = "year")
  expect_s3_class(thg, "net_temporal_hypergraph")
  expect_equal(thg$times, 1:3)
  expect_equal(thg$format, "contact")
  expect_identical(thg$time_unit, "step")
  snap_two <- hg_snapshot(thg, 2)
  expect_equal(snap_two$n_hyperedges, 1)
  cumulative_two <- hg_snapshot(thg, 2, mode = "cumulative")
  expect_equal(cumulative_two$n_hyperedges, 2)
  snapshots <- hg_snapshots(thg)
  expect_equal(length(snapshots), 3)
  aggregate <- hg_snapshot(thg, mode = "cumulative")
  expect_equal(aggregate$n_hyperedges, 3)
  memberships <- hg_get(thg)
  expect_equal(memberships, thg$memberships)
  # a column constant within each hyperedge is a hyperedge attribute
  expect_identical(thg$edge_data$source, c("s1", "s2", "s3"))
  sm <- summary(thg)
  expect_equal(sm$n_nodes, 4)
  expect_equal(sm$n_hyperedges, 3)
  expect_equal(sm$n_memberships, 6)
  expect_equal(sm$mean_edge_size, 2)
  expect_equal(sm$format, "contact")
})

test_that("interval snapshots use closed intervals", {
  dat <- data.frame(
    case = rep(c("A", "B"), each = 3),
    arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3"),
    start = rep(c(1, 2), each = 3), end = rep(c(3, 2), each = 3)
  )
  thg <- hypergraph_temporal(dat, node = "arbitrator", hyperedge = "case",
                             start = "start", end = "end")
  expect_equal(thg$format, "interval")
  active_two <- hg_snapshot(thg, 2)
  expect_equal(active_two$n_hyperedges, 2)
  active_three <- hg_snapshot(thg, 3)
  expect_equal(active_three$n_hyperedges, 1)
  cumulative_three <- hg_snapshot(thg, 3, mode = "cumulative")
  expect_equal(cumulative_three$n_hyperedges, 2)
})

test_that("an edge list gives hyperedges of size two", {
  contacts <- data.frame(from = c("a", "b", "c"), to = c("b", "c", "a"),
                         time = 1:3, kind = c("call", "mail", "call"))
  thg <- hypergraph_temporal(contacts, from = "from", to = "to", time = "time")
  expect_equal(thg$edges, c("e1", "e2", "e3"))
  expect_equal(unname(thg$edge_data$kind), c("call", "mail", "call"))
  snap <- hg_snapshot(thg, 2, mode = "cumulative")
  expect_equal(snap$n_hyperedges, 2)
  expect_equal(snap$size_distribution, c(size_2 = 2L))
  static <- hypergraph_membership(contacts, from = "from", to = "to")
  expect_equal(static$n_hyperedges, 3)
  expect_equal(static$nodes, c("a", "b", "c"))
  expect_error(hypergraph_temporal(contacts, from = "from", to = "to",
                                   node = "from", time = "time"),
               class = "hypergraphs_bad_input")
})

test_that("snapshot duplicate handling records multiplicity", {
  dat <- data.frame(
    member = rep(c("a", "b", "c"), 2),
    event = rep(c("e1", "e2"), each = 3), time = 1
  )
  thg <- hypergraph_temporal(dat, node = "member", hyperedge = "event",
                             time = "time")
  multi <- hg_snapshot(thg, 1, multiedges = TRUE)
  simple <- hg_snapshot(thg, 1, multiedges = FALSE)
  expect_equal(multi$n_hyperedges, 2)
  expect_equal(simple$n_hyperedges, 1)
  expect_equal(simple$edge_multiplicity, 2L)
})

test_that("temporal constructors reject invalid spells and read per-row times as membership times", {
  # since 0.3.11 a time that varies within a hyperedge is a membership time:
  # the hyperedge spans the hull and each membership is a contact
  spread <- data.frame(member = c("a", "b"), event = "e1", time = c(1, 2))
  th <- hypergraph_temporal(spread, node = "member", hyperedge = "event", time = "time")
  expect_true(th$params$membership_times)
  expect_identical(th$edge_data$start, 1)
  expect_identical(th$edge_data$end, 2)
  expect_identical(th$memberships$end, c(1, 2))
  expect_error(hypergraph_temporal(spread, node = "member", hyperedge = "event"),
               class = "hypergraphs_bad_input")
  interval <- data.frame(member = "a", event = "e1", start = 2, end = 1)
  expect_error(hypergraph_temporal(interval, node = "member", hyperedge = "event",
                                   start = "start", end = "end"),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_temporal(spread, node = "member", hyperedge = "event",
                                   time = "time", start = "time"),
               class = "hypergraphs_bad_input")
})

# ---- Dynet vocabulary -------------------------------------------------------

test_that("the argument names removed in 0.7.9 are refused", {
  dat <- data.frame(member = c("a", "b"), event = "e1", time = 1)
  expect_error(hypergraph_temporal(dat, node = "member", cooccur_by = "event",
                                   time = "time"), "unused argument")
  expect_error(hypergraph_membership(dat, member = "member", hyperedge = "event"),
               "unused argument")
  expect_error(hypergraph_membership(dat, node = "member", cooccur_by = "event"),
               "unused argument")
})

test_that("the columns of a relational table are declared", {
  log <- data.frame(Sender = c("a", "b"), Receiver = c("b", "c"),
                    Timestamp = c(1, 2), stringsAsFactors = FALSE)
  expect_error(hypergraph_temporal(log), class = "hypergraphs_bad_input")
  expect_error(hypergraph_temporal(log, from = "Sender", to = "Receiver"),
               class = "hypergraphs_bad_input")
  expect_identical(
    hypergraph_temporal(log, from = "Sender", to = "Receiver",
                        time = "Timestamp")$format, "contact")
  spells <- data.frame(source = c("a", "b"), target = c("b", "c"),
                       onset = c(1, 2), terminus = c(3, 4))
  expect_error(hypergraph_temporal(spells), class = "hypergraphs_bad_input")
  interval <- hypergraph_temporal(spells, from = "source", to = "target",
                                  start = "onset", end = "terminus")
  expect_identical(interval$format, "interval")
  expect_identical(interval$params$time, "onset")
  expect_identical(interval$params$end, "terminus")
  # a start without a declared end is a contact clock, not an interval
  expect_identical(hypergraph_temporal(spells, from = "source", to = "target",
                                       start = "onset")$format, "contact")
  # a categorical table named like relational columns is not read as sequences
  expect_error(hypergraph_temporal(data.frame(from = c("a", "b"), to = c("b", "c"))),
               class = "hypergraphs_bad_input")
  # one column in `weight` counts only when declared
  weighted <- data.frame(from = c("a", "b"), to = c("b", "c"), time = 1:2,
                         weight = c(5, 7))
  expect_identical(
    hypergraph_temporal(weighted, from = "from", to = "to", time = "time")$params$weight,
    NULL)
  # an explicit name must exist as written
  expect_error(hypergraph_temporal(log, from = "sender", to = "Receiver", time = "Timestamp"),
               class = "hypergraphs_missing_column")
  expect_error(hypergraph_temporal(data.frame(x = 1, y = 2, time = 1)),
               class = "hypergraphs_bad_input")
  copresence <- data.frame(student = c("a", "b"), seminar = "s1", time = 1)
  expect_error(hypergraph_temporal(copresence, node = "student"),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_membership(spells), class = "hypergraphs_bad_input")
  static <- hypergraph_membership(spells, from = "source", to = "target")
  expect_identical(static$n_hyperedges, 2L)
})

test_that("calendar times become offsets from an origin in a reported unit", {
  dates <- data.frame(from = c("a", "b", "c"), to = c("b", "c", "a"),
                      time = as.Date(c("2024-01-01", "2024-01-05", "2024-01-09")))
  as_date <- hypergraph_temporal(dates, from = "from", to = "to", time = "time")
  expect_identical(as_date$time_unit, "days")
  expect_identical(as_date$times, c(0, 4, 8))
  expect_s3_class(as_date$origin, "POSIXct")
  expect_identical(format(as_date$origin, "%Y-%m-%d"), "2024-01-01")
  # INVARIANT: character and POSIXct input give the same clock
  as_character <- hypergraph_temporal(transform(dates, time = format(time)),
                                      from = "from", to = "to", time = "time")
  as_posix <- hypergraph_temporal(transform(dates, time = as.POSIXct(time, tz = "UTC")),
                                  from = "from", to = "to", time = "time")
  expect_identical(as_character$memberships, as_date$memberships)
  expect_identical(as_posix$memberships, as_date$memberships)
  in_hours <- hypergraph_temporal(dates, from = "from", to = "to", time = "time",
                                  time_unit = "hours")
  expect_identical(in_hours$times, c(0, 96, 192))
  # a date given later is converted, and refused on a numeric clock
  snap <- hg_snapshot(as_date, at = "2024-01-05")
  expect_identical(snap$params$at, 4)
  numeric <- hypergraph_temporal(transform(dates, time = c(1, 5, 9)),
                                 from = "from", to = "to", time = "time")
  expect_error(hg_snapshot(numeric, at = as.Date("2024-01-05")),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_temporal(transform(dates, time = c("yesterday", "today", "now")),
                                   from = "from", to = "to", time = "time"),
               class = "hypergraphs_unparsed_time")
  expect_error(hypergraph_temporal(transform(dates, time = c(TRUE, FALSE, TRUE)),
                                   from = "from", to = "to", time = "time"),
               class = "hypergraphs_bad_input")
})

test_that("`time` is a contact clock and the cumulative view is a mode", {
  dat <- data.frame(member = c("a", "b", "b", "c"), event = rep(c("e1", "e2"), each = 2),
                    time = rep(c(1, 3), each = 2), stop = rep(c(2, 4), each = 2))
  expect_error(hypergraph_temporal(dat, node = "member", hyperedge = "event",
                                   time = "time", end = "stop"),
               class = "hypergraphs_bad_input")
  contact <- hypergraph_temporal(dat, node = "member", hyperedge = "event", time = "time")
  expect_identical(contact$format, "contact")
  between <- hg_snapshot(contact, at = 2)
  expect_identical(between$n_hyperedges, 0L)
  cumulative <- hg_snapshot(contact, at = 2, mode = "cumulative")
  expect_identical(cumulative$n_hyperedges, 1L)
  # INVARIANT: the cumulative snapshot at the end holds every hyperedge
  at_end <- hg_snapshot(contact, mode = "cumulative")
  expect_identical(at_end$n_hyperedges, length(contact$edges))
  printed <- capture.output(print(contact))
  expect_true(any(grepl("contact", printed)))
  expect_true(any(grepl("cumulative", printed)))
  expect_error(hg_snapshot(contact, mode = "all"), class = "hypergraphs_bad_input")
})

test_that("observation bounds clip the grid without rewriting memberships", {
  seats <- data.frame(case = rep(c("A", "B"), each = 2),
                      arbitrator = c("p1", "a1", "p2", "a2"),
                      start = rep(c(1, 5), each = 2), end = rep(c(3, NA), each = 2))
  open <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                              start = "start", end = "end")
  bounded <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                                 start = "start", end = "end",
                                 observation_start = 2, observation_end = 8)
  expect_identical(bounded$observation, c(start = 2, end = 8))
  expect_true(bounded$params$observation_explicit)
  # INVARIANT: the stored spells are the raw ones
  expect_identical(hg_get(bounded), hg_get(open))
  expect_error(hg_snapshot(bounded, at = 1), class = "hypergraphs_outside_observation")
  expect_error(hg_growth(bounded, start = 9), class = "hypergraphs_outside_observation")
  expect_error(hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                                   start = "start", end = "end",
                                   observation_start = 5, observation_end = 2),
               class = "hypergraphs_bad_input")
  # the open-ended case is active through the end of observation
  last <- hg_snapshot(bounded)
  expect_identical(last$params$at, 8)
  expect_identical(last$n_hyperedges, 1L)
  clipped <- hg_growth(bounded, start = 0, end = 10)
  expect_identical(clipped$time, c(3, 5))
  printed <- capture.output(print(bounded))
  expect_true(any(grepl("declared", printed)))
})

test_that("the measurement grid follows step, window and at", {
  contacts <- data.frame(from = c("a", "b", "c", "a"), to = c("b", "c", "a", "c"),
                         time = c(0, 1, 2, 5))
  thg <- hypergraph_temporal(contacts, from = "from", to = "to", time = "time")
  partition <- hg_growth(thg, step = 2)
  expect_identical(partition$time, c(0, 2, 4))
  # INVARIANT: a partition counts every contact exactly once
  expect_identical(sum(partition$n_edges), 4L)
  rolling <- hg_growth(thg, step = 1, window = 3)
  expect_identical(rolling$n_edges[1L], 3L)
  points <- hg_growth(thg, step = 1, window = 0)
  expect_identical(points$n_edges, c(1L, 1L, 1L, 0L, 0L, 1L))
  whole <- hg_snapshot(thg, window = "all")
  expect_identical(whole$n_hyperedges, 4L)
  snaps <- hg_snapshots(thg, step = 2)
  expect_identical(names(snaps), c("0", "2", "4"))
  expect_identical(attr(snaps, "window"), 2)
  edges <- hg_edges(thg, step = 2)
  expect_identical(unique(edges$time), c(0, 2, 4))
  instants <- hg_snapshots(thg, at = c(5, 1))
  expect_identical(names(instants), c("1", "5"))
  expect_error(hg_growth(thg, step = 2, window = "all"), class = "hypergraphs_bad_input")
  expect_error(hg_growth(thg, at = 1, step = 1), class = "hypergraphs_bad_input")
  expect_error(hg_growth(thg, step = 0), class = "hypergraphs_bad_input")
  expect_error(hg_growth(thg, window = -1), class = "hypergraphs_bad_input")
  expect_error(hg_growth(thg, start = 3, end = 1), class = "hypergraphs_bad_input")
  expect_error(hg_snapshot(thg, at = c(1, 2)), class = "hypergraphs_bad_input")
})

test_that("temporal metadata columns never replace structural ones (R03)", {
  d <- data.frame(person = c("a", "b"), event = "x", t = c(1, 1),
                  node = c("other1", "other2"), start = c(9, 9),
                  end = c(0, 0), edge = c("k", "k"))
  thg <- hypergraph_temporal(d, node = "person", hyperedge = "event", time = "t")
  mem <- hg_get(thg)
  expect_identical(mem$node, c("a", "b"))
  expect_identical(mem$edge, c("x", "x"))
  expect_equal(mem$start, c(1, 1))
  expect_equal(mem$weight, c(1, 1))
  ed <- hg_get(thg, what = "edges")
  expect_identical(ed$edge, "x")
  expect_equal(ed$start, 1)
  # the clashing metadata are kept as attributes under suffixed names
  expect_identical(ed$edge_1, "k")
  expect_equal(ed$start_1, 9)
})

test_that("temporal edge attributes do not depend on row order (R05)", {
  d <- data.frame(node = c("a", "b", "c"), edge = c("x", "x", "y"),
                  time = c(1, 1, 2), color = c(NA, "red", NA))
  one <- hg_get(hypergraph_temporal(d, node = "node", hyperedge = "edge",
                                    time = "time"), what = "edges")
  two <- hg_get(hypergraph_temporal(d[3:1, ], node = "node", hyperedge = "edge",
                                    time = "time"), what = "edges")
  expect_identical(one, two)
  expect_identical(one$color, c("red", NA))
})

test_that("invalid clocks are refused at construction (R12)", {
  garbage <- data.frame(from = c("a", "b"), to = c("b", "c"),
                        time = c("2020-01-01", "garbage"))
  expect_error(hypergraph_temporal(garbage, from = "from", to = "to", time = "time"),
               class = "hypergraphs_unparsed_time")
  all_bad <- data.frame(from = "a", to = "b", time = "not a date")
  expect_error(hypergraph_temporal(all_bad, from = "from", to = "to", time = "time"),
               class = "hypergraphs_bad_input")
  mixed_order <- data.frame(from = c("a", "b"), to = c("b", "c"),
                            time = c("13/02/2020", "02/13/2020"))
  expect_error(hypergraph_temporal(mixed_order, from = "from", to = "to",
                                   time = "time"),
               class = "hypergraphs_unparsed_time")
  lapply(list(c(1, Inf), c(1, -Inf), c(1, NaN)), function(clock) {
    d <- data.frame(from = c("a", "b"), to = c("b", "c"), time = clock)
    expect_error(hypergraph_temporal(d, from = "from", to = "to", time = "time"),
                 class = "hypergraphs_bad_input")
  })
  inf_end <- data.frame(node = c("a", "b"), edge = "x", start = 1, end = c(2, Inf))
  expect_error(hypergraph_temporal(inf_end, node = "node", hyperedge = "edge",
                                   start = "start", end = "end"),
               class = "hypergraphs_bad_input")
  # a date with and without a time of day is one way of writing dates
  both <- data.frame(from = c("a", "b"), to = c("b", "c"),
                     time = c("2020-01-01", "2020-01-02 12:00:00"))
  thg <- hypergraph_temporal(both, from = "from", to = "to", time = "time",
                             time_unit = "hours")
  expect_equal(sort(unique(hg_get(thg)$start)), c(0, 36))
})

test_that("every membership interval is checked on its own (R13)", {
  d <- data.frame(node = c("a", "b"), edge = "x", start = c(10, 1), end = c(5, 20))
  expect_error(hypergraph_temporal(d, node = "node", hyperedge = "edge",
                                   start = "start", end = "end"),
               class = "hypergraphs_bad_input")
})

test_that("an end column with no value reads as open intervals (R14)", {
  numeric_open <- data.frame(node = c("a", "b"), edge = "x", start = 1, end = NA)
  thg <- hypergraph_temporal(numeric_open, node = "node", hyperedge = "edge",
                             start = "start", end = "end",
                             observation_end = 5)
  expect_true(all(is.na(hg_get(thg)$end)))
  expect_identical(hg_snapshot(thg, at = 5)$nodes, c("a", "b"))
  dates <- data.frame(node = c("a", "b"), edge = "x",
                      start = as.Date(c("2020-01-01", "2020-01-01")),
                      end = NA_character_)
  cal <- hypergraph_temporal(dates, node = "node", hyperedge = "edge",
                             start = "start", end = "end",
                             observation_end = as.Date("2020-02-01"))
  expect_identical(hg_snapshot(cal, at = as.Date("2020-02-01"))$n_nodes, 2L)
  stamps <- data.frame(node = c("a", "b"), edge = "x",
                       start = as.POSIXct(c("2020-01-01 10:00", "2020-01-01 10:00"),
                                          tz = "UTC"),
                       end = NA)
  posix <- hypergraph_temporal(stamps, node = "node", hyperedge = "edge",
                               start = "start", end = "end")
  expect_identical(hg_snapshot(posix)$n_nodes, 2L)
})

test_that("summary sizes count distinct members, not records (R16)", {
  thg <- hypergraph_temporal(data.frame(node = c("a", "a", "b"), edge = "x",
                                        time = 1),
                             node = "node", hyperedge = "edge", time = "time")
  s <- summary(thg)
  expect_equal(s$mean_edge_size, 2)
  expect_equal(s$median_edge_size, 2)
  expect_identical(s$n_memberships, 3L)
  expect_identical(hg_edges(hg_snapshot(thg))$size, 2L)
})

test_that("ISO 8601 offsets and fractional seconds give the right instant (R22)", {
  d <- data.frame(from = c("a", "b", "c"), to = c("b", "c", "d"),
                  time = c("2020-01-01T10:00:00+0200", "2020-01-01T08:00:00Z",
                           "2020-01-01T03:00:00-05:00"))
  thg <- hypergraph_temporal(d, from = "from", to = "to", time = "time",
                             time_unit = "hours")
  expect_equal(unique(hg_get(thg)$start), 0)
  frac <- data.frame(from = c("a", "b"), to = c("b", "c"),
                     time = c("2020-01-01 10:00:00.5", "2020-01-01 10:00:01"))
  ft <- hypergraph_temporal(frac, from = "from", to = "to", time = "time",
                            time_unit = "seconds")
  expect_equal(sort(unique(hg_get(ft)$start)), c(0, 0.5))
  trailing <- data.frame(from = c("a", "b"), to = c("b", "c"),
                         time = c("2020-01-01 10:00:00 UTC+junk", "2020-01-01"))
  expect_error(hypergraph_temporal(trailing, from = "from", to = "to",
                                   time = "time"),
               class = "hypergraphs_unparsed_time")
  # an unzoned string is still read as UTC
  plain <- data.frame(from = c("a", "b"), to = c("b", "c"),
                      time = c("2020-01-01 08:00:00", "2020-01-01T08:00:00Z"))
  expect_equal(unique(hg_get(hypergraph_temporal(plain, from = "from", to = "to",
                                                 time = "time"))$start), 0)
})

test_that("open and finite membership ends do not depend on row order (R24)", {
  d <- data.frame(node = c("a", "b"), edge = "x", start = c(1, 1), end = c(2, NA))
  lapply(list(1:2, 2:1), function(o) {
    thg <- hypergraph_temporal(d[o, ], node = "node", hyperedge = "edge",
                               start = "start", end = "end",
                               observation_end = 3)
    expect_identical(hg_snapshot(thg, at = 3)$nodes, "b")
    expect_identical(hg_snapshot(thg, at = 1)$nodes, c("a", "b"))
    expect_true(is.na(hg_get(thg, what = "edges")$end))
  })
  cal <- data.frame(node = c("a", "b"), edge = "x",
                    start = as.Date(c("2020-01-01", "2020-01-01")),
                    end = as.Date(c("2020-01-02", NA)))
  lapply(list(1:2, 2:1), function(o) {
    thg <- hypergraph_temporal(cal[o, ], node = "node", hyperedge = "edge",
                               start = "start", end = "end",
                               observation_end = as.Date("2020-01-03"))
    expect_identical(hg_snapshot(thg, at = as.Date("2020-01-03"))$nodes, "b")
  })
})

test_that("readers of an empty snapshot return typed zero-row tables (R26)", {
  thg <- hypergraph_temporal(data.frame(from = "a", to = "b", time = 1),
                             from = "from", to = "to", time = "time",
                             observation_start = 0, observation_end = 2)
  empty <- hg_snapshot(thg, at = 0)
  expect_identical(empty$nodes, character())
  nodes <- hg_get(empty, what = "nodes")
  expect_identical(nrow(nodes), 0L)
  expect_identical(names(nodes), c("node", "degree"))
  expect_identical(nrow(hg_get(empty, what = "memberships")), 0L)
  expect_identical(nrow(hg_get(empty)), 0L)
  expect_output(print(empty))
  expect_output(degrees <- summary(empty))
  expect_identical(nrow(degrees), 0L)
})

test_that("temporal membership weights are numbers, finite and non-negative (R04)", {
  d <- data.frame(node = c("a", "b"), edge = "x", time = 1)
  lapply(list(factor(c("2", "3")), c("1", "2"), c(1, -1), c(1, Inf)), function(w) {
    d$w <- w
    expect_error(hypergraph_temporal(d, node = "node", hyperedge = "edge",
                                     time = "time", weight = "w"),
                 class = "hypergraphs_bad_input")
  })
})

test_that("rows with a missing node, hyperedge or time are dropped with a warning", {
  seats <- data.frame(case = rep(c("A", "B"), each = 2),
                      arb = c("p1", NA, "p2", "a1"),
                      s = c(1, 1, 2, 2), e = c(3, 3, 4, 4))
  expect_warning(thg <- hypergraph_temporal(seats, node = "arb",
                                            hyperedge = "case",
                                            start = "s", end = "e"),
                 class = "hypergraphs_dropped_rows")
  expect_identical(nrow(hg_get(thg)), 3L)
  # an open end is not a missing value
  open_end <- transform(seats, arb = c("p1", "a2", "p2", "a1"), e = c(3, 3, NA, NA))
  expect_no_warning(hypergraph_temporal(open_end, node = "arb",
                                        hyperedge = "case",
                                        start = "s", end = "e"))
})

test_that("an edge-list row with a missing end is dropped whole", {
  contacts <- data.frame(from = c("a", NA, "c"), to = c("b", "c", ""), t = 1:3)
  expect_warning(thg <- hypergraph_temporal(contacts, from = "from", to = "to",
                                            time = "t"),
                 class = "hypergraphs_dropped_rows")
  expect_identical(hg_get(thg, what = "edges")$edge, "e1")
  expect_identical(hg_get(thg)$node, c("a", "b"))
})

test_that("an unknown mode is a classed error; a partial one matches", {
  thg <- hypergraph_temporal(
    data.frame(from = c("a", "b"), to = c("b", "c"), t = 1:2),
    from = "from", to = "to", time = "t")
  expect_error(hg_snapshot(thg, mode = "foo"), class = "hypergraphs_bad_input")
  expect_error(hg_growth(thg, mode = 1), class = "hypergraphs_bad_input")
  expect_identical(hg_snapshot(thg, mode = "cum")$params$temporal_mode,
                   "cumulative")
})

test_that("hg_get() on a temporal hypergraph takes top, and memberships name `node`", {
  thg <- hypergraph_temporal(
    data.frame(from = c("a", "b", "c"), to = c("b", "c", "a"), t = 1:3),
    from = "from", to = "to", time = "t")
  expect_identical(names(hg_get(thg)), c("node", "edge", "start", "end", "weight"))
  expect_identical(nrow(hg_get(thg, top = 2)), 2L)
  expect_identical(hg_get(thg, what = "edges", top = 1)$edge, "e1")
  expect_error(hg_get(thg, top = 0), class = "hypergraphs_bad_input")
})

test_that("unreadable time strings raise hypergraphs_unparsed_time", {
  contacts <- data.frame(from = c("a", "b"), to = c("b", "c"),
                         when = c("2024-01-01", "not a date"))
  expect_error(hypergraph_temporal(contacts, from = "from", to = "to",
                                   time = "when"),
               class = "hypergraphs_unparsed_time")
})

test_that("a list of snapshots prints one row per snapshot and has a reader", {
  seats <- data.frame(
    case = rep(c("A", "B", "C"), each = 3),
    arbitrator = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a4", "a5"),
    start = rep(c(1, 2, 4), each = 3), end = rep(c(4, 3, 6), each = 3)
  )
  thg <- hypergraph_temporal(seats, node = "arbitrator", hyperedge = "case",
                             start = "start", end = "end")
  snaps <- hg_snapshots(thg, step = 1)
  table <- hg_get(snaps)
  expect_identical(class(table), "data.frame")
  expect_identical(nrow(table), length(snaps))
  expect_named(table, c("snapshot", "time", "n_nodes", "n_hyperedges", "n_distinct_sets"))
  expect_identical(table$n_hyperedges,
                   vapply(snaps, \(s) length(s$hyperedges), integer(1), USE.NAMES = FALSE))
  expect_identical(table$n_nodes,
                   vapply(snaps, \(s) as.integer(s$n_nodes), integer(1), USE.NAMES = FALSE))
  # the print is bounded by n, whatever the number of snapshots
  printed <- capture.output(print(snaps, n = 2))
  expect_length(printed, 1L + 1L + 2L + 1L)
  expect_match(printed[length(printed)], sprintf("%d more snapshots", length(snaps) - 2L))
  expect_error(hg_get(snaps, what = "edges"), class = "hypergraphs_bad_input")
  expect_error(hg_get(snaps, top = 2), class = "hypergraphs_bad_input")
  expect_error(print(snaps, n = 0), class = "hypergraphs_bad_input")
})
