# hypergraph() hands every input to its constructor unchanged.

test_that("a data frame of groups goes to hypergraph_membership()", {
  skip_on_cran()
  meetings <- data.frame(person = c("a", "b", "c", "a", "b", "d"),
                         meeting = c("m1", "m1", "m1", "m2", "m2", "m2"))
  expect_identical(hypergraph(meetings, node = "person", hyperedge = "meeting"),
                   hypergraph_membership(meetings, node = "person",
                                    hyperedge = "meeting"))
  expect_identical(hypergraph(tutoring_events, node = "event", hyperedge = "step",
                              group = "outcome", top = 4),
                   hypergraph_membership(tutoring_events, node = "event",
                                    hyperedge = "step", group = "outcome", top = 4))
})

test_that("sequences go to hypergraph_window()", {
  sessions <- list(c("a", "b", "c", "a"), c("b", "c", "d"))
  expect_identical(hypergraph(sessions, window = 2),
                   hypergraph_window(sessions, window = 2))
  long <- data.frame(user = c(1, 1, 1, 2, 2), act = c("a", "b", "c", "b", "c"),
                     at = c(1, 2, 3, 1, 2))
  expect_identical(hypergraph(long, action = "act", actor = "user",
                              time = "at", window = 2),
                   hypergraph_window(long, action = "act", actor = "user",
                                     time = "at", window = 2))
})

test_that("data with a clock go to hypergraph_temporal()", {
  contacts <- data.frame(actor = c("a", "b", "a", "c"),
                         group = c("g1", "g1", "g2", "g2"),
                         time = c(1, 1, 2, 2))
  expect_identical(hypergraph(contacts, node = "actor", hyperedge = "group",
                              time = "time"),
                   hypergraph_temporal(contacts, node = "actor",
                                       hyperedge = "group", time = "time"))
})

test_that("a network goes to hypergraph_cliques()", {
  skip_on_cran()
  weights <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3, 3,
                    dimnames = list(c("x", "y", "z"), c("x", "y", "z")))
  expect_identical(hypergraph(weights), hypergraph_cliques(weights))
  sparse <- Matrix::Matrix(weights, sparse = TRUE)
  expect_identical(hypergraph(sparse), hypergraph_cliques(weights))
  expect_identical(hypergraph(weights, include_pairwise = FALSE),
                   hypergraph_cliques(weights, include_pairwise = FALSE))
})

test_that("a topic model goes to hypergraph_membership()", {
  hg <- text_hypergraph(c(a = "soup salt onion soup broth",
                          b = "salt soup broth onion",
                          c = "stars sky moon night",
                          d = "sky stars night moon moon",
                          e = "soup stars salt sky night broth"))
  fit <- hg_topics(hg, k = 2, nstart = 2, seed = 1)
  expect_identical(hypergraph(fit, threshold = 0.2),
                   hypergraph_membership(fit, threshold = 0.2))
})

test_that("an unreadable input is refused by class", {
  expect_error(hypergraph(42), class = "hypergraphs_bad_input")
  expect_error(hypergraph("a"), class = "hypergraphs_bad_input")
})

test_that("event data without a window give one hyperedge per session", {
  visits <- data.frame(user = c("u1", "u1", "u1", "u1", "u2", "u2"),
                       visit = c(1, 1, 2, 2, 1, 1),
                       page = c("home", "cart", "home", "help", "home", "cart"))
  # sessions within their actor: u1's visit 1 and u2's visit 1 differ
  nested <- hypergraph(visits, action = "page", actor = "user",
                       session = "visit")
  expect_identical(nested$n_hyperedges, 3L)
  keyed <- transform(visits, visit = paste(user, visit, sep = "."))
  expect_identical(nested, hypergraph_membership(keyed, node = "page",
                                            hyperedge = "visit"))
  # a session alone, and an actor alone
  expect_identical(hypergraph(visits, action = "page", session = "visit")$n_hyperedges,
                   2L)
  per_user <- hypergraph(visits, action = "page", actor = "user")
  expect_setequal(hg_get(per_user)$members, c("cart, help, home", "cart, home"))
  # counted sets with a comparison group
  visits$device <- c("phone", "phone", "laptop", "laptop", "phone", "phone")
  counted <- hypergraph(visits, action = "page", actor = "user",
                        session = "visit", group = "device", top = 2)
  expect_setequal(unique(hg_get(counted, what = "sets")$group),
                  c("laptop", "phone"))
  # a clock without a window, or no unit at all, is refused
  expect_error(hypergraph(visits, action = "page", session = "visit",
                          time = "visit"), class = "hypergraphs_bad_input")
  expect_error(hypergraph(visits, action = "page"),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph(visits, action = "nope", session = "visit"),
               class = "hypergraphs_bad_input")
})

test_that("event data with a window go to hypergraph_window()", {
  visits <- data.frame(user = c("u1", "u1", "u1", "u2", "u2", "u2"),
                       at = c(1, 2, 3, 1, 2, 3),
                       page = c("home", "cart", "pay", "home", "help", "cart"))
  expect_identical(hypergraph(visits, action = "page", actor = "user",
                              time = "at", window = 2),
                   hypergraph_window(visits, action = "page", actor = "user",
                                     time = "at", window = 2))
})

test_that("actor/session tuples are told apart by value, not by pasted label (R01)", {
  events <- data.frame(action = c("x", "y"), actor = c("a.b", "a"),
                       session = c("c", "b.c"))
  hg <- hypergraph(events, action = "action", actor = "actor",
                   session = "session")
  # `a.b` + `c` and `a` + `b.c` paste to the same label but are two units
  expect_identical(hg$n_hyperedges, 2L)
  expect_identical(sort(hg_get(hg)$members), c("x", "y"))
  expect_false(anyDuplicated(hg_get(hg)$hyperedge) > 0L)
  # punctuation in either component, without a clash, keeps the plain label
  plain <- data.frame(action = c("x", "y", "z"), actor = c("u.1", "u.1", "v"),
                      session = c("s:1", "s:1", "s:1"))
  expect_setequal(hg_get(hypergraph(plain, action = "action", actor = "actor",
                                    session = "session"))$hyperedge,
                  c("u.1.s:1", "v.s:1"))
  # a literal "NA" is a label; a missing identifier is refused
  literal <- data.frame(action = c("x", "y"), actor = c("NA", "a"),
                        session = c("s", "s"))
  expect_identical(hypergraph(literal, action = "action", actor = "actor",
                              session = "session")$n_hyperedges, 2L)
  missing <- data.frame(action = c("x", "y"), actor = c(NA, "a"),
                        session = c("s", "s"))
  expect_error(hypergraph(missing, action = "action", actor = "actor",
                          session = "session"),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph(missing, action = "action", actor = "actor"),
               class = "hypergraphs_bad_input")
})

test_that("a tna model goes to hypergraph_cliques(), or with window to hypergraph_window()", {
  seqs <- data.frame(V1 = c("a", "b", "a"), V2 = c("b", "c", "c"),
                     V3 = c("c", "a", "b"))
  # A tna model as the tna package stores it (integer-coded sequences with
  # their labels and a transition matrix), built here so the test needs no
  # extra package.
  labels <- c("a", "b", "c")
  codes <- vapply(seqs, \(col) match(col, labels), integer(nrow(seqs)))
  codes <- matrix(codes, nrow(seqs), dimnames = list(NULL, names(seqs)))
  attr(codes, "labels") <- labels
  weights <- matrix(0, 3, 3, dimnames = list(labels, labels))
  weights[cbind(c(codes[, -3L]), c(codes[, -1L]))] <- 1
  weights <- weights / pmax(rowSums(weights), 1)
  model <- structure(list(weights = weights, data = codes, labels = labels),
                     class = "tna")
  expect_identical(hypergraph(model), hypergraph_cliques(model))
  expect_identical(hypergraph(model, window = 2),
                   hypergraph_window(model, window = 2))
  # the network route reads the model's weights as an adjacency
  expect_identical(hypergraph_cliques(model)$incidence,
                   hypergraph_cliques(model$weights)$incidence)
})

test_that("a sparse network gives the dense network's hypergraph", {
  w <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3, 3,
              dimnames = list(c("x", "y", "z"), c("x", "y", "z")))
  sparse <- Matrix::Matrix(w, sparse = TRUE)
  expect_identical(hypergraph(sparse), hypergraph_cliques(w))
  expect_identical(hypergraph_cliques(sparse), hypergraph_cliques(w))
  expect_error(hypergraph(matrix(c("a", "b", "c", "d"), 2)),
               class = "hypergraphs_bad_input")
})

# ---- type = : the route declared ----

test_that("each type gives the result of its function", {
  members <- data.frame(paper = c("p1", "p1", "p2", "p2", "p2"),
                        author = c("a", "b", "a", "c", "d"))
  expect_identical(hypergraph(members, type = "membership", node = "author", hyperedge = "paper"),
                   hypergraph_membership(members, node = "author", hyperedge = "paper"))
  visits <- data.frame(user = c("u1", "u1", "u1", "u2", "u2"), visit = c(1, 1, 2, 1, 1),
                       page = c("home", "cart", "help", "home", "cart"))
  sequences <- list(c("a", "b", "c", "a"), c("b", "c", "d"))
  expect_identical(hypergraph(sequences, type = "window", window = 2),
                   hypergraph_window(sequences, window = 2))
  weights <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3, 3,
                    dimnames = list(c("x", "y", "z"), c("x", "y", "z")))
  expect_identical(hypergraph(weights, type = "cliques"), hypergraph_cliques(weights))
  timed <- data.frame(node = c("a", "b", "a", "c"), hyperedge = c("e1", "e1", "e2", "e2"),
                      time = c(1, 1, 2, 2))
  expect_identical(hypergraph(timed, type = "temporal", node = "node", hyperedge = "hyperedge", time = "time"),
                   hypergraph_temporal(timed, node = "node", hyperedge = "hyperedge", time = "time"))
})

test_that("a declared type overrides what the arguments would select", {
  coded <- data.frame(group = c("g", "g", "g"), plan = c(1, 0, 1), monitor = c(0, 1, 1))
  expect_identical(hypergraph(coded, type = "window", codes = c("plan", "monitor"), actor = "group", window = 2),
                   hypergraph(coded, codes = c("plan", "monitor"), actor = "group", window = 2))
})

test_that("event data are membership data: the distinct states of each session, by hand", {
  visits <- data.frame(user = c("u1", "u1", "u1", "u1", "u2", "u2"), visit = c(1, 1, 2, 2, 1, 1),
                       page = c("home", "cart", "home", "home", "cart", "help"))
  edges <- hg_get(hypergraph(visits, action = "page", actor = "user", session = "visit"))
  expect_identical(edges$hyperedge, c("u1.1", "u1.2", "u2.1"))
  # sessions named once across actors are their own labels
  named <- transform(visits, visit = paste0(user, "-", visit))
  expect_identical(hg_get(hypergraph(named, action = "page", actor = "user",
                                     session = "visit"))$hyperedge,
                   c("u1-1", "u1-2", "u2-1"))
  expect_identical(edges$members, c("cart, home", "home", "cart, help"))
  by_actor <- hg_get(hypergraph(visits, action = "page", actor = "user"))
  expect_identical(by_actor$members, c("cart, home", "cart, help"))
})

test_that("a type the input cannot be built as, or an unknown type, is refused", {
  weights <- matrix(c(0, 1, 1, 0), 2, 2, dimnames = list(c("x", "y"), c("x", "y")))
  expect_error(hypergraph(weights, type = "membership"), class = "hypergraphs_bad_input")
  expect_error(hypergraph(list(c("a", "b")), type = "cliques"), class = "hypergraphs_bad_input")
  expect_error(hypergraph(data.frame(a = 1), type = "cliques"), class = "hypergraphs_bad_input")
  expect_error(hypergraph(data.frame(a = 1), type = "sideways"), class = "hypergraphs_bad_input")
  expect_error(hypergraph(data.frame(a = 1), type = "session"), class = "hypergraphs_bad_input")
})
