testthat::skip_on_cran()

# The blob look of plot.net_hg(): title boxes, notes, the point-size
# variant, units, the bottom legend, and pieces laid out in a row. Parity with
# the pipeline helper plot_blobs() on the real event data is checked in
# local_testing_and_equivalence/test-equiv-plot-blobs-eventdata.R.

.blob_members <- function() {
  data.frame(
    group = c(rep("Hint", 3), rep("Question", 3), rep("Exit", 3)),
    state = c("Wrong", "Hint", "Retry", "Wrong", "Question", "Retry",
              "Wrong", "Assurance", "Quit"),
    trials = c(rep(1200, 3), rep(800, 3), rep(95.5, 3)),
    stringsAsFactors = FALSE
  )
}

.blob_hg <- function(members = .blob_members()) {
  hypergraph_membership(members, node = "state", hyperedge = "group")
}

.layers_of <- function(p, geom) {
  Filter(function(l) inherits(l$geom, geom), p$layers)
}

test_that("titles write name, count and unit beside each pebble", {
  hg <- .blob_hg()
  p <- plot(hg, color_by = "trials", titles = "trials", unit = "trials",
            title_prefix = "Mostly ")
  boxes <- .layers_of(p, "GeomLabel")
  expect_length(boxes, 1L)
  box <- boxes[[1L]]$data
  # in order of decreasing count, whole numbers with a separator, others to
  # three significant digits
  expect_identical(box$label, c("Mostly Hint\n1,200 trials",
                                "Mostly Question\n800 trials",
                                "Mostly Exit\n95.5 trials"))
  # each box lies beyond its own pebble, seen from the figure's centre
  hulls <- p$layers[[1L]]$data
  centre <- c(mean(range(hulls$x)), mean(range(hulls$y)))
  beyond <- vapply(seq_len(nrow(box)), function(i) {
    ring <- hulls[hulls$hyperedge == c("Hint", "Question", "Exit")[i], ]
    heading <- c(mean(ring$x), mean(ring$y)) - centre
    heading <- heading / sqrt(sum(heading^2))
    reach <- max((ring$x - centre[1L]) * heading[1L] +
                   (ring$y - centre[2L]) * heading[2L])
    along <- (box$x[i] - centre[1L]) * heading[1L] +
      (box$y[i] - centre[2L]) * heading[2L]
    abs(along - (reach + 0.06)) < 1e-9
  }, logical(1L))
  expect_true(all(beyond))
  expect_true(all(box$hjust %in% c(0, 0.5, 1)))
  # TRUE writes names only; a named vector works like a column
  named <- plot(hg, titles = TRUE)
  expect_setequal(.layers_of(named, "GeomLabel")[[1L]]$data$label,
                  c("Hint", "Question", "Exit"))
  vector_titles <- plot(hg, titles = c(Hint = 1200, Question = 800, Exit = 95.5),
                        unit = "steps")
  expect_identical(.layers_of(vector_titles, "GeomLabel")[[1L]]$data$label,
                   c("Hint\n1,200 steps", "Question\n800 steps", "Exit\n95.5 steps"))
})

test_that("notes add a line; unknown names are skipped", {
  hg <- .blob_hg()
  as_table <- plot(hg, titles = "trials", unit = "trials",
                   notes = data.frame(group = c("Exit", "nope"),
                                      note = c("solved 6%", "x")))
  expect_identical(.layers_of(as_table, "GeomLabel")[[1L]]$data$label[3L],
                   "Exit\n95.5 trials\nsolved 6%")
  as_vector <- plot(hg, titles = "trials", unit = "trials",
                    notes = c(Exit = "solved 6%"))
  expect_identical(.layers_of(as_vector, "GeomLabel")[[1L]]$data,
                   .layers_of(as_table, "GeomLabel")[[1L]]$data)
})

test_that("a box that would sit on an earlier one moves below it", {
  # two hyperedges with the same members have the same outline and so the
  # same anchor: the second box drops by 8% of the figure's height
  hg <- hypergraph_membership(
    data.frame(state = c("a", "b", "c", "a", "b", "c", "c", "d"),
               group = c("g1", "g1", "g1", "g2", "g2", "g2", "g3", "g3"),
               trials = c(5, 5, 5, 4, 4, 4, 1, 1)),
    node = "state", hyperedge = "group")
  p <- plot(hg, titles = "trials")
  box <- .layers_of(p, "GeomLabel")[[1L]]$data
  spread <- diff(range(p$layers[[1L]]$data$y))
  expect_equal(box$x[1L], box$x[2L])
  expect_equal(box$y[1L] - box$y[2L], 0.08 * spread)
  # title_gap moves every box further out along its heading
  far <- .layers_of(plot(hg, titles = "trials", title_gap = 0.2), "GeomLabel")[[1L]]$data
  centre <- c(mean(range(p$layers[[1L]]$data$x)), mean(range(p$layers[[1L]]$data$y)))
  expect_true(all(sqrt((far$x - centre[1L])^2 + (far$y - centre[2L])^2) >
                    sqrt((box$x - centre[1L])^2 + (box$y - centre[2L])^2)))
  expect_error(plot(hg, title_gap = -1), class = "hypergraphs_bad_input")
})

test_that("a one-member hyperedge gets its box beside its node", {
  hg <- hypergraph_membership(
    data.frame(state = c("a", "b", "c", "b", "c", "d", "d"),
               group = c("g1", "g1", "g1", "g2", "g2", "g2", "solo"),
               trials = c(3, 3, 3, 2, 2, 2, 1)),
    node = "state", hyperedge = "group")
  p <- plot(hg, titles = "trials", layout = "circle")
  box <- .layers_of(p, "GeomLabel")[[1L]]$data
  expect_identical(nrow(box), 3L)
  expect_true(all(is.finite(box$x) & is.finite(box$y)))
})

test_that("node sizes without direction are points with an area legend", {
  hg <- .blob_hg()
  sizes <- data.frame(state = c("Wrong", "Hint", "Retry", "Question",
                                "Assurance", "Quit"),
                      trials = c(2095.5, 1200, 2000, 800, 95.5, 95.5))
  p <- plot(hg, node_sizes = sizes, unit = "trials")
  points <- .layers_of(p, "GeomPoint")
  expect_length(points, 1L)
  expect_true("size" %in% names(points[[1L]]$mapping))
  expect_null(.layers_of(p, "GeomPolygon")[-1L][1L][[1L]])
  size_scale <- p$scales$get_scales("size")
  expect_identical(size_scale$name, "Trials with the event")
  built <- ggplot2::ggplot_build(p)
  expect_identical(size_scale$get_labels(),
                   .thg_comma(size_scale$get_breaks()))
  expect_null(p$labels$caption)
  # each label sits above its own dot, higher for larger dots
  texts <- .layers_of(p, "GeomText")
  expect_length(texts, 17L)
  value <- sizes$trials[match(hg$nodes, sizes$state)]
  # the largest dot is 7 mm across: its radius in label heights, plus a gap
  label_size <- texts[[17L]]$aes_params$size
  expect_equal(texts[[17L]]$data$vjust,
               -0.5 - (3.5 / label_size) * sqrt(value / max(value)))
  # a generic legend title without a unit or size_title
  unitless <- hypergraph_membership(.blob_members()[c("group", "state")],
                               node = "state", hyperedge = "group")
  expect_identical(plot(unitless, node_sizes = sizes)$scales$get_scales("size")$name,
                   "Event value")
  expect_identical(.thg_comma(c(1000, 2.5, 1e6)), c("1,000", "2.5", "1,000,000"))
  expect_identical(.thg_comma(c(3667, 95.5, 0.12345), count = TRUE),
                   c("3,667", "95.5", "0.123"))
})

test_that("a computed frequency colours and titles by itself, a data column only when named", {
  # three sets: a-b in three trials, b-c in two, c-d in one
  events <- data.frame(
    trial = rep(paste0("t", 1:6), each = 2L),
    event = c("a", "b", "a", "b", "a", "b", "b", "c", "b", "c", "c", "d")
  )
  sets <- hypergraph(events, action = "event", session = "trial", top = 3L)
  short <- plot(sets)
  long <- plot(sets, color_by = "count", titles = FALSE)
  expect_identical(ggplot2::ggplot_build(short)$data,
                   ggplot2::ggplot_build(long)$data)
  expect_identical(short$scales$get_scales("fill")$name, "Trials")
  # the sets of one group are told apart by their members: title boxes on request
  expect_length(.layers_of(short, "GeomLabel"), 0L)
  titled <- plot(sets, titles = "count")
  expect_identical(sort(gsub("^.*\n", "", .layers_of(titled, "GeomLabel")[[1L]]$data$label)),
                   c("1 trials", "2 trials", "3 trials"))
  # overrides win
  expect_identical(plot(sets, legend_title = "n")$scales$get_scales("fill")$name, "n")
  expect_identical(plot(sets, unit = "steps")$scales$get_scales("fill")$name, "Steps")

  # a numeric column of the data is shown only when named
  hg <- .blob_hg()
  plain <- plot(hg)
  expect_length(.layers_of(plain, "GeomLabel"), 0L)
  expect_length(unique(plain$layers[[1L]]$data$colour), 1L)
  named <- plot(hg, color_by = "trials", titles = "trials", unit = "trials")
  expect_identical(named$scales$get_scales("fill")$name, "Trials")
  expect_identical(.layers_of(named, "GeomLabel")[[1L]]$data$label,
                   c("Hint\n1,200 trials", "Question\n800 trials",
                     "Exit\n95.5 trials"))
  # whatever it is called, also `count`, and whether or not it varies
  shown_by_name <- function(column, values) {
    members <- .blob_members()
    members$trials <- NULL
    members[[column]] <- rep(values, each = 3L)
    p <- plot(.blob_hg(members))
    c(length(.layers_of(p, "GeomLabel")), length(unique(p$layers[[1L]]$data$colour)))
  }
  expect_identical(shown_by_name("count", c(3, 2, 1)), c(0L, 1L))
  expect_identical(shown_by_name("session", c(1L, 2L, 3L)), c(0L, 1L))
  expect_identical(shown_by_name("session", c(1L, 1L, 1L)), c(0L, 1L))
  # a snapshot's own clock is no count, even when it varies: no title boxes
  # unless the call names it
  events <- data.frame(who = c("a", "b", "b", "c", "c", "a"),
                       what = rep(c("e1", "e2", "e3"), each = 2L),
                       when = rep(c(24964, 15417, 16632), each = 2L))
  snap <- hg_snapshot(hypergraph_temporal(events, node = "who", hyperedge = "what",
                                          time = "when"), mode = "cumulative")
  clocked <- plot(snap)
  expect_length(.layers_of(clocked, "GeomLabel"), 0L)
  expect_length(unique(clocked$layers[[1L]]$data$colour), 1L)
  expect_length(.layers_of(plot(snap, titles = "start"), "GeomLabel"), 1L)
  # no titles on panels that are titled already
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(hg, dismantled = TRUE), "gtable")
})

test_that("the default look: legends below, margins, halo, alpha 0.5", {
  hg <- .blob_hg()
  p <- plot(hg)
  expect_identical(p$theme$legend.position, "bottom")
  # narrow margins without title boxes, wide ones that keep the boxes in
  expect_equal(as.numeric(p$theme$plot.margin), c(15, 15, 10, 15))
  titled <- plot(hg, titles = TRUE)
  expect_equal(as.numeric(titled$theme$plot.margin), c(40, 130, 30, 130))
  expect_equal(as.numeric(p$theme$legend.key.width), 2.5)
  expect_null(p$theme$legend.box)
  # the wide keys are for the colour bar; a discrete legend keeps default
  # key widths
  by_group <- plot(hg, color_by = c(Hint = "a", Question = "b", Exit = "c"))
  guide <- by_group$scales$get_scales("fill")$guide
  expect_equal(as.numeric(guide$params$theme$legend.key.width), 1.2)
  # bold labels at size 3.2 over a 16-stamp white halo, pebbles at alpha 0.5
  texts <- .layers_of(p, "GeomText")
  expect_length(texts, 17L)
  expect_identical(texts[[17L]]$aes_params$fontface, "bold")
  expect_identical(texts[[17L]]$aes_params$size, 3.2)
  expect_identical(texts[[1L]]$aes_params$colour, "white")
  expect_identical(p$layers[[1L]]$aes_params$alpha, 0.5)
  # explicit arguments
  chosen <- plot(hg, alpha = 0.2, label_size = 3)
  expect_identical(chosen$layers[[1L]]$aes_params$alpha, 0.2)
  expect_identical(.layers_of(chosen, "GeomText")[[9L]]$aes_params$size, 3)
  # three legends stack
  moves <- data.frame(from = c("Wrong", "Hint"), to = c("Hint", "Retry"),
                      trials = c(10, 5))
  stacked <- plot(hg, transitions = moves)
  expect_identical(stacked$theme$legend.box, "vertical")
})

test_that("pieces = \"row\" sets disconnected pieces side by side", {
  members <- data.frame(
    state = c("a", "b", "c", "b", "c", "d", "x", "y", "z"),
    group = c("g1", "g1", "g1", "g2", "g2", "g2", "small", "small", "lone"),
    trials = c(9, 9, 9, 8, 8, 8, 20, 20, 1)
  )
  hg <- hypergraph_membership(members, node = "state", hyperedge = "group")
  precedence <- order(-c(g1 = 9, g2 = 8, lone = 1, small = 20)[colnames(hg$incidence)],
                      colnames(hg$incidence))
  row <- .thg_row_layout(hg, seed = 1L, center = NULL, padding = 0.045,
                         precedence = precedence)
  # most prominent piece first (x, y), then the g1/g2 piece, then the lone node
  expect_identical(sort(row$node), sort(hg$nodes))
  first <- row[row$node %in% c("x", "y"), ]
  second <- row[row$node %in% c("a", "b", "c", "d"), ]
  lone <- row[row$node == "z", ]
  expect_true(all(first$x <= 1 + 1e-9))
  expect_true(all(second$x >= 1.4 - 1e-9 & second$x <= 2.4 + 1e-9))
  expect_equal(c(lone$x, lone$y), c(0.5 + 2.8, 0.5))
  # each piece is laid out exactly as it is when drawn alone
  alone <- hypergraph_membership(members[members$group %in% c("g1", "g2"), ],
                            node = "state", hyperedge = "group")
  own <- .thg_positions(alone, "bipartite", 1L, NULL, 0.045)$nodes
  expect_equal(second$x[match(own$node, second$node)] - 1.4, own$x)
  expect_equal(second$y[match(own$node, second$node)], own$y)
  # "packed" is the default; "row" sets the pieces side by side; a connected
  # hypergraph is the same either way
  p_row <- plot(hg, pieces = "row")
  p_default <- plot(hg)
  p_packed <- plot(hg, pieces = "packed")
  expect_equal(p_packed$layers[[1L]]$data, p_default$layers[[1L]]$data)
  expect_false(isTRUE(all.equal(p_row$layers[[2L]]$data,
                                p_default$layers[[2L]]$data)))
  connected <- .blob_hg()
  expect_identical(plot(connected, pieces = "row")$layers[[2L]]$data,
                   plot(connected)$layers[[2L]]$data)
})

test_that("the blob arguments reject bad input with hypergraphs_bad_input", {
  hg <- .blob_hg()
  hg$edge_data$kind <- c("a", "b", "c")
  expect_error(plot(hg, titles = "kind"), class = "hypergraphs_bad_input")
  expect_error(plot(hg, titles = "nope"), class = "hypergraphs_bad_input")
  expect_error(plot(hg, titles = NA), class = "hypergraphs_bad_input")
  expect_error(plot(hg, titles = FALSE, notes = c(Hint = "x")),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, titles = TRUE, notes = data.frame(group = "Hint")),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, titles = TRUE, notes = c("unnamed")),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, titles = TRUE, dismantled = TRUE),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, unit = 1), class = "hypergraphs_bad_input")
  expect_error(plot(hg, unit = c("a", "b")), class = "hypergraphs_bad_input")
  expect_error(plot(hg, title_prefix = 1), class = "hypergraphs_bad_input")
  expect_error(plot(hg, layout = "circle", pieces = "row"),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, pieces = "column"))
})

test_that("color_by = \"weight\" colours the hulls by the window counts", {
  sessions <- list(c("a", "b", "c", "a", "b", "c"), c("a", "b", "d"))
  hg <- hypergraph_window(sessions, window = 3)
  by_weight <- plot(hg, color_by = "weight")
  by_vector <- plot(hg, color_by = stats::setNames(as.numeric(hg$window_counts),
                                                   colnames(hg$incidence)))
  expect_identical(ggplot2::ggplot_build(by_weight)$data[[1L]]$fill,
                   ggplot2::ggplot_build(by_vector)$data[[1L]]$fill)
  expect_gt(length(unique(by_weight$layers[[1L]]$data$colour)), 1L)
  # a hypergraph without hyperedge weights has no "weight" to colour by
  groups <- hypergraph_membership(.blob_members(), node = "state", hyperedge = "group")
  expect_error(plot(groups, color_by = "weight", titles = FALSE),
               class = "hypergraphs_bad_input")
})

test_that("repeated hyperedges are drawn as their distinct sets", {
  events <- data.frame(
    item = c("a", "b", "a", "b", "a", "b", "c", "b", "c", "d", "e"),
    basket = c(1, 1, 2, 2, 3, 3, 3, 4, 4, 5, 5)
  )
  repeated <- hypergraph_membership(events, node = "item", hyperedge = "basket")
  distinct <- hypergraph_membership(events, node = "item", hyperedge = "basket",
                               top = Inf)
  drawn <- ggplot2::ggplot_build(plot(repeated))$data
  expect_identical(drawn, ggplot2::ggplot_build(plot(distinct))$data)
  # a set hypergraph with one group is drawn as that group by default
  expect_identical(ggplot2::ggplot_build(plot(distinct))$data,
                   ggplot2::ggplot_build(plot(distinct,
                                              group = "All baskets"))$data)
})

test_that("a window hypergraph is coloured by its window counts by default", {
  sessions <- list(c("a", "b", "c", "a", "b", "c"), c("a", "b", "d"))
  hg <- hypergraph_window(sessions, window = 3)
  expect_identical(ggplot2::ggplot_build(plot(hg))$data,
                   ggplot2::ggplot_build(plot(hg, color_by = "weight",
                                              unit = "windows"))$data)
  expect_identical(plot(hg)$scales$get_scales("fill")$name, "Windows")
})

test_that("node_groups colours and shapes the nodes by a partition", {
  hg <- hypergraph_membership(
    data.frame(member = c("a", "b", "c", "c", "d", "e", "e", "f", "a"),
               case = rep(c("h1", "h2", "h3"), each = 3)),
    node = "member", hyperedge = "case")
  partition <- data.frame(node = c("a", "b", "c", "d", "e"),
                          community = c("2", "2", "1", "1", "10"))
  p <- plot(hg, node_groups = partition, labels = FALSE)
  points <- Filter(function(l) inherits(l$geom, "GeomPoint") &&
                     "colour" %in% names(l$mapping), p$layers)
  expect_length(points, 1L)
  # groups in natural order, one Okabe-Ito colour and one shape each
  expect_identical(levels(points[[1L]]$data$group), c("1", "2", "10"))
  built <- ggplot2::ggplot_build(p)$data[[match(TRUE, vapply(
    p$layers, identical, logical(1), points[[1L]]))]]
  drawn <- unique(data.frame(group = as.character(points[[1L]]$data$group),
                             colour = built$colour, shape = built$shape))
  drawn <- drawn[order(match(drawn$group, c("1", "2", "10"))), ]
  expect_identical(drawn$colour, c("#E69F00", "#56B4E9", "#009E73"))
  expect_identical(anyDuplicated(drawn$shape), 0L)
  expect_identical(p$scales$get_scales("shape")$name, "community")
  # INVARIANT: every grouped node is drawn once; the node without a group is grey
  expect_identical(nrow(points[[1L]]$data), 5L)
  grey <- Filter(function(l) inherits(l$geom, "GeomPoint") &&
                   identical(l$aes_params$colour, "#999999"), p$layers)
  expect_identical(nrow(grey[[1L]]$data), 1L)
  # hulls turn grey so the nodes carry the grouping
  expect_true(all(p$layers[[1L]]$data$colour == "#BBBBBB"))
  # a named-column table, a fit and a cluster table are read alike
  expect_s3_class(plot(hg, node_groups = data.frame(node = "a", block = 1L)), "ggplot")
  expect_error(plot(hg, node_groups = data.frame(node = "zz", cluster = "1")),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, node_groups = partition, node_sizes = c(a = 1, b = 1, c = 1,
                                                                 d = 1, e = 1, f = 1)),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg, node_groups = partition, outline = "fill"),
               class = "hypergraphs_bad_input")
})

test_that("node_groups works on a hypergraph with repeated member sets", {
  # h1 and h2 hold the same members; without node_groups the plot draws the
  # distinct sets with nodes sized by copies, which node_groups cannot share
  hg <- hypergraph_membership(
    data.frame(member = c("a", "b", "c", "a", "b", "c", "c", "d", "e"),
               case = rep(c("h1", "h2", "h3"), each = 3)),
    node = "member", hyperedge = "case")
  partition <- data.frame(node = c("a", "b", "c", "d", "e"),
                          community = c("1", "1", "1", "2", "2"))
  p <- plot(hg, node_groups = partition)
  expect_s3_class(p, "ggplot")
  points <- Filter(function(l) inherits(l$geom, "GeomPoint") &&
                     "colour" %in% names(l$mapping), p$layers)
  expect_identical(nrow(points[[1L]]$data), 5L)
})

test_that("color_by = \"size\" lists only the sizes of drawn hyperedges", {
  hg <- hypergraph_membership(
    data.frame(member = c("a", "b", "c", "b", "c", "d"),
               case = c("h1", "h1", "h1", "h2", "h2", "h3")),
    node = "member", hyperedge = "case")
  p <- plot(hg, color_by = "size")
  expect_identical(levels(p$layers[[1L]]$data$value), c("2", "3"))
})

test_that("a row of pieces places isolated nodes too (R17)", {
  d <- data.frame(node = c("a", "b", "c", "d"), edge = c("x", "x", "y", "y"))
  hg <- hypergraph_membership(d, node = "node", hyperedge = "edge",
                         nodes = c(letters[1:4], "z", "w"))
  row <- .thg_row_layout(hg, seed = 1, center = NULL, padding = 0.045,
                         precedence = seq_len(hg$n_hyperedges))
  expect_setequal(row$node, hg$nodes)
  expect_false(anyDuplicated(row$node) > 0L)
  # isolates come after the pieces of hyperedges, in node order
  expect_identical(tail(row$node, 2L), c("w", "z"))
  expect_true(all(tail(row$x, 2L) > max(head(row$x, 4L))))
  expect_s3_class(plot(hg, pieces = "row"), "ggplot")
  expect_s3_class(plot(hg), "ggplot")
})
