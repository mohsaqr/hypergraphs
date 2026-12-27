# Drawing a hypergraph: every hyperedge is a smooth pebble around its members
# -- the rounded convex hull with its corners low-pass filtered away -- in a
# translucent fill parted from its neighbours by a white seam.
# The default layout places the star expansion (the bipartite graph of nodes
# and hyperedges), which gives every hyperedge its own position among its
# members: blobs fan out instead of piling onto shared nodes, and each
# hyperedge label has a natural home. The force-directed layout is computed
# here (Fruchterman-Reingold), the ring layout by cograph; ggplot2 draws.

# Layout of the star expansion, or of the clique projection, as two tables in
# one shared [0, 1] frame: `nodes` (node, x, y) and `edges` (hyperedge, x, y).
# Under a projection layout a hyperedge has no vertex of its own and sits at
# the centroid of its members. Both axes are scaled by the same factor so the
# layout keeps its shape. `padding` is the pebble reach the packing has to
# leave between disconnected components.
.thg_positions <- function(hg, layout, seed, center = NULL, padding = 0.045) {
  inc <- as.matrix(hg$incidence != 0)
  n <- nrow(inc)
  m <- ncol(inc)
  star <- identical(layout, "bipartite")
  centred <- hg$nodes %in% center
  if (is.data.frame(layout)) {
    if (!all(c("node", "x", "y") %in% names(layout))) {
      .thg_bad_input("a `layout` data.frame needs `node`, `x` and `y` columns")
    }
    missing <- setdiff(hg$nodes, as.character(layout$node))
    if (length(missing)) {
      .thg_bad_input(sprintf("`layout` lacks coordinates for %d node(s)",
                             length(missing)))
    }
    idx <- match(hg$nodes, as.character(layout$node))
    xy <- cbind(as.numeric(layout$x[idx]), as.numeric(layout$y[idx]))
  } else if (star) {
    # vertex ids, not names: a node and a hyperedge may share a label
    adjacency <- matrix(0, n + m, n + m,
                        dimnames = rep(list(paste0("v", seq_len(n + m))), 2L))
    adjacency[seq_len(n), n + seq_len(m)] <- inc
    adjacency <- adjacency + t(adjacency)
    xy <- .thg_layout_packed(adjacency, seed = seed,
                             pinned = c(centred, rep(FALSE, m)),
                             padding = padding)
  } else {
    layout <- match.arg(layout, c("spring", "circle", "fan"))
    projection <- as.matrix(.hg_projection(hg, type = "clique",
                                           weighted = FALSE, what = "matrix"))
    xy <- if (identical(layout, "fan")) {
      .thg_layout_fan(inc, centred)
    } else if (identical(layout, "spring")) {
      .thg_layout_packed((projection != 0) * 1, seed = seed, pinned = centred,
                         padding = padding)
    } else if (any(centred)) {
      # the centred nodes on a small inner ring, the rest on the outer ring
      .thg_ring(centred, radius = 0.25) + .thg_ring(!centred)
    } else {
      pos <- cograph::layout_circle(cograph::as_cograph(projection,
                                                        directed = FALSE))
      cbind(as.numeric(pos$x), as.numeric(pos$y))
    }
  }
  if (!star) {
    members <- sweep(inc, 2L, pmax(colSums(inc), 1), "/")
    xy <- rbind(xy, t(members) %*% xy)
  }
  lower <- apply(xy, 2L, min)
  span <- max(apply(xy, 2L, function(z) diff(range(z))))
  if (span < sqrt(.Machine$double.eps)) span <- 1
  xy <- sweep(xy, 2L, lower) / span
  list(
    nodes = data.frame(node = hg$nodes, x = xy[seq_len(n), 1L],
                       y = xy[seq_len(n), 2L], stringsAsFactors = FALSE),
    edges = data.frame(hyperedge = colnames(hg$incidence) %||%
                         paste0("h", seq_len(m)),
                       x = xy[n + seq_len(m), 1L], y = xy[n + seq_len(m), 2L],
                       stringsAsFactors = FALSE)
  )
}

# Force-directed placement, component by component. Fruchterman-Reingold
# repels every pair but attracts only along edges, so two disconnected
# components feel repulsion and nothing else: they drift apart for as long as
# the temperature allows, and because the frame is then scaled by its widest
# span, the islands set the scale and the connected structure is squeezed into
# a corner of it. Laying each component out on its own and packing the boxes
# afterwards keeps every component at its own natural size and spends the
# frame on structure instead of on empty space between islands. One component
# is the ordinary case and goes straight to the placement.
.thg_layout_packed <- function(adjacency, seed = 1L,
                               pinned = rep(FALSE, nrow(adjacency)),
                               padding = 0.045) {
  component <- .thg_components(adjacency)
  if (max(component) == 1L) {
    return(.thg_layout_fr(adjacency, seed = seed, pinned = pinned))
  }
  parts <- lapply(seq_len(max(component)), function(k) {
    keep <- component == k
    xy <- if (sum(keep) == 1L) {
      matrix(0, 1L, 2L)
    } else {
      .thg_layout_fr(adjacency[keep, keep, drop = FALSE], seed = seed,
                     pinned = pinned[keep])
    }
    sweep(xy, 2L, apply(xy, 2L, min))
  })
  size <- t(vapply(parts, function(p) apply(p, 2L, max), numeric(2L)))
  # The gap between components has to outrun the pebbles, whose reach is
  # `padding` of the finished extent -- but that extent is itself what the gap
  # sets, so the two are settled by iteration from one ideal edge length. It
  # converges from below: a wider gap only widens the extent sub-linearly.
  gap <- Reduce(function(g, pass) {
    extent <- max(apply(.thg_pack(parts, size, g, component), 2L,
                        function(z) diff(range(z))))
    max(1, 2.5 * padding * extent)
  }, seq_len(3L), init = 1)
  .thg_pack(parts, size, gap, component)
}

# Place the component layouts at their packed offsets and restore the original
# vertex order. `parts` is in component order, and each part holds its
# component's vertices in increasing original index, which is exactly how
# split() groups them.
.thg_pack <- function(parts, size, gap, component) {
  offset <- .thg_shelf_offsets(size, gap)
  stacked <- do.call(rbind, Map(function(p, k) sweep(p, 2L, offset[k, ], "+"),
                                parts, seq_along(parts)))
  rows <- unlist(split(seq_along(component), component), use.names = FALSE)
  stacked[.ho_order(rows), , drop = FALSE]
}

# Shelf packing of the component boxes into a roughly square frame: boxes are
# laid tallest first along a shelf until the next one would overrun the side
# of a square of the same total area, then a new shelf starts above. Shelves
# are centred horizontally and their boxes centred vertically, so the packing
# reads as one figure rather than a ragged staircase. A square frame is what
# makes coord_equal() spend the whole panel on the picture. Returns one (x, y)
# offset per box, in the order the boxes were given.
.thg_shelf_offsets <- function(size, gap) {
  wide <- size[, 1L] + gap
  high <- size[, 2L] + gap
  tall <- .ho_order(-high, -wide)
  target <- max(sqrt(sum(wide * high)), max(wide))
  # a running total is sequential by nature, so the shelf a box lands on is
  # carried forward by Reduce() rather than recomputed
  running <- Reduce(function(state, w) {
    if (state[["used"]] > 0 && state[["used"]] + w > target) {
      c(shelf = state[["shelf"]] + 1, used = w)
    } else {
      c(shelf = state[["shelf"]], used = state[["used"]] + w)
    }
  }, wide[tall], init = c(shelf = 1, used = 0), accumulate = TRUE)[-1L]
  shelf <- vapply(running, function(s) s[["shelf"]], numeric(1L))
  index <- match(shelf, .ho_sort(unique(shelf)))
  shelf_height <- vapply(split(high[tall], index), max, numeric(1L))
  left <- stats::ave(wide[tall], index, FUN = function(w) cumsum(w) - w)
  shelf_width <- stats::ave(wide[tall], index, FUN = sum)
  offset <- matrix(0, nrow(size), 2L)
  offset[tall, 1L] <- left + (target - shelf_width) / 2 + gap / 2
  offset[tall, 2L] <- cumsum(c(0, shelf_height))[index] +
    (shelf_height[index] - high[tall]) / 2 + gap / 2
  offset
}

# Distance beyond which two vertices stop repelling, in ideal edge lengths
# (k = 1 here, the layout being spread over an area of n). Unbounded
# repulsion leaves a weakly attached cluster no equilibrium: it is pushed by
# every vertex in the graph and pulled back by one edge, so it settles roughly
# n^(1/3) ideal lengths out and the hyperedge bridging it stretches across the
# page. Cutting repulsion off beyond a few ideal lengths is Fruchterman and
# Reingold's own grid variant, whose whole point is that distant pairs
# contribute nothing. On a core-plus-satellite fixture over 30 seeds, 2.5
# brought the satellite from 0.84 of the frame away to 0.70, widened the core
# from 0.31 of the frame to 0.43 and narrowed the bridging pebble from 0.43 to
# 0.37; it also left the fewest non-members inside a pebble of the values
# tried (0.20 per layout against 0.32 uncut). See tmp/measure_layout.R.
.thg_repulsion_cutoff <- 2.5

# Fruchterman-Reingold placement of an undirected 0/1 adjacency matrix. Every
# pair repels with force k^2 / d and every edge attracts with d^2 / k (k = 1),
# each vertex moving at most the current temperature, which cools linearly.
# One sweep is vectorised over all pairs; the sweeps run through Reduce().
# Chosen over cograph::layout_spring() because it keeps non-members out of
# the pebbles: on three test hypergraphs, 10 seeds each, it averaged 0.3, 0.3
# and 0 non-member nodes inside a pebble against 5, 1.8 and 10. The seed is
# scoped to this call; the caller's random stream is restored. `pinned`
# vertices are held on a small ring at the origin and never move; the rest of
# the layout is then wrapped around them by .thg_surround().
.thg_layout_fr <- function(adjacency, seed = 1L, n_iter = 500L,
                           pinned = rep(FALSE, nrow(adjacency)),
                           cutoff = .thg_repulsion_cutoff) {
  n <- nrow(adjacency)
  .ho_local_seed(seed)
  side <- sqrt(n)
  start <- list(x = stats::runif(n, -side / 2, side / 2),
                y = stats::runif(n, -side / 2, side / 2))
  hold <- .thg_ring(pinned, radius = side / 4)
  start$x[pinned] <- hold[pinned, 1L]
  start$y[pinned] <- hold[pinned, 2L]
  temperatures <- seq(side / 10, side / 1000, length.out = n_iter)
  sweep_once <- function(state, temperature) {
    dx <- outer(state$x, state$x, "-")
    dy <- outer(state$y, state$y, "-")
    d <- pmax(sqrt(dx^2 + dy^2), 0.01)
    # both forces divided by d, so multiplying by (dx, dy) gives the vector
    force <- (d < cutoff) / d^2 - adjacency * d
    diag(force) <- 0
    move_x <- rowSums(dx * force)
    move_y <- rowSums(dy * force)
    magnitude <- pmax(sqrt(move_x^2 + move_y^2), 1e-12)
    capped <- pmin(magnitude, temperature) * !pinned
    list(x = state$x + move_x / magnitude * capped,
         y = state$y + move_y / magnitude * capped)
  }
  placed <- Reduce(sweep_once, temperatures, start)
  xy <- cbind(placed$x, placed$y)
  if (any(pinned)) xy <- .thg_surround(xy, pinned)
  xy
}

# Wrap the free vertices around the pinned ring. Pinning alone holds the ring
# still but lets the rest settle on one side, which leaves the "centre" at the
# rim; gravity toward the ring did not fix that (2 of 10 layouts at strength
# 1). Instead each free vertex keeps its distance from the ring and its
# angular order, the angles are spread evenly around the full circle, and no
# free vertex sits closer than 1.5 times the ring's radius. The ring radius
# (a quarter of the layout side) and that floor gave the fewest non-members
# inside pebbles on two step-resolution hypergraphs; centring still costs
# some, because convex pebbles around the steps must cover the middle.
.thg_surround <- function(xy, pinned) {
  free <- !pinned
  angle <- atan2(xy[free, 2L], xy[free, 1L])
  ring_radius <- max(sqrt(rowSums(xy[pinned, , drop = FALSE]^2)),
                     sqrt(.Machine$double.eps))
  radius <- pmax(sqrt(xy[free, 1L]^2 + xy[free, 2L]^2), 1.5 * ring_radius)
  even <- min(angle) +
    2 * pi * (rank(angle, ties.method = "first") - 1) / sum(free)
  xy[free, 1L] <- radius * cos(even)
  xy[free, 2L] <- radius * sin(even)
  xy
}

# The fan layout: a layered drawing (Sugiyama, Tagawa & Toda 1981) whose
# layers are the number of hyperedges that hold a node. The nodes every set
# shares form the base row, and each layer above holds the nodes of fewer
# sets, on an arc around the base, so nested sets open upwards like a fan and
# the hull of a larger set reaches further from the base. Within a layer the
# nodes are ordered by the first principal coordinate (Gower 1966) of their
# rows of the incidence matrix, so that nodes held by the same sets sit side
# by side; ties go by name. Only hyperedges of two or more members count,
# those being the ones drawn as hulls. `centred` nodes are put in the base.
.thg_layout_fan <- function(inc, centred = rep(FALSE, nrow(inc))) {
  n <- nrow(inc)
  held <- inc[, colSums(inc) >= 2L, drop = FALSE] * 1
  degree <- rowSums(held)
  degree[centred] <- Inf
  layer <- match(degree, .ho_sort(unique(degree), decreasing = TRUE))
  principal <- if (n > 2L && ncol(held) > 0L) {
    jaccard <- as.matrix(stats::dist(held, method = "binary"))
    jaccard[is.na(jaccard)] <- 0
    stats::cmdscale(jaccard, k = 1L)[, 1L]
  } else {
    rep(0, n)
  }
  # cmdscale() returns NaN for a zero distance matrix
  principal[!is.finite(principal)] <- 0
  by_name <- rank(rownames(inc) %||% seq_len(n), ties.method = "first")
  base <- layer == 1L
  xy <- matrix(0, n, 2L)
  # the base row, side by side
  in_base <- which(base)[.ho_order(principal[base], by_name[base])]
  xy[in_base, 1L] <- 0.25 * (seq_along(in_base) - (length(in_base) + 1) / 2)
  # the other nodes on arcs above it: the layer sets the distance from the
  # base, the principal coordinate the direction, so that nodes of the same
  # sets point the same way and each set opens as a petal of the fan
  above <- which(!base)
  if (length(above)) {
    # the coordinate scaled to the fan's span, centred on the vertical
    pc <- principal[above]
    width <- diff(range(pc))
    turn <- if (width > 0) (pc - mean(range(pc))) / width else 0 * pc
    angle <- pi / 2 - pi * 0.8 * turn
    # nodes of one layer at least a fifth of pi apart, kept centred
    angle <- unsplit(lapply(split(seq_along(above), layer[above]), function(i) {
      o <- i[.ho_order(-angle[i], by_name[above][i])]
      gap <- pi / 5
      # walk down from the first angle, keeping each `gap` below the last
      spaced <- Reduce(function(prev, cur) min(cur, prev - gap), angle[o],
                       accumulate = TRUE)
      spaced <- spaced + (mean(angle[o]) - mean(spaced))
      out <- numeric(length(i))
      out[match(o, i)] <- spaced
      out
    }), layer[above])
    radius <- 0.45 * (layer[above] - 1)
    xy[above, 1L] <- 1.3 * radius * cos(angle)
    xy[above, 2L] <- radius * sin(angle)
  }
  xy
}

# Points evenly spaced on a circle for the flagged entries of `flag`, zero
# elsewhere: an n x 2 matrix, so rings for disjoint flags add up.
.thg_ring <- function(flag, radius = 1) {
  k <- sum(flag)
  angle <- 2 * pi * (seq_len(k) - 1) / max(k, 1L) + pi / 2
  out <- matrix(0, length(flag), 2L)
  if (k == 1L) return(out)
  out[flag, 1L] <- radius * cos(angle)
  out[flag, 2L] <- radius * sin(angle)
  out
}

# Node coordinates in [0, 1]^2 from a layout name or a user table.
.thg_layout <- function(hg, layout, seed) {
  .thg_positions(hg, layout, seed)$nodes
}

# A rounded hull: the convex hull of the member points each widened by a
# circle of `radius` (the Minkowski sum of the hull and a disc), traced as a
# closed polygon. Two members give a stadium, one member a disc.
.thg_hull <- function(x, y, radius, n_arc = 36L) {
  theta <- seq(0, 2 * pi, length.out = n_arc + 1L)[-1L]
  px <- as.vector(outer(x, radius * cos(theta), "+"))
  py <- as.vector(outer(y, radius * sin(theta), "+"))
  ring <- grDevices::chull(px, py)
  data.frame(x = px[ring], y = py[ring])
}

# A pebble: the rounded hull with its corners smoothed away. The outline is
# resampled evenly by arc length and read as one complex signal x + iy; each
# harmonic f is damped by exp(-(f / detail)^2 / 2). A Gaussian taper, unlike a
# hard cut-off, adds no ripple. Smoothing a convex curve keeps it convex but
# pulls its corners in, so the curve is then pushed out along its normal just
# far enough that every member keeps `clearance * radius` of room; for a convex
# curve that offset stays smooth and raises every inside distance by exactly
# the offset. `detail = Inf` returns the rounded hull unsmoothed.
.thg_pebble <- function(x, y, radius, detail, clearance = 0.6,
                        n_points = 256L) {
  ring <- .thg_hull(x, y, radius, n_arc = 48L)
  if (!is.finite(detail)) return(ring)
  closed_x <- c(ring$x, ring$x[1L])
  closed_y <- c(ring$y, ring$y[1L])
  arc <- c(0, cumsum(sqrt(diff(closed_x)^2 + diff(closed_y)^2)))
  at <- seq(0, arc[length(arc)], length.out = n_points + 1L)[-(n_points + 1L)]
  signal <- complex(real = stats::approx(arc, closed_x, at)$y,
                    imaginary = stats::approx(arc, closed_y, at)$y)
  half <- n_points %/% 2L
  freq <- c(0:half, -((half - 1L):1L))
  spectrum <- stats::fft(signal) * exp(-(freq / detail)^2 / 2)
  curve <- stats::fft(spectrum, inverse = TRUE) / n_points
  tangent <- stats::fft(spectrum * 1i * freq, inverse = TRUE) / n_points
  normal <- -1i * tangent / Mod(tangent)
  # Re(Conj(a) * b) is the dot product: orient the normals outward
  if (sum(Re(Conj(normal) * (curve - mean(curve)))) < 0) normal <- -normal
  members <- complex(real = x, imaginary = y)
  # sampled offsets are only nearly exact, so re-measure and push again, at
  # most three times (two suffice in practice); a pass with no deficit left
  # changes nothing
  curve <- Reduce(function(outline, pass) {
    deficit <- max(clearance * radius -
                     .thg_inside_distance(outline, normal, members))
    if (deficit <= 0) outline else outline + deficit * normal
  }, seq_len(3L), curve)
  data.frame(x = Re(curve), y = Im(curve))
}

# Signed distance from each point to a closed convex outline given as complex
# vertices with outward normals: positive inside, negative outside. The
# distance is to the outline's edges, not its vertices, which would overstate
# it.
.thg_inside_distance <- function(curve, normal, points) {
  start <- curve
  edge <- c(curve[-1L], curve[1L]) - start
  vapply(points, function(p) {
    along <- pmin(1, pmax(0, Re(Conj(edge) * (p - start)) / Mod(edge)^2))
    gap <- min(Mod(p - (start + along * edge)))
    if (all(Re(Conj(normal) * (p - curve)) <= 0)) gap else -gap
  }, numeric(1L))
}

# Is the point (px, py) inside the closed convex outline (x, y)? True when it
# lies on the same side of every edge, whichever way the outline winds.
.thg_in_convex <- function(x, y, px, py) {
  ex <- c(x[-1L], x[1L]) - x
  ey <- c(y[-1L], y[1L]) - y
  side <- ex * (py - y) - ey * (px - x)
  all(side >= 0) || all(side <= 0)
}

# One value per hyperedge from a selector: NULL, "size", an edge_data
# column, a named vector keyed by hyperedge, or a vector of length m.
.thg_edge_aesthetic <- function(hg, by, arg) {
  if (is.null(by)) return(NULL)
  edge_names <- colnames(hg$incidence)
  m <- hg$n_hyperedges
  if (is.character(by) && length(by) == 1L) {
    if (identical(by, "size")) return(lengths(hg$hyperedges))
    if (!is.null(hg$edge_data) && by %in% names(hg$edge_data)) {
      values <- hg$edge_data[[by]]
      return(values[match(edge_names, as.character(hg$edge_data$edge))])
    }
    # the hyperedge weights the printed table shows (the window counts)
    if (identical(by, "weight") && !is.null(hg$window_counts)) {
      return(as.numeric(hg$window_counts))
    }
    if (m != 1L) {
      .thg_bad_input(sprintf(
        "`%s` must be \"size\", \"weight\", a column of the edge metadata, or one value per hyperedge",
        arg
      ))
    }
  }
  if (!is.null(names(by))) {
    missing <- setdiff(edge_names, names(by))
    if (length(missing)) {
      .thg_bad_input(sprintf("`%s` has no value for %d hyperedge(s)", arg,
                             length(missing)))
    }
    return(unname(by[edge_names]))
  }
  if (length(by) != m) {
    .thg_bad_input(sprintf("`%s` must have one value per hyperedge (%d)", arg, m))
  }
  by
}

# Colours for a fill selector: a named palette over the levels of a
# discrete variable, or a ramp over the range of a numeric one.
.thg_fill_colours <- function(values) {
  if (is.numeric(values)) {
    # a hyperedge without a value (NA) is drawn grey, as the scale's
    # na.value draws it; the ramp spans the values that are present
    present <- !is.na(values)
    if (!any(present)) {
      return(list(colours = rep("#999999", length(values)), palette = NULL))
    }
    rng <- range(values[present])
    unit <- if (diff(rng) > 0) (values - rng[1L]) / diff(rng) else rep(0.5, length(values))
    ramp <- grDevices::colorRamp(.thg_okabe_ito_ramp())
    rgb <- ramp(unit[present])
    colours <- rep("#999999", length(values))
    colours[present] <- grDevices::rgb(rgb[, 1L], rgb[, 2L], rgb[, 3L],
                                       maxColorValue = 255)
    return(list(colours = colours, palette = NULL))
  }
  levels_fill <- if (is.factor(values)) levels(values) else
    .ho_sort(unique(as.character(values)))
  palette <- if (length(levels_fill) <= length(.thg_okabe_ito)) {
    .thg_okabe_ito[seq_along(levels_fill)]
  } else {
    grDevices::colorRampPalette(.thg_okabe_ito_ramp())(length(levels_fill))
  }
  names(palette) <- levels_fill
  list(colours = unname(palette[as.character(values)]), palette = palette)
}

# Default node-label size for a hull plot that names `n` nodes: 3.2 mm up
# to a dozen labels, then shrinking with sqrt(12 / n), the side of the area
# each label can claim on a fixed canvas, to a floor of 2.2 mm (about 6 pt).
.thg_label_size <- function(n) {
  min(3.2, max(2.2, 3.2 * sqrt(12 / max(n, 1))))
}

# The largest automatic node dot, in mm across.
.thg_max_dot <- 7

# The column of `edge_data` holding a frequency the package computed: the count of
# each frequent set, and how often a text hyperedge occurs. `NULL` otherwise, also
# for a column of the data called `count`.
.thg_count_column <- function(x) {
  computed <- isTRUE(x$params$source %in% c("clustered_sequences", "frame_sets",
                                            "topic_sets"))
  if (computed && "count" %in% names(x$edge_data)) return("count")
  if (inherits(x, "text_hypergraph") && "n" %in% names(x$edge_data)) "n"
}

# The columns of `edge_data` that hold a position in time, as the object knows
# them: the `start` and `end` a temporal hypergraph, a snapshot or an uncollapsed
# window hypergraph built itself, and the clock columns the call declared. Column
# names give no role.
.thg_clock_columns <- function(x) {
  built <- if (inherits(x, "net_temporal_hypergraph") ||
               !is.null(x$params$temporal_mode) ||
               (identical(x$params$source, "hypergraph_window") &&
                  isFALSE(x$params$collapse))) c("start", "end")
  unique(c(built, x$params$time, x$params$end))
}

.thg_linetypes <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")

#' Plot a hypergraph with hyperedges as pebbles
#'
#' Plots each hyperedge as a smooth, translucent shape enclosing its members.
#' The shape is constructed by expanding the convex hull of the members by
#' `padding` and smoothing its boundary. White outlines separate overlapping
#' hyperedges. Every member is guaranteed to lie inside its hyperedge's
#' boundary. Hyperedges with a single member are represented by their node
#' alone.
#'
#' The default layout positions the nodes and hyperedges together using the
#' bipartite star expansion. Giving each hyperedge its own position helps
#' separate overlapping hulls and provides a location for its label.
#' Hyperedges can be colored or assigned line types according to their size,
#' edge metadata or user-supplied values.
#'
#' By default, hyperedge colors and legend titles reflect frequencies
#' recorded when the hypergraph was constructed: the counts of frequent sets,
#' windows in a window hypergraph or occurrences of text hyperedges. Text
#' hypergraphs and frequent sets identified within several groups also display
#' a title box beside each hyperedge. Other numeric metadata columns are used
#' only when explicitly selected, for example
#' `plot(hg, color_by = "trials", titles = "trials", unit = "trials")`.
#' The `color_by`, `titles` and `unit` arguments override these defaults.
#'
#' Node labels are bold with a white halo. Legends appear below the plot,
#' with color bars measuring 2.5 cm per key and discrete legends containing
#' at most four keys per row. The plot margins (40, 130, 30 and 130 pt)
#' accommodate title boxes outside the hulls. To approximate the appearance
#' of earlier versions, use `alpha = 0.45` and `label_size = 3`.
#' Legend positions and margins can be changed by adding
#' [ggplot2::theme()] to the returned plot.
#'
#' When several hyperedges have identical member sets, as in a hypergraph
#' constructed from an event log, each distinct set is drawn once and
#' colored by its frequency. Nodes are sized according to the number of
#' hyperedges containing them. All hyperedges are drawn separately when
#' `titles`, `color_by`, `linetype_by`, `edge_labels`, `notes`, `dismantled`
#' or `node_groups` is used to specify individual hyperedge or node
#' properties.
#'
#' Disconnected components are laid out separately and packed into a roughly
#' square frame. This prevents the repulsion between disconnected components
#' in a force-directed layout from placing them excessively far apart and
#' reducing the space available for displaying their internal structure.
#' Each component retains its relative size within the packed layout.
#'
#' With `type = "storyline"`, ordered hyperedges, such as the windows of a
#' sequence created with `hypergraph_window(collapse = FALSE)`, are displayed
#' as a storyline. Each hyperedge occupies a column, and the most frequent
#' nodes are represented by lines that converge at their shared hyperedges.
#' Columns follow the stored hyperedge order unless `sort_by` is supplied.
#' The layout follows that of [plot.net_temporal_hypergraph()].
#' This view accepts `sort_by`, `edge_labels` and the storyline options
#' supplied through `...`. Use `edge_labels = FALSE` to hide column names.
#'
#' With `type = "incidence"`, the incidence matrix is displayed as an
#' UpSet-style plot. Rows represent nodes, columns represent hyperedges,
#' and vertical bars connect the members of each hyperedge. Rows are ordered
#' by decreasing hyperdegree, which is also shown by a bar to the right of
#' each row. Columns are ordered by `sort_by`, when supplied, and then by
#' their highest member row, bringing hyperedges that share the most
#' frequent nodes together.
#'
#' For counted sets (`group`, `top` or `min_share`), the bar above each
#' column shows the number of hyperedges represented by the set (such as
#' steps or sessions). Columns are ordered by this count unless `sort_by`
#' is supplied. When sets are counted within several groups, the bars show
#' each set's share of its group, allowing comparison between groups of
#' different sizes. For other hypergraphs, the bars show hyperedge sizes
#' when these vary.
#'
#' Empty incidence matrix cells are represented by gray points when the
#' matrix contains at most 20,000 cells. Every hyperedge occupies a separate
#' column, including repeated member sets. The figure grows linearly with
#' the number of hyperedges, providing an alternative when overlapping
#' hulls become difficult to distinguish. This view accepts `color_by`,
#' `legend_title`, `labels`, `edge_labels` (the column names), `label_size` and
#' `edge_label_size`. Discrete values of `color_by` are distinguished by
#' both color and point shape. Row and column label sizes are specified
#' in mm and default to 8 and 7 pt, respectively.
#'
#' @param x A `net_hg` object containing at least one hyperedge with two or
#'   more members. Use [hg_subset()] to select a portion of a large
#'   hypergraph before plotting.
#' @param layout Layout algorithm: one of `"bipartite"`, `"spring"`,
#'   `"circle"` or `"fan"`, or a data frame containing `node`, `x` and `y`
#'   columns.
#'
#'   `"bipartite"` (default) applies the Fruchterman-Reingold algorithm to
#'   the star expansion, positioning nodes and hyperedges together.
#'   `"spring"` applies the same algorithm to the clique projection.
#'   Both force-directed layouts position disconnected components separately
#'   before packing them into a common frame.
#'
#'   `"fan"` provides a layered layout for nested sets. Nodes belonging to
#'   the largest number of sets form the bottom row, with successive rows
#'   containing nodes belonging to fewer sets. Each node's direction from
#'   the base is determined by its first principal coordinate computed from
#'   the sets containing it, so each set extends upward like a petal.
#'   Nodes specified by `center` are included in the bottom row.
#'
#'   A data frame supplies fixed node coordinates, allowing the same layout
#'   to be reused across plots. Hyperedges are positioned at the centroids
#'   of their members, and the supplied coordinates are used unchanged.
#' @param center Character vector of node names to place at the center of
#'   the layout, such as outcome states shared by all hyperedges. In the
#'   `"bipartite"` and `"spring"` layouts, these nodes are fixed on a small
#'   central ring while the remaining nodes are arranged around them.
#'   In the `"circle"` layout, they are placed inside the ring of the
#'   remaining nodes. Names absent from the hypergraph are ignored, allowing
#'   the same vector to be used with several subsets. An error is raised
#'   if none of the names matches a node. `NULL` (default) leaves all node
#'   positions unconstrained. Ignored when `layout` is a data frame.
#' @param seed A whole number that seeds the force-directed layouts
#'   (default `1`), so that the same hypergraph is plotted the same way
#'   each time. Another value gives another arrangement of the nodes. The
#'   caller's random number stream is restored on exit.
#' @param color_by Variable determining hyperedge colors. One of:
#'
#'   - `NULL` (default): use the recorded frequencies of frequent sets,
#'     text hyperedges or windows created by [hypergraph_window()], as
#'     described above. Otherwise, use a single color.
#'   - `"size"`: hyperedge cardinality, with a separate Okabe-Ito color
#'     for each size.
#'   - `"weight"`: hyperedge weights from [hypergraph_window()], representing
#'     the number of windows associated with each hyperedge.
#'   - The name of a column in `x$edge_data`.
#'   - A vector named by hyperedge, or a vector containing one value per
#'     hyperedge.
#'
#'   Character and factor values use the Okabe-Ito palette. Numeric values
#'   use a sequential color scale derived from that palette. Hyperedges
#'   with missing values are colored gray.
#' @param linetype_by Variable determining the line types of hyperedge
#'   outlines, specified in the same way as `color_by`. Discrete variables
#'   receive a separate line type for each value. Numeric values are ranked
#'   in decreasing order and assigned solid, dashed, dotted, dot-dashed,
#'   long-dashed and two-dashed lines, respectively. If there are more than
#'   six distinct values, ranks are divided into six classes. No separate
#'   line type legend is displayed for numeric values, as the values are
#'   shown by the color scale.
#' @param dismantled Logical. If `TRUE`, draw each hyperedge in a separate
#'   panel using [cograph::plot_simplicial()], rather than overlaying all
#'   hulls in one plot. Nodes are arranged in a circle, with a shape
#'   enclosing the members of the selected hyperedge. Panel titles identify
#'   the members, and panels for counted sets are ordered by their counts.
#'   The default is `FALSE`. The `edge_labels` argument does not apply.
#' @param ncol Number of columns in the panel grid when
#'   `dismantled = TRUE`. Defaults to a roughly square arrangement.
#' @param edge_labels Hyperedge labels. For storyline plots, column names
#'   are displayed by default; use `FALSE` to hide them. For other views,
#'   use `FALSE` (default) to omit labels, `TRUE` to display hyperedge names,
#'   or a vector named by hyperedge to supply custom labels.
#'
#'   In the bipartite layout, labels appear at the positions of their
#'   hyperedges. In projection layouts, labels are placed just beyond the
#'   member farthest from the center, away from overlapping hulls.
#' @param edge_label_size Text size of hyperedge labels (default `3`).
#'   For dismantled plots with long panel titles, reduce `ncol` to provide
#'   more space for the titles.
#' @param labels Node labels: `TRUE` (default) displays node names, `FALSE`
#'   omits them, and a character vector named by node supplies custom
#'   labels.
#' @param label_size Node label size in mm. With `NULL` (default), the size
#'   depends on the number of labeled nodes, `n`: `3.2` for up to 12
#'   labels, and `3.2 * sqrt(12 / n)` thereafter, subject to a minimum of
#'   `2.2`, reached at 25 labels. This scales the text size according to
#'   the area available per label. A supplied numeric value is used
#'   unchanged. For `type = "incidence"`, this argument controls row label
#'   size.
#' @param node_size Size of node points (default `2.5`).
#' @param detail Amount of boundary detail retained during hull smoothing,
#'   expressed as the width, in harmonics, of the Gaussian low-pass filter
#'   applied to the outline. The default (`5`) produces rounded, tapering
#'   shapes. Smaller values, such as `3`, produce rounder shapes; larger
#'   values, such as `8`, more closely follow the member positions.
#'   Use `Inf` to draw the rounded hull without smoothing.
#' @param outline Hyperedge outline color. The default, `"white"`, separates
#'   overlapping hyperedges with white borders. When `linetype_by` is
#'   supplied, the default is translucent dark gray to make the different
#'   line types visible. Use `"fill"` to match each outline to its hyperedge's
#'   fill color, preferably with a lower `alpha` such as `0.15`.
#'   Other color specifications are used unchanged.
#' @param alpha Fill opacity (default `0.5`). Outlines are not affected by
#'   this argument.
#' @param linewidth Width of hyperedge outlines (default `1.1`, or `0.3`
#'   when `linetype_by` is supplied).
#' @param padding Margin around hyperedge members, expressed as a fraction
#'   of the layout extent (default `0.045`). Also determines the separation
#'   between packed components, preventing their hulls from touching and
#'   suggesting shared membership where none exists.
#' @param legend_title Title of the color legend. Defaults to the name
#'   of the variable specified by `color_by`.
#' @param node_sizes Numeric values determining node sizes, such as node
#'   occurrence counts. Supply either a numeric vector named by node or
#'   a data frame containing node names and their associated values.
#'
#'   If the data frame contains columns named `node` and `value`, these
#'   are used. Otherwise, it must contain one character or factor column
#'   identifying nodes and one numeric column containing values. For example,
#'   `data.frame(state, trials)` can be used without renaming its columns.
#'   Every node in the hypergraph must have a non-negative value. Names
#'   absent from the hypergraph are ignored, allowing the same input to be
#'   used with several subsets created by [hg_subset()].
#'
#'   Without `direction`, nodes are drawn as points whose areas are scaled
#'   using [ggplot2::scale_size_area()], with a maximum size of 7 mm.
#'   A size legend is displayed, and node labels appear above the points.
#'
#'   With `direction`, nodes are drawn as circles in data coordinates using
#'   a fixed 1:1 aspect ratio. The largest circle has a radius of 4% of
#'   the layout extent. The minimum radius is 30% of the largest radius
#'   to keep nodes with small values visible. A caption explains the
#'   meaning of the circle areas and directional markers.
#'
#'   `NULL` (default) draws nodes as ordinary points.
#' @param direction Weighted transitions used to indicate the most frequent
#'   successor of each node. Supply a data frame containing `from`, `to`
#'   and a numeric weight column. The weight column must be named `weight`
#'   or be the only other numeric column, such as `trials`. Weights
#'   represent how often `to` follows `from`; weights for repeated pairs
#'   are summed.
#'
#'   Each node receives a triangular marker pointing towards its successor
#'   with the largest weight, excluding self-transitions. Ties are resolved
#'   by node name. Nodes without a successor other than themselves receive
#'   no marker. Rows referring to nodes absent from the hypergraph are
#'   ignored. Requires `node_sizes`.
#' @param arrow_style Appearance of directional markers. `"inside"`
#'   (default) draws a triangle inscribed within the node circle, with
#'   its apex on the circumference facing the successor. `"outside"`
#'   extends the circle into a pointed tip beyond its circumference.
#'   If an outside marker points upward, the node label is placed below
#'   the circle.
#' @param node_groups Group assignments used to distinguish nodes by color
#'   and shape. Supply a fitted object from [hg_communities()], [hg_mmsbm()]
#'   or [hg_topics()], a result from [hg_cluster()] or [hg_classify()], or
#'   a data frame containing a `node` column and a `community`, `cluster`,
#'   `predicted`, `topic`, `block` or `label` column. Group assignments are
#'   interpreted in the same way as by [hg_agreement()].
#'
#'   Groups, taken in the natural order of their labels, receive the
#'   Okabe-Ito colors and a separate point shape. Unassigned nodes are drawn as small
#'   gray points. Unless `color_by` is supplied, all hulls are colored
#'   gray to emphasize the node groups. `NULL` (default) draws all nodes
#'   in the same style.
#'
#'   Cannot be combined with `node_sizes`, `direction`, `transitions`,
#'   `dismantled = TRUE` or `outline = "fill"`. Such combinations raise
#'   `hypergraphs_bad_input`.
#' @param node_fill Fill color of node circles when both `node_sizes`
#'   and `direction` are supplied (default black).
#' @param arrow_fill Fill color of the directional markers.
#'   `NULL` (default) uses dark slate (`"#1F3A44"`) for
#'   `arrow_style = "inside"` and `node_fill` for
#'   `arrow_style = "outside"`.
#' @param transitions Weighted transitions to display as curved arrows
#'   between nodes. Supply a data frame containing `from`, `to` and a
#'   weight column, interpreted in the same way as `direction`. Arrow
#'   widths vary according to transition weights. Self-transitions are
#'   represented by small loops below the corresponding nodes. Rows
#'   referring to nodes absent from the hypergraph are ignored.
#'
#'   If `unit` is supplied, the line width legend is titled with the
#'   capitalized unit followed by "making the transition". Otherwise, the
#'   title is "Transition weight".
#' @param size_title Description of the quantity represented by node area,
#'   for example `"trials with the event"`. Used as the point size legend
#'   title and in the caption following "Circle area: ".
#'   With `NULL` (default), the description is the unit followed by
#'   "with the event", if a unit is available. Otherwise, the caption
#'   indicates that circle area is proportional to the event value.
#' @param titles Title boxes displayed beside hyperedges, just outside
#'   their hulls on the side facing away from the center of the plot.
#'
#'   - `NULL` (default): display the recorded counts for the hypergraphs
#'     described above, except when `dismantled = TRUE`. Otherwise, omit
#'     title boxes.
#'   - `FALSE`: omit title boxes.
#'   - `TRUE`: display hyperedge names.
#'   - A numeric variable specified in the same way as `color_by`: display
#'     hyperedge names and a second line containing the corresponding value
#'     and `unit`, for example "3,667 trials". Supply an edge metadata
#'     column name, a vector named by hyperedge or a vector containing one
#'     value per hyperedge.
#'
#'   For singleton hyperedges, title boxes are placed beside their nodes.
#'   Boxes are positioned in decreasing order of value, with ties resolved
#'   by hyperedge name. A box that would overlap a previously placed box
#'   is moved below it.
#' @param title_prefix Character string prepended to each hyperedge name
#'   in its title box, for example `"Mostly "`. Defaults to `""`.
#' @param notes Additional text displayed on a separate line in selected
#'   title boxes. Supply a character vector named by hyperedge or a data
#'   frame with a `note` column and hyperedge names in a `hyperedge`,
#'   `edge` or `group` column. Hyperedges without an associated note receive
#'   no additional text. Names absent from the hypergraph are ignored.
#'   Requires `titles`.
#' @param unit Character string identifying the quantity counted, such
#'   as `"trials"` or `"steps"`. Used in the color legend title
#'   (capitalized, unless `legend_title` is supplied), after numeric values
#'   in title boxes, and in descriptions of node areas and transition
#'   weights.
#'
#'   `NULL` (default) uses the unit recorded in the hypergraph, such as
#'   `"sequences"` for a [hypergraph_membership()] object constructed from
#'   a clustering. If no unit is recorded, generic descriptions are used.
#' @param pieces Arrangement of disconnected components in the bipartite
#'   layout. `"packed"` (default) lays out each component separately and
#'   packs the components into a square frame, allocating space in
#'   proportion to their sizes. `"row"` lays out each component in its
#'   own frame as if it were plotted separately, then arranges the frames
#'   horizontally at intervals of 1.4 frame widths. Components are ordered
#'   according to their most prominent hyperedges (see `titles`). A
#'   component containing a single node is centered within its frame.
#'   This argument applies only to the bipartite layout. Using `"row"`
#'   with another layout raises an error.
#' @param title_gap Distance between each title box and its hyperedge's
#'   hull, in layout coordinates. The layout spans 0 to 1.
#'   Defaults to `0.06`.
#' @param group Character string selecting a single group from the hyperedges'
#'   `group` attribute, for example `"Cluster 1"` in a
#'   [hypergraph_membership()] object constructed from clustered sequences.
#'   Only hyperedges in the selected group and their members are plotted.
#'   A hypergraph of counted sets containing only one group is displayed
#'   as that group without explicitly supplying this argument.
#'
#'   For clustered sequences, nodes are sized by the number of sequences
#'   in the selected group containing them, unless `node_sizes` is
#'   supplied. Each set is labeled by the states it contains in addition
#'   to those common to all displayed sets. The common states are listed
#'   in the subtitle. The plot title identifies the group and its number
#'   of sequences, `titles` defaults to `FALSE`, and legends are stacked.
#'
#'   An unknown group name, or a hypergraph without a `group` attribute,
#'   raises `hypergraphs_bad_input`. `NULL` (default) plots all hyperedges.
#' @param type Plot type. One of `"hulls"` (default), which draws enclosing
#'   shapes around hyperedge members; `"incidence"`, which displays the
#'   incidence matrix; or `"storyline"`, which displays ordered hyperedges
#'   as columns and nodes as lines. See Details.
#' @param sort_by Variable determining column order in incidence and
#'   storyline plots. For incidence plots, supply one of the following:
#'
#'   - `NULL` (default): order by the highest member row and then by
#'     hyperedge name, or by frequency for counted sets as described above.
#'   - `"size"`: order by hyperedge size.
#'   - The name of an edge metadata column, such as a date.
#'   - A vector named by hyperedge, or a vector containing one value per
#'     hyperedge.
#'
#'   Numeric values are sorted in decreasing order, as in [hg_get()].
#'   Dates, character values and time variables are sorted in increasing
#'   order. Time variables include the `start` and `end` times of temporal
#'   hypergraphs and snapshots, and columns declared as `time` or `end`.
#'   Ties are resolved using the default ordering.
#'
#'   For storyline plots, supplied values are always sorted in increasing
#'   order. `NULL` retains the stored hyperedge order.
#' @param ... Additional named arguments for `type = "storyline"`.
#'   No additional arguments are accepted for hull or incidence plots.
#'
#'   **Storylines**
#'   \describe{
#'     \item{`top`}{Number of nodes to display, selected by decreasing
#'       hyperdegree (default `8`). Use `NULL` to display all nodes.}
#'     \item{`point_size`}{Size of the membership points (default `2.5`).}
#'     \item{`spacing`}{Spacing between neighboring node lines.
#'       `"even"` (default) separates lines by one row.
#'       `"strength"` reduces the separation between nodes that share
#'       more hyperedges, with a minimum separation of 0.35 rows for
#'       the strongest overlap. Node order remains unchanged.}
#'     \item{`width_by`}{Variable determining node line widths.
#'       `NULL` (default) uses equal widths. `"degree"` scales line widths
#'       according to the number of hyperedges containing each node
#'       and displays a legend.}
#'   }
#' @return A `ggplot` object. When `dismantled = TRUE`, the plot is drawn
#'   and the panels are returned invisibly as a gtable if gridExtra is
#'   available, or as a list of `ggplot` objects otherwise. Each displayed
#'   hyperedge containing at least two members receives a separate panel.
#'
#'   When both `node_sizes` and `direction` are supplied, nodes are
#'   represented by polygon layers in data coordinates, with a caption
#'   identifying the quantities represented by circle areas and directional
#'   markers. When only `node_sizes` is supplied, nodes are represented by
#'   points with a size legend. Title boxes, when present, form the final
#'   plot layer.
#' @section Conditions:
#' Raises `hypergraphs_bad_input` in the following cases:
#'
#' - An invalid selector or layout.
#' - An invalid value of `alpha`, `padding`, `linewidth`, `node_size`,
#'   `detail`, `outline`, `dismantled`, `ncol` or `seed`.
#' - An unsupported argument.
#' - A `node_sizes` specification with missing nodes or negative values.
#' - A `direction` or `transitions` data frame without `from`, `to` and
#'   a non-negative numeric weight column.
#' - `direction` supplied without `node_sizes`.
#' - Non-numeric values supplied through a selector in `titles`.
#' - `notes` supplied without titles.
#' - An invalid value of `unit`, `title_prefix` or `title_gap`.
#' - `pieces = "row"` combined with a layout other than `"bipartite"`.
#' - Node overlays or titles combined with `dismantled = TRUE`.
#' - Hull-specific arguments other than those listed in Details supplied
#'   with `type = "incidence"`.
#' - `sort_by` supplied with `type = "hulls"`.
#' @examples
#' dat <- data.frame(
#'   member = c("a", "b", "c", "b", "c", "d", "d", "e", "f"),
#'   event = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3", "e4")
#' )
#' hg <- hypergraph_membership(dat, node = "member", hyperedge = "event")
#' plot(hg, color_by = "size", edge_labels = TRUE)
#' plot(hg, detail = Inf, outline = "fill", alpha = 0.15)
#' plot(hg, center = c("b", "c"))
#' plot(hg, dismantled = TRUE)
#' plot(hg, type = "incidence", edge_labels = TRUE)
#'
#' # the windows of one sequence, in order, as a storyline
#' steps <- list(c("plan", "monitor", "discuss", "plan", "adapt", "monitor",
#'                 "discuss", "consensus"))
#' windows <- hypergraph_window(steps, window = 3, collapse = FALSE)
#' plot(windows, type = "storyline", top = NULL)
#'
#' # tribunals in claims against Argentina, one column per tribunal by date
#' tribunals <- hypergraph_membership(icsid_tribunals, node = "arbitrator",
#'                               hyperedge = "case")
#' argentina <- hg_subset(tribunals,
#'                        where = list(respondent = "Argentine Republic"),
#'                        component = "largest")
#' plot(argentina, type = "incidence", color_by = "economic_sector",
#'      sort_by = "constituted")
#'
#' # disconnected pieces are laid out separately and packed
#' apart <- hypergraph_membership(
#'   data.frame(member = c("a", "b", "c", "b", "c", "d", "x", "y", "z"),
#'              event = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3", "e3")),
#'   node = "member", hyperedge = "event"
#' )
#' plot(apart, color_by = "size")
#'
#' # circles sized by how often each node occurs, pointing where it goes next
#' counts <- c(a = 40, b = 25, c = 12, d = 30, e = 5, f = 2)
#' moves <- data.frame(from = c("a", "b", "c", "d", "d", "e"),
#'                     to = c("b", "c", "a", "e", "b", "f"),
#'                     weight = c(20, 9, 4, 8, 3, 1))
#' plot(hg, node_sizes = counts, direction = moves,
#'      size_title = "occurrences of the node")
#' plot(hg, node_sizes = counts, direction = moves, transitions = moves,
#'      arrow_style = "outside")
#'
#' # groups of events with their trial counts: named, the count colors the
#' # pebbles and writes a title box per group; points sized by how many trials
#' # contain each event
#' members <- data.frame(
#'   group = c("Hint", "Hint", "Hint", "Question", "Question", "Question"),
#'   state = c("Wrong", "Hint", "Retry", "Wrong", "Question", "Retry"),
#'   trials = c(120, 120, 120, 80, 80, 80)
#' )
#' trial_groups <- hypergraph_membership(members, node = "state",
#'                                       hyperedge = "group")
#' event_trials <- data.frame(state = c("Wrong", "Hint", "Question", "Retry"),
#'                            trials = c(200, 120, 80, 190))
#' plot(trial_groups, color_by = "trials", titles = "trials", unit = "trials",
#'      node_sizes = event_trials)
#' @export
plot.net_hg <- function(x, layout = c("bipartite", "spring", "circle", "fan"),
                                center = NULL, seed = 1L, color_by = NULL,
                                linetype_by = NULL,
                                labels = TRUE, label_size = NULL,
                                edge_labels = FALSE, edge_label_size = 3,
                                dismantled = FALSE, ncol = NULL,
                                node_size = 2.5, detail = 5,
                                outline = "white", alpha = 0.5,
                                linewidth = 1.1, padding = 0.045,
                                legend_title = NULL, node_sizes = NULL,
                                direction = NULL,
                                arrow_style = c("inside", "outside"),
                                node_fill = "#000000", arrow_fill = NULL,
                                transitions = NULL, size_title = NULL,
                                titles = NULL, title_prefix = "",
                                notes = NULL, unit = NULL, pieces = NULL,
                                title_gap = 0.06, group = NULL,
                                node_groups = NULL,
                                type = c("hulls", "incidence", "storyline"),
                                sort_by = NULL, ...) {
  .thg_check_hg(x)
  type <- match.arg(type)
  if (identical(type, "storyline")) {
    not_storyline <- c("layout", "center", "seed", "color_by", "linetype_by",
                       "labels", "label_size", "edge_label_size",
                       "dismantled", "ncol", "node_size", "detail",
                       "outline", "alpha", "linewidth", "padding",
                       "legend_title", "node_sizes", "direction",
                       "arrow_style", "node_fill", "arrow_fill",
                       "transitions", "size_title", "titles",
                       "title_prefix", "notes", "unit", "pieces",
                       "title_gap", "group", "node_groups")
    dots <- list(...)
    dot_names <- names(dots) %||% rep("", length(dots))
    refused <- c(intersect(names(match.call())[-1L], not_storyline),
                 setdiff(dot_names[nzchar(dot_names)],
                         c("top", "spacing", "width_by", "point_size")))
    if (any(!nzchar(dot_names))) refused <- c(refused, "unnamed arguments")
    if (length(refused)) {
      .thg_bad_input(sprintf("%s: not used by `type = \"storyline\"`",
                             paste0("`", refused, "`", collapse = ", ")))
    }
    return(do.call(.thg_plot_storyline_hg,
                   # a storyline names its columns unless told not to
                   c(list(x, sort_by = sort_by,
                          edge_labels = missing(edge_labels) || !isFALSE(edge_labels)),
                     dots)))
  }
  if (identical(type, "incidence")) {
    hull_only <- c("layout", "center", "seed", "linetype_by", "dismantled",
                   "ncol", "node_size", "detail", "outline", "alpha",
                   "linewidth", "padding", "node_sizes", "direction",
                   "arrow_style", "node_fill", "arrow_fill", "transitions",
                   "size_title", "titles", "title_prefix", "notes", "unit",
                   "pieces", "title_gap", "group", "node_groups")
    given <- intersect(names(match.call())[-1L], hull_only)
    if (length(given)) {
      .thg_bad_input(sprintf("%s applies only to `type = \"hulls\"`",
                             paste0("`", given, "`", collapse = ", ")))
    }
    .ho_no_dots(..., .for = "plot() of a hypergraph with `type = \"incidence\"`")
    return(.thg_plot_incidence(
      x, color_by = color_by, sort_by = sort_by, labels = labels,
      edge_labels = edge_labels,
      label_size = label_size,
      edge_label_size = if (missing(edge_label_size)) NULL else edge_label_size,
      legend_title = legend_title
    ))
  }
  if (!is.null(sort_by)) {
    .thg_bad_input("`sort_by` applies only to `type = \"incidence\"`")
  }
  .ho_no_dots(..., .for = "plot() of a hypergraph with `type = \"hulls\"`")
  # repeated member sets are drawn once each, as the distinct sets of all the
  # hyperedges coloured by their number of copies, unless the call styles or
  # labels the hyperedges one by one
  # node_groups counts too: the distinct-set view sizes the nodes by their
  # copies, and sized nodes cannot carry the group shapes
  per_hyperedge <- !is.null(titles) || !is.null(color_by) ||
    !is.null(linetype_by) || !isFALSE(edge_labels) || !is.null(notes) ||
    isTRUE(dismantled) || !is.null(node_groups)
  if (!per_hyperedge && is.null(x$group_sizes) && x$n_hyperedges > 1L &&
      anyDuplicated(lapply(x$hyperedges, .ho_sort))) {
    x <- .thg_distinct_sets(x)
  }
  # a hypergraph of counted sets with one group is drawn as that group
  if (is.null(group) && !is.null(x$state_counts) &&
      length(unique(x$group_sizes$group)) == 1L) {
    group <- x$group_sizes$group[1L]
  }
  group_title <- NULL
  if (!is.null(group)) {
    selected <- .thg_select_group(x, group)
    x <- selected$hypergraph
    # the automatic sizes are left out of the panels of a dismantled view
    if (!isTRUE(dismantled)) node_sizes <- node_sizes %||% selected$node_sizes
    # one group's sets are told apart by their members and the subtitle, as
    # in a table of the group's sets; title boxes would crowd the pebbles
    titles <- titles %||% FALSE
    group_title <- selected[c("title", "subtitle")]
  }
  arrow_style <- match.arg(arrow_style)
  explicit_pieces <- !is.null(pieces)
  pieces <- match.arg(pieces %||% "packed", c("packed", "row"))
  .ho_check_number(alpha, "alpha", min = 0, max = 1)
  if (alpha <= 0) .thg_bad_input("`alpha` must be a number in (0, 1]")
  .ho_check_number(padding, "padding", min = 0)
  if (padding <= 0) .thg_bad_input("`padding` must be a positive finite number")
  .ho_check_number(linewidth, "linewidth", min = 0)
  .ho_check_number(node_size, "node_size", min = 0)
  if (!is.numeric(detail) || length(detail) != 1L || is.na(detail) ||
      detail <= 0) {
    .thg_bad_input("`detail` must be a positive number (Inf for no smoothing)")
  }
  # white seams hide a dash pattern: line types are drawn dark by default
  if (missing(outline) && !is.null(linetype_by)) {
    outline <- grDevices::adjustcolor("#333333", alpha.f = 0.55)
  }
  # a dark patterned outline reads at half the width of a white seam
  if (missing(linewidth) && !is.null(linetype_by)) linewidth <- 0.3
  if (!identical(outline, "fill")) {
    .thg_check_string(outline, "outline", colour = TRUE)
  }
  if (!is.logical(dismantled) || length(dismantled) != 1L || is.na(dismantled)) {
    .thg_bad_input("`dismantled` must be TRUE or FALSE")
  }
  if (!is.null(ncol)) ncol <- .ho_check_count(ncol, "ncol")
  .ho_check_seed(seed)
  if (x$n_nodes == 0L) .thg_bad_input("the hypergraph has no nodes to draw")
  drawable <- lengths(x$hyperedges) >= 2L
  if (!any(drawable)) {
    .thg_bad_input("nothing to draw: no hyperedge has two or more members")
  }
  if (isTRUE(dismantled) && !isFALSE(edge_labels)) {
    .thg_bad_input(
      "`edge_labels` does not apply when `dismantled = TRUE`: each panel is already titled with its hyperedge name"
    )
  }
  if (!is.data.frame(layout)) layout <- match.arg(layout)
  overlaid <- !is.null(node_sizes) || !is.null(direction) ||
    !is.null(transitions)
  if (isTRUE(dismantled) && overlaid) {
    .thg_bad_input(
      "`node_sizes`, `direction` and `transitions` do not apply when `dismantled = TRUE`"
    )
  }
  if (!is.null(direction) && is.null(node_sizes)) {
    .thg_bad_input("`direction` needs `node_sizes`: the triangles sit inside the circles")
  }
  if (!is.null(node_groups) && (overlaid || isTRUE(dismantled) ||
                                identical(outline, "fill"))) {
    .thg_bad_input(paste0(
      "`node_groups` colors the node points and does not combine with ",
      "`node_sizes`, `direction`, `transitions`, `dismantled = TRUE` or ",
      "`outline = \"fill\"`"))
  }
  .thg_check_string(node_fill, "node_fill", colour = TRUE)
  .thg_check_string(arrow_fill, "arrow_fill", null_ok = TRUE, colour = TRUE)
  .thg_check_string(size_title, "size_title", null_ok = TRUE)
  # what a node is called in the size legend: an event, or a topic for the
  # topic combinations of a topic model
  item <- x$params$item %||% "event"
  .thg_check_string(unit, "unit", null_ok = TRUE)
  .thg_check_string(title_prefix, "title_prefix")
  if (!is.numeric(title_gap) || length(title_gap) != 1L || !is.finite(title_gap) ||
      title_gap < 0) {
    .thg_bad_input("`title_gap` must be one non-negative number")
  }
  # The frequency of each hyperedge is what the pebbles show unless the call says
  # otherwise, when the package computed it: it colours them, writes the title
  # boxes and names the unit. One count on every hyperedge tells them apart no
  # better than none and is never chosen. A numeric column of the data is shown
  # only when the call names it: whether it is a count or an identifier cannot be
  # read from its values or its name.
  computed <- .thg_count_column(x)
  count <- if (!is.null(computed) && length(unique(x$edge_data[[computed]])) > 1L) computed
  # a window hypergraph is coloured by its window counts, without title boxes
  if (is.null(count) && !is.null(x$window_counts) &&
      length(unique(x$window_counts)) > 1L) {
    color_by <- color_by %||% "weight"
    unit <- unit %||% "windows"
  }
  color_by <- color_by %||% count
  unit <- unit %||% x$params$unit %||% count
  titles <- titles %||% (if (is.null(count) || isTRUE(dismantled)) FALSE else count)
  titled <- !isFALSE(titles)
  if (!is.null(notes) && !titled) {
    .thg_bad_input("`notes` are written into the title boxes: give `titles` too")
  }
  if (isTRUE(dismantled) && titled) {
    .thg_bad_input("`titles` do not apply when `dismantled = TRUE`: each panel is already titled with its hyperedge name")
  }
  title_values <- if (is.logical(titles) && length(titles) == 1L && !is.na(titles)) {
    NULL
  } else {
    values <- .thg_edge_aesthetic(x, titles, "titles")
    if (!is.numeric(values) || any(!is.finite(values))) {
      .thg_bad_input("`titles` must be TRUE, FALSE or a selector of finite numbers (a count per hyperedge)")
    }
    values
  }
  title_notes <- if (is.null(notes)) NULL else
    .thg_keyed_values(notes, colnames(x$incidence), "notes",
                      key_columns = c("hyperedge", "edge", "group"),
                      value_column = "note", type = "character")
  if (explicit_pieces && identical(pieces, "row") &&
      !identical(layout, "bipartite")) {
    .thg_bad_input("`pieces = \"row\"` applies to the bipartite layout only")
  }
  node_value <- if (is.null(node_sizes)) NULL else
    .thg_keyed_values(node_sizes, x$nodes, "node_sizes", key_columns = "node",
                      value_column = "value")
  direction <- if (is.null(direction)) NULL else
    .thg_move_table(direction, "direction", x$nodes)
  transitions <- if (is.null(transitions)) NULL else
    .thg_move_table(transitions, "transitions", x$nodes)
  if (!is.null(center)) {
    if (!is.character(center) || anyNA(center)) {
      .thg_bad_input("`center` must be a character vector of node names")
    }
    # names absent from this hypergraph are skipped, so one `center` vector
    # serves every subset drawn from the same data; none matching is a typo
    if (!any(center %in% x$nodes)) {
      .thg_bad_input(sprintf("none of the `center` names is a node of the hypergraph: %s",
                             paste(center, collapse = ", ")))
    }
    if (is.data.frame(layout)) {
      .thg_bad_input("`center` cannot be combined with a `layout` table, which fixes every position already")
    }
  }
  fill <- .thg_edge_aesthetic(x, color_by, "color_by")
  # a size is a whole number of members: one colour per size, discrete
  # the sizes of the drawn hyperedges only: a single member is drawn as its
  # node, so its size would be a legend key without a hull
  if (identical(color_by, "size")) {
    fill <- factor(fill, levels = .ho_sort(unique(fill[lengths(x$hyperedges) >= 2L])))
  }
  ltype <- .thg_edge_aesthetic(x, linetype_by, "linetype_by")
  # a numeric line type ranks the hyperedges: the largest value is drawn
  # solid and each smaller one with the next line type, so the eye reads the
  # order of the frequencies from the outlines
  ranked_ltype <- !is.null(ltype) && is.numeric(ltype)
  if (ranked_ltype) {
    ranked <- .ho_sort(unique(ltype[!is.na(ltype)]), decreasing = TRUE)
    # six line types: more values are split by rank into six classes, each
    # labelled with its range, so no line type stands for two classes
    class_of <- if (length(ranked) <= length(.thg_linetypes)) {
      seq_along(ranked)
    } else {
      ceiling(seq_along(ranked) * length(.thg_linetypes) / length(ranked))
    }
    shown <- function(v) format(v, big.mark = ",", trim = TRUE)
    class_labels <- vapply(split(ranked, class_of), function(v) {
      if (length(v) == 1L) shown(v) else sprintf("%s-%s", shown(min(v)), shown(max(v)))
    }, character(1L))
    ltype <- factor(class_labels[class_of[match(ltype, ranked)]],
                    levels = class_labels)
  }

  shown <- if (isTRUE(labels)) {
    x$nodes
  } else if (isFALSE(labels)) {
    rep("", x$n_nodes)
  } else {
    if (is.null(names(labels))) .thg_bad_input("`labels` must be TRUE, FALSE or a vector named by node")
    replacement <- unname(labels[x$nodes])
    ifelse(is.na(replacement), x$nodes, as.character(replacement))
  }
  if (!is.null(label_size) && (!is.numeric(label_size) ||
      length(label_size) != 1L || !is.finite(label_size) || label_size <= 0)) {
    .thg_bad_input("`label_size` must be NULL or one positive number")
  }
  label_size <- label_size %||% .thg_label_size(sum(nzchar(shown)))

  # the order in which hyperedges claim room: title boxes, and the pieces of
  # a row layout, go by decreasing title value (else numeric colour value),
  # then by name
  edge_names <- colnames(x$incidence) %||% paste0("h", seq_len(x$n_hyperedges))
  prominence <- title_values %||% (if (is.numeric(fill)) fill)
  precedence <- if (is.null(prominence)) .ho_order(edge_names) else
    .ho_order(-prominence, edge_names)
  # decided before a row of pieces turns the layout into a table: every
  # hyperedge of a bipartite layout has a position inside its pebble (its own
  # vertex, or its members' centroid), where its label goes
  bipartite <- identical(layout, "bipartite")
  if (identical(pieces, "row") && bipartite) {
    row <- .thg_row_layout(x, seed, center, padding, precedence)
    if (!is.null(row)) {
      layout <- row
      center <- NULL
    }
  }
  pos <- .thg_positions(x, layout, seed, center, padding)
  edge_names <- pos$edges$hyperedge
  drawn <- which(drawable)
  # largest hyperedges first, so a small pebble is never buried under a big one
  drawn <- drawn[.ho_order(-lengths(x$hyperedges)[drawn], drawn)]
  drawn_names <- edge_names[drawn]

  fill_map <- if (is.null(fill)) NULL else .thg_fill_colours(fill)
  edge_colours <- if (is.null(fill_map)) {
    rep(if (is.null(node_groups)) .thg_okabe_ito[[4L]] else "#BBBBBB",
        x$n_hyperedges)
  } else {
    fill_map$colours
  }
  ltype_levels <- if (is.null(ltype)) NULL else
    (if (is.factor(ltype)) levels(ltype) else .ho_sort(unique(as.character(ltype))))
  ltype_map <- if (is.null(ltype)) NULL else
    stats::setNames(rep_len(.thg_linetypes, length(ltype_levels)), ltype_levels)
  # a ranked (numeric) line type repeats what the colour scale already shows:
  # it orders the outlines and gets no legend of its own
  if (!is.null(ltype_map)) attr(ltype_map, "ranked") <- ranked_ltype
  if (!is.null(fill_map)) {
    attr(fill_map, "title") <- legend_title %||%
      (if (!is.null(unit)) tools::toTitleCase(unit)) %||%
      (if (is.character(color_by) && length(color_by) == 1L) color_by else "value")
  }
  if (!is.null(ltype_map)) {
    # one variable driving both gets one title, so ggplot2 merges the legends
    attr(ltype_map, "title") <- if (identical(linetype_by, color_by)) {
      attr(fill_map, "title")
    } else if (is.character(linetype_by) && length(linetype_by) == 1L) {
      linetype_by
    } else {
      "line type"
    }
  }

  hulls <- do.call(rbind, lapply(drawn, function(k) {
    members <- x$hyperedges[[k]]
    ring <- .thg_pebble(pos$nodes$x[members], pos$nodes$y[members], padding,
                        detail)
    ring$hyperedge <- edge_names[k]
    ring$colour <- edge_colours[k]
    ring$value <- if (is.null(fill_map)) NA else fill[k]
    ring$linetype <- if (is.null(ltype)) "solid" else as.character(ltype[k])
    ring
  }))
  hulls$hyperedge <- factor(hulls$hyperedge, levels = drawn_names)
  if (!is.null(ltype_map)) {
    hulls$linetype <- factor(hulls$linetype, levels = names(ltype_map))
  }
  if (!is.null(fill_map$palette)) {
    hulls$value <- factor(as.character(hulls$value),
                          levels = names(fill_map$palette))
  }

  node_data <- data.frame(x = pos$nodes$x, y = pos$nodes$y, label = shown,
                          stringsAsFactors = FALSE)
  node_ink <- "#2B2B2B"

  if (isTRUE(dismantled)) {
    # one panel per hyperedge, plotted by cograph's simplicial view on the
    # hypergraph's own pairwise network, so every node has its place; counted
    # sets in order of their count
    panel_order <- drawn
    panel_count <- .thg_count_column(x)
    if (!is.null(panel_count)) {
      counts <- x$edge_data[[panel_count]][match(edge_names[drawn],
                                                 x$edge_data$edge)]
      if (!anyNA(counts)) {
        panel_order <- drawn[.ho_order(-counts, edge_names[drawn])]
      }
    }
    sets <- lapply(panel_order, \(k) x$nodes[x$hyperedges[[k]]])
    network <- .hg_projection(x, what = "matrix")
    # cograph draws the panels itself and returns the arranged grob
    panels <- cograph::plot_simplicial(
      network, pathways = sets, ordered = FALSE, dismantled = TRUE,
      ncol = as.integer(ncol %||% ceiling(sqrt(length(sets))))
    )
    return(invisible(panels))
  }

  p <- .thg_hull_layers(ggplot2::ggplot(), hulls, fill_map, ltype_map, alpha,
                        linewidth, outline)
  circles <- !is.null(node_value) && !is.null(direction)
  geometry <- if (circles) {
    .thg_node_geometry(node_data, x$nodes, node_value, direction, arrow_style)
  }
  label_data <- .thg_label_positions(node_data, node_value, geometry,
                                     label_size = label_size)
  p <- p + .thg_node_layers(
    node_data, x$nodes, label_data, value = node_value, geometry = geometry,
    transitions = transitions, style = arrow_style, node_fill = node_fill,
    arrow_fill = arrow_fill, labels = labels, label_size = label_size,
    node_size = node_size,
    groups = if (!is.null(node_groups)) .thg_node_groups(x, node_groups),
    area_what = size_title %||%
      (if (!is.null(unit)) paste(unit, "with the", item)),
    unit = unit
  )

  if (!isFALSE(edge_labels)) {
    edge_shown <- if (isTRUE(edge_labels)) {
      drawn_names
    } else {
      if (is.null(names(edge_labels))) {
        .thg_bad_input("`edge_labels` must be TRUE, FALSE or a vector named by hyperedge")
      }
      replaced <- unname(edge_labels[drawn_names])
      ifelse(is.na(replaced), drawn_names, as.character(replaced))
    }
    anchor_xy <- if (bipartite) {
      # the hyperedge's own position, unless the layout left it outside its
      # pebble (a two-member hyperedge's vertex sits off the line between its
      # members); then the centroid of the members, which is always inside
      do.call(rbind, lapply(drawn, function(k) {
        own <- c(pos$edges$x[k], pos$edges$y[k])
        ring <- hulls[hulls$hyperedge == edge_names[k], , drop = FALSE]
        if (.thg_in_convex(ring$x, ring$y, own[1L], own[2L])) return(own)
        members <- x$hyperedges[[k]]
        c(mean(pos$nodes$x[members]), mean(pos$nodes$y[members]))
      }))
    } else {
      # no hyperedge vertex: anchor beyond the member furthest from the
      # middle, where the hull is on a free edge rather than the crowded core
      centre <- c(mean(pos$nodes$x), mean(pos$nodes$y))
      do.call(rbind, lapply(drawn, function(k) {
        m <- cbind(pos$nodes$x, pos$nodes$y)[x$hyperedges[[k]], , drop = FALSE]
        away <- sqrt((m[, 1L] - centre[1L])^2 + (m[, 2L] - centre[2L])^2)
        tip <- m[which.max(away), ]
        v <- tip - centre
        len <- sqrt(sum(v^2))
        if (!is.finite(len) || len == 0) tip else tip + 2.5 * padding * v / len
      }))
    }
    edge_label_data <- data.frame(x = anchor_xy[, 1L], y = anchor_xy[, 2L],
                                  label = edge_shown, stringsAsFactors = FALSE)
    p <- p + ggplot2::geom_label(
      data = edge_label_data,
      mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      size = edge_label_size, fontface = "bold", fill = "white",
      border.colour = edge_colours[drawn], text.colour = node_ink,
      linewidth = 0.4, label.padding = grid::unit(0.15, "lines"),
      inherit.aes = FALSE
    )
  }
  if (titled) {
    boxes <- .thg_title_boxes(hulls, pos, x$hyperedges, edge_names, precedence,
                              title_values, title_prefix, unit, title_notes,
                              gap = title_gap)
    p <- p + ggplot2::geom_label(
      data = boxes,
      mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                             hjust = .data$hjust),
      inherit.aes = FALSE, size = 3.4, fontface = "bold", lineheight = 0.9,
      linewidth = 0.3, fill = "white"
    )
  }
  # legends below the plot; wide margins only when title boxes sit outside
  # the pebbles and would otherwise be cut; three legends do not fit on one row
  side <- if (titled) 130 else 15
  p <- .thg_hull_theme(p) +
    ggplot2::theme(plot.margin = ggplot2::margin(if (titled) 40 else 15, side,
                                                 if (titled) 30 else 10, side),
                   legend.position = "bottom",
                   legend.key.width = grid::unit(2.5, "cm"))
  if (!is.null(transitions)) p <- p + ggplot2::theme(legend.box = "vertical")
  if (!is.null(group_title)) {
    # two legends side by side overrun a one-group figure; stack them
    # the labels of the top nodes sit above the panel (clip = "off"); a gap
    # under the last heading line keeps them clear of it
    clear <- ggplot2::margin(b = 22)
    p <- p + ggplot2::labs(title = group_title$title,
                           subtitle = group_title$subtitle) +
      ggplot2::theme(legend.box = "vertical") +
      if (is.null(group_title$subtitle)) {
        ggplot2::theme(plot.title = ggplot2::element_text(margin = clear))
      } else {
        ggplot2::theme(plot.subtitle = ggplot2::element_text(margin = clear))
      }
  }
  p
}

# One group of a hypergraph whose hyperedges carry a `group` attribute: its
# hyperedges, its nodes, and -- for clustered sequences -- the node sizes of
# that group (sequences containing the state) and a title naming it.
.thg_select_group <- function(x, group) {
  if (!is.character(group) || length(group) != 1L || is.na(group)) {
    .thg_bad_input("`group` must be one group name")
  }
  groups <- x$edge_data$group
  if (is.null(groups)) {
    .thg_bad_input("`group` needs hyperedges with a `group` attribute, such as hypergraph_membership() of a clustering")
  }
  if (!group %in% groups) {
    .thg_bad_input(sprintf("`group` \"%s\" is not a group of this hypergraph; groups: %s",
                           group, paste(unique(groups), collapse = ", ")))
  }
  hypergraph <- hg_subset(x, where = list(group = group))
  counts <- x$state_counts
  node_sizes <- NULL
  title <- group
  subtitle <- NULL
  if (!is.null(counts)) {
    # a set is named by what it adds to the states every drawn set shares,
    # so the title boxes stay short; the shared states go in the subtitle
    members <- lapply(hypergraph$hyperedges, \(idx) hypergraph$nodes[idx])
    core <- Reduce(intersect, members)
    added <- vapply(members, \(m) {
      extra <- setdiff(m, core)
      if (length(extra)) paste(extra, collapse = " + ") else "(shared states only)"
    }, character(1L))
    added <- make.unique(added, sep = " ")
    old <- colnames(hypergraph$incidence)
    colnames(hypergraph$incidence) <- added
    hypergraph$edge_data$edge <- added[match(hypergraph$edge_data$edge, old)]
    # hyperedges in name order, as hypergraph_membership() orders a table of the
    # group's sets, so the seeded layout is the one that table would get
    by_name <- match(.ho_sort(added), added)
    hypergraph <- .thg_rebuild(hypergraph,
                               hypergraph$incidence[, by_name, drop = FALSE],
                               by_name)
    if (length(core)) {
      subtitle <- sprintf("Shared by every set: %s", paste(core, collapse = ", "))
    }
    in_group <- counts$group == group
    node_sizes <- stats::setNames(counts$count[in_group], counts$node[in_group])
    n <- x$group_sizes$sequences[match(group, x$group_sizes$group)]
    # each transaction is counted under its one exact set, so the counts of
    # the drawn sets add up to the transactions the figure covers; when the
    # kept sets leave some out, the title says how many it shows
    shown <- sum(hypergraph$edge_data$count)
    total <- formatC(n, big.mark = ",", format = "d")
    title <- if (shown < n) {
      sprintf("%s (%s of %s %s)", group,
              formatC(shown, big.mark = ",", format = "d"), total,
              x$params$unit %||% "sequences")
    } else {
      sprintf("%s (%s %s)", group, total, x$params$unit %||% "sequences")
    }
  }
  list(hypergraph = hypergraph, node_sizes = node_sizes, title = title,
       subtitle = subtitle)
}

# The shape layer with its fill, outline and line-type scales. With
# `outline = "fill"` the outline shares the fill mapping, so the legend key
# looks like the shapes; otherwise the outline is one fixed colour.
.thg_hull_layers <- function(p, hulls, fill_map, ltype_map, alpha, linewidth,
                             outline) {
  mapped <- !is.null(fill_map)
  own_colour <- identical(outline, "fill")
  aesthetics <- ggplot2::aes(x = .data$x, y = .data$y, group = .data$hyperedge,
                             fill = .data$value)
  if (!mapped) aesthetics$fill <- quote(.data$colour)
  if (own_colour) aesthetics$colour <- aesthetics$fill
  if (!is.null(ltype_map)) aesthetics$linetype <- quote(.data$linetype)
  layer_args <- list(data = hulls, mapping = aesthetics, alpha = alpha,
                     linewidth = linewidth)
  if (!own_colour) layer_args$colour <- outline
  p <- p + do.call(ggplot2::geom_polygon, layer_args)
  scaled <- if (own_colour) c("fill", "colour") else "fill"
  if (!mapped) {
    p <- p + ggplot2::scale_fill_identity(aesthetics = scaled)
  }
  title <- attr(fill_map, "title")
  if (mapped) {
    p <- p + if (is.null(fill_map$palette)) {
      ggplot2::scale_fill_gradientn(colours = .thg_okabe_ito_ramp(),
                                    name = title, aesthetics = scaled,
                                    breaks = .thg_count_breaks(hulls$value),
                                    na.value = "#999999")
    } else {
      # the wide keys of the theme are for the colour bar: a discrete legend
      # keeps the default key width and at most four keys to a row, so a
      # legend of many levels stays narrow
      ggplot2::scale_fill_manual(
        values = fill_map$palette, name = title, drop = FALSE,
        aesthetics = scaled, na.value = "#999999",
        guide = ggplot2::guide_legend(
          nrow = ceiling(length(fill_map$palette) / 4), byrow = TRUE,
          theme = ggplot2::theme(legend.key.width = grid::unit(1.2, "lines"))
        )
      )
    }
  }
  if (isTRUE(attr(ltype_map, "ranked"))) {
    p <- p + ggplot2::scale_linetype_manual(values = ltype_map, drop = FALSE,
                                            guide = "none")
  } else if (!is.null(ltype_map)) {
    p <- p + ggplot2::scale_linetype_manual(values = ltype_map, drop = FALSE,
                                            name = attr(ltype_map, "title")) +
      # a linetype legend merges only with a discrete fill legend of the same
      # title; otherwise its keys are outlines without fill
      if (is.null(fill_map$palette) ||
          !identical(attr(ltype_map, "title"), title)) {
        ggplot2::guides(linetype = ggplot2::guide_legend(
          override.aes = list(fill = NA, colour = "#333333", alpha = 1),
          nrow = ceiling(length(ltype_map) / 4), byrow = TRUE
        ))
      }
  }
  p
}

# Legend breaks for a numeric colour scale: whole numbers when every value is
# a whole number (hyperedge sizes, counts), so a legend never offers "2.25
# members"; ggplot2's own breaks otherwise.
.thg_count_breaks <- function(values) {
  # hyperedges without a value (NA, drawn grey) do not decide the breaks
  values <- values[!is.na(values)]
  whole <- all(abs(values - round(values)) < sqrt(.Machine$double.eps))
  if (!whole) return(ggplot2::waiver())
  function(limits) {
    candidates <- unique(round(pretty(limits)))
    candidates[candidates >= limits[1L] & candidates <= limits[2L]]
  }
}

.thg_hull_theme <- function(p) {
  p + ggplot2::coord_equal(clip = "off") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.08)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.08)) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "right",
                   plot.margin = ggplot2::margin(8, 8, 8, 8))
}

# Sequential ramp built from Okabe-Ito colours: light yellow through green to
# blue, matching the yellow-to-blue ordering of the paper's cardinality scale.
.thg_okabe_ito_ramp <- function() {
  c("#F0E442", "#009E73", "#0072B2")
}

# ---- node overlays: sized circles, direction triangles, transitions ---------
# Ported from the pipeline helpers the package author drew these figures with
# (plot_blobs(), .direction_node_layers(), .transition_arrows()), rebuilt as
# ordinary layers so no caller edits a finished plot's layers by index.

# Stop with hypergraphs_bad_input unless `x` is one non-missing string -- one
# grDevices can read as a colour when `colour = TRUE` -- or, with
# `null_ok = TRUE`, NULL.
.thg_check_string <- function(x, arg, null_ok = FALSE, colour = FALSE) {
  if (null_ok && is.null(x)) return(invisible(NULL))
  ok <- is.character(x) && length(x) == 1L && !is.na(x) &&
    (!colour ||
       tryCatch(is.matrix(grDevices::col2rgb(x)), error = function(e) FALSE))
  if (!ok) {
    .thg_bad_input(sprintf("`%s` must be %s%s", arg,
                           if (null_ok) "NULL or " else "",
                           if (colour) "a single color" else "a single string"))
  }
  invisible(x)
}

# Numbers as text with a thousands separator, never in scientific notation.
# Legend labels are each as short as they can be written ("12,000", "2.5");
# `count = TRUE`, for title boxes, writes whole numbers as integers ("3,667")
# and others to three significant digits.
.thg_comma <- function(x, count = FALSE) {
  vapply(x, function(v) {
    if (is.na(v)) return(NA_character_)
    if (!count) return(format(v, big.mark = ",", scientific = FALSE, trim = TRUE))
    if (abs(v - round(v)) < sqrt(.Machine$double.eps)) {
      formatC(round(v), big.mark = ",", format = "d")
    } else {
      formatC(v, digits = 3L, format = "fg", big.mark = ",")
    }
  }, character(1L))
}

# The one column of `data` whose values satisfy `test`, excluding `skip`:
# how a two-column table such as (state, trials) is read without naming its
# columns. NULL when there is not exactly one.
.thg_only_column <- function(data, test, skip = character()) {
  hits <- Filter(function(column) test(data[[column]]),
                 setdiff(names(data), skip))
  if (length(hits) == 1L) hits else NULL
}

# Values keyed by name, returned in the order of `keys` (NA where a key has
# none; the first value given for a name counts), from a vector named by key
# or a data.frame. The data.frame's key column is the first of `key_columns`
# it has -- else, for a numeric `type`, its one text column -- and its value
# column is `value_column`, else, for a numeric `type`, its one numeric
# column. A numeric table (`node_sizes`) must also name every key once, with
# finite non-negative values, at least one positive. Names that are not keys
# are skipped, so one table serves every subset.
.thg_keyed_values <- function(tab, keys, arg, key_columns, value_column,
                              type = c("numeric", "character")) {
  type <- match.arg(type)
  numeric <- identical(type, "numeric")
  is_type <- if (numeric) is.numeric else is.character
  if (is.data.frame(tab)) {
    key <- intersect(key_columns, names(tab))[1L]
    if (is.na(key) && numeric) {
      key <- .thg_only_column(tab, function(v) is.character(v) || is.factor(v)) %||%
        NA_character_
    }
    value <- if (value_column %in% names(tab)) value_column else if (numeric) {
      .thg_only_column(tab, is.numeric, skip = key)
    }
    if (is.na(key) || is.null(value)) {
      .thg_bad_input(sprintf(
        "a `%s` data.frame needs a `%s` column and the names in a %s column%s",
        arg, value_column,
        paste(sprintf("`%s`", key_columns), collapse = " or "),
        if (numeric) ", or exactly one text column (the names) and one numeric column (the values)" else ""))
    }
    names_given <- as.character(tab[[key]])
    values <- tab[[value]]
  } else {
    if (!is_type(tab) || is.null(names(tab))) {
      .thg_bad_input(sprintf("`%s` must be a data.frame or a %s vector named by %s",
                             arg, type, key_columns[[1L]]))
    }
    names_given <- names(tab)
    values <- unname(tab)
  }
  if (!is_type(values)) .thg_bad_input(sprintf("`%s` values must be %s", arg, type))
  if (!numeric) return(values[match(keys, names_given)])
  if (anyDuplicated(names_given)) .thg_bad_input(sprintf("`%s` names a node more than once", arg))
  missing <- setdiff(keys, names_given)
  if (length(missing)) {
    .thg_bad_input(sprintf("`%s` has no value for %d node(s): %s", arg,
                           length(missing),
                           paste(utils::head(missing, 5L), collapse = ", ")))
  }
  out <- values[match(keys, names_given)]
  if (any(!is.finite(out)) || any(out < 0)) {
    .thg_bad_input(sprintf("`%s` values must be finite and non-negative", arg))
  }
  if (max(out) <= 0) .thg_bad_input(sprintf("`%s` needs at least one positive value", arg))
  out
}

# A from/to/weight table (the weight named `weight`, or the one other
# numeric column, such as `trials`) restricted to pairs of drawn nodes,
# repeated pairs summed, zero weights dropped (a pair that never happens is
# no move), in a deterministic order.
.thg_move_table <- function(tab, arg, nodes) {
  weight_column <- if (!is.data.frame(tab)) NULL else if ("weight" %in% names(tab)) {
    "weight"
  } else {
    .thg_only_column(tab, is.numeric, skip = c("from", "to"))
  }
  if (!is.data.frame(tab) || !all(c("from", "to") %in% names(tab)) ||
      is.null(weight_column)) {
    .thg_bad_input(sprintf(
      "`%s` must be a data.frame with `from`, `to` and a weight: a `weight` column, or exactly one other numeric column",
      arg))
  }
  weight <- tab[[weight_column]]
  if (!is.numeric(weight) || any(!is.finite(weight)) || any(weight < 0)) {
    .thg_bad_input(sprintf("`%s$weight` must be finite non-negative numbers", arg))
  }
  from <- as.character(tab$from)
  to <- as.character(tab$to)
  if (anyNA(from) || anyNA(to)) {
    .thg_bad_input(sprintf("`%s` has missing `from` or `to` names", arg))
  }
  inside <- from %in% nodes & to %in% nodes
  if (length(from) && !any(inside)) {
    .thg_bad_input(sprintf("no row of `%s` joins two nodes of the hypergraph", arg))
  }
  keep <- inside & weight > 0
  if (!any(keep)) {
    return(data.frame(from = character(), to = character(), weight = numeric()))
  }
  out <- stats::aggregate(weight ~ from + to,
                          data = data.frame(from = from[keep], to = to[keep],
                                            weight = weight[keep]),
                          FUN = sum)
  out <- out[.ho_order(out$from, out$to), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Circle radius and heading for every node. Radius: area proportional to
# the value, the largest 4% of the layout extent, none below 30% of that.
# Heading: towards the other node that follows with the largest weight, ties
# broken by name; NA for a node nothing else follows. `below`: an outside
# tip points up, so that node's label goes under its circle.
.thg_node_geometry <- function(node_data, nodes, value, direction,
                               style = "inside") {
  span <- max(diff(range(node_data$y)), diff(range(node_data$x)), 1e-9)
  r_max <- 0.04 * span
  radius <- pmax(r_max * sqrt(value / max(value)), 0.3 * r_max)
  target <- rep(NA_integer_, length(nodes))
  if (!is.null(direction) && nrow(direction)) {
    moves <- direction[direction$from != direction$to, , drop = FALSE]
    moves <- moves[.ho_order(moves$from, -moves$weight, moves$to), , drop = FALSE]
    best <- moves[!duplicated(moves$from), , drop = FALSE]
    target <- match(best$to[match(nodes, best$from)], nodes)
  }
  heading <- atan2(node_data$y[target] - node_data$y,
                   node_data$x[target] - node_data$x)
  below <- identical(style, "outside") & !is.na(heading) & sin(heading) > 0.5
  data.frame(node = nodes, x = node_data$x, y = node_data$y, radius = radius,
             target = nodes[target], heading = heading, below = below,
             stringsAsFactors = FALSE)
}

# Where each node label is written: above its node (-1.1 label heights), just
# above its dot when points are sized by a value (the largest dot, 10 mm
# across, has a radius of about 1.2 label heights at label size 4.2, plus a
# small gap), and just above its circle -- or just below when an outside
# tip points up -- when circles are drawn.
.thg_label_positions <- function(node_data, value = NULL, geometry = NULL,
                                 label_size = 3.2) {
  y <- node_data$y
  vjust <- rep(-1.1, nrow(node_data))
  if (!is.null(geometry)) {
    y <- node_data$y + ifelse(geometry$below, -1, 1) * geometry$radius
    vjust <- ifelse(geometry$below, 1.35, -0.35)
  } else if (!is.null(value)) {
    # the dot's radius in label heights (a label is about `label_size` mm
    # high), plus a small gap
    radius <- (.thg_max_dot / 2) / label_size
    vjust <- -0.5 - radius * sqrt(value / max(value))
  }
  data.frame(x = node_data$x, y = y, vjust = vjust, label = node_data$label,
             stringsAsFactors = FALSE)
}

# Everything drawn on the nodes, as a list of layers, scales and labels to
# add to the pebbles, in drawing order:
#   * `transitions`: curved arrows whose width follows the weight. Each end
#     is pulled back from its node (past its circle, when circles are drawn)
#     so the head stays visible; a node followed by itself gets a small loop
#     below it, or above it when its label sits below.
#   * the nodes: with `geometry` (node_sizes plus direction) a disc per node
#     and a triangle turned onto its heading -- the triangle given in its own
#     frame, +x towards the next node, in radii of its circle -- and a caption
#     saying what area and triangle show; with `value` alone, points whose
#     area follows the value (each label just above its own dot: the largest
#     dot, 10 mm across, has a radius of about 1.2 label heights at label
#     size 4.2, plus a small gap); otherwise plain points.
#   * the labels, bold with a halo as cograph's .add_text_with_halo():
#     stamped eight times in white at points on a small circle around it
#     (alpha 0.6), then once on top.
.thg_node_layers <- function(node_data, nodes, label_data, value = NULL,
                             geometry = NULL,
                             transitions = NULL, style = "inside",
                             node_fill = "#000000", arrow_fill = NULL,
                             labels = TRUE, label_size = 4.2, node_size = 2.5,
                             groups = NULL, area_what = NULL, unit = NULL) {
  ink <- "#2B2B2B"
  arrows <- list()
  if (!is.null(transitions)) {
    radius <- geometry$radius %||% rep(0, length(nodes))
    flip <- geometry$below %||% rep(FALSE, length(nodes))
    span <- max(diff(range(node_data$y)), diff(range(node_data$x)), 1e-9)
    gap <- 0.035 * span
    i <- match(transitions$from, nodes)
    j <- match(transitions$to, nodes)
    d <- data.frame(transitions, x = node_data$x[i], y = node_data$y[i],
                    xend = node_data$x[j], yend = node_data$y[j],
                    r_from = radius[i], r_to = radius[j], flip = flip[i])
    head <- ggplot2::arrow(length = grid::unit(3, "mm"), type = "closed")
    links <- d[d$from != d$to, , drop = FALSE]
    len <- pmax(sqrt((links$xend - links$x)^2 + (links$yend - links$y)^2), 1e-9)
    pull_from <- pmin(pmax(gap, links$r_from + 0.01 * span) / len, 0.45)
    pull_to <- pmin(pmax(gap, links$r_to + 0.01 * span) / len, 0.45)
    links$x0 <- links$x + (links$xend - links$x) * pull_from
    links$y0 <- links$y + (links$yend - links$y) * pull_from
    links$x1 <- links$xend - (links$xend - links$x) * pull_to
    links$y1 <- links$yend - (links$yend - links$y) * pull_to
    loops <- d[d$from == d$to, , drop = FALSE]
    # swapping the ends turns the bulge of the curve to the other side
    side <- ifelse(loops$flip, -1, 1)
    loops$half <- side * pmax(gap, loops$r_from)
    loops$ly <- loops$y - side * (loops$r_from + 0.4 * gap)
    width_title <- if (is.null(unit)) "Transition weight" else
      paste(tools::toTitleCase(unit), "making the transition")
    arrows <- list(
      if (nrow(links)) ggplot2::geom_curve(
        data = links,
        mapping = ggplot2::aes(x = .data$x0, y = .data$y0, xend = .data$x1,
                               yend = .data$y1, linewidth = .data$weight),
        curvature = 0.15, arrow = head, colour = "#333333", alpha = 0.75,
        inherit.aes = FALSE
      ),
      if (nrow(loops)) ggplot2::geom_curve(
        data = loops,
        mapping = ggplot2::aes(x = .data$x - .data$half, y = .data$ly,
                               xend = .data$x + .data$half, yend = .data$ly,
                               linewidth = .data$weight),
        curvature = 1.6, arrow = head, colour = "#333333", alpha = 0.75,
        inherit.aes = FALSE
      ),
      ggplot2::scale_linewidth(range = c(0.3, 2.6), name = width_title,
                               labels = .thg_comma)
    )
  }
  shape_mapping <- ggplot2::aes(x = .data$x, y = .data$y, group = .data$id)
  caption <- list()
  if (!is.null(geometry)) {
    a <- seq(0, 2 * pi, length.out = 64L)
    discs <- do.call(rbind, lapply(seq_len(nrow(geometry)), function(i) {
      data.frame(id = i, x = geometry$x[i] + geometry$radius[i] * cos(a),
                 y = geometry$y[i] + geometry$radius[i] * sin(a))
    }))
    tip <- if (identical(style, "inside")) {
      list(x = c(0.95, -0.2, -0.2), y = c(0, 0.86, -0.86))
    } else {
      list(x = c(1.55, 0.55, 0.55), y = c(0, 0.62, -0.62))
    }
    triangles <- do.call(rbind, lapply(which(!is.na(geometry$heading)), function(i) {
      tx <- geometry$radius[i] * tip$x
      ty <- geometry$radius[i] * tip$y
      h <- geometry$heading[i]
      data.frame(id = i, x = geometry$x[i] + tx * cos(h) - ty * sin(h),
                 y = geometry$y[i] + tx * sin(h) + ty * cos(h))
    }))
    marks <- list(
      ggplot2::geom_polygon(data = discs, mapping = shape_mapping,
                            fill = node_fill, colour = NA, inherit.aes = FALSE),
      if (!is.null(triangles)) ggplot2::geom_polygon(
        data = triangles, mapping = shape_mapping,
        fill = arrow_fill %||% (if (identical(style, "inside")) "#1F3A44" else node_fill),
        colour = NA, inherit.aes = FALSE
      )
    )
    caption <- list(ggplot2::labs(caption = sprintf(
      "Circle area: %s. Triangle: points to the event that most often follows it.",
      area_what %||% "proportional to the event value")))
  } else if (!is.null(value)) {
    marks <- list(
      ggplot2::geom_point(
        data = data.frame(x = node_data$x, y = node_data$y, value = value),
        mapping = ggplot2::aes(x = .data$x, y = .data$y, size = .data$value),
        shape = 21, fill = ink, colour = "white", stroke = 0.5
      ),
      ggplot2::scale_size_area(
        max_size = .thg_max_dot, labels = .thg_comma,
        name = if (is.null(area_what)) {
          "Event value"
        } else {
          paste0(toupper(substr(area_what, 1L, 1L)), substring(area_what, 2L))
        },
        # the wide keys of the theme are for the colour bar; a circle key
        # that wide leaves its number nearer the next circle than its own
        guide = ggplot2::guide_legend(
          theme = ggplot2::theme(legend.key.width = grid::unit(1.2, "lines"))
        )
      )
    )
  } else if (!is.null(groups)) {
    grouped <- data.frame(x = node_data$x, y = node_data$y, group = groups$group)
    ungrouped <- grouped[is.na(grouped$group), , drop = FALSE]
    grouped <- grouped[!is.na(grouped$group), , drop = FALSE]
    marks <- list(
      if (nrow(ungrouped)) ggplot2::geom_point(
        data = ungrouped, mapping = ggplot2::aes(x = .data$x, y = .data$y),
        colour = "#999999", size = node_size * 0.6
      ),
      ggplot2::geom_point(
        data = grouped,
        mapping = ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group,
                               shape = .data$group),
        size = node_size * 1.5
      ),
      # one legend for colour and shape, keys at their natural width
      ggplot2::scale_colour_manual(values = groups$palette, name = groups$title,
                                   drop = FALSE, guide = groups$guide),
      ggplot2::scale_shape_manual(values = groups$shapes, name = groups$title,
                                  drop = FALSE, guide = groups$guide)
    )
  } else {
    marks <- list(ggplot2::geom_point(
      data = node_data, mapping = ggplot2::aes(x = .data$x, y = .data$y),
      shape = 21, fill = ink, colour = "white", stroke = 0.5, size = node_size
    ))
  }
  text <- if (isFALSE(labels)) {
    list()
  } else {
    halo_width <- 0.006 * max(diff(range(label_data$y)), 1e-9)
    label_mapping <- ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                                  vjust = .data$vjust)
    stamps <- lapply(seq(0, 2 * pi, length.out = 17L)[-17L], function(a) {
      shifted <- label_data
      shifted$x <- shifted$x + halo_width * cos(a)
      shifted$y <- shifted$y + halo_width * sin(a)
      ggplot2::geom_text(data = shifted, mapping = label_mapping,
                         colour = "white", fontface = "bold",
                         size = label_size, inherit.aes = FALSE)
    })
    c(stamps, list(ggplot2::geom_text(data = label_data, mapping = label_mapping,
                                      colour = ink, fontface = "bold",
                                      size = label_size, inherit.aes = FALSE)))
  }
  c(arrows, marks, text, caption)
}

# The group of every node of `x` for `node_groups`: a factor over the groups
# present in natural order (NA for a node without one), with one Okabe-Ito
# colour and one solid shape per group, so colour is never the only cue.
.thg_node_groups <- function(x, node_groups) {
  labeling <- .thg_labeling(node_groups, "node_groups", label = NULL)
  group <- labeling$label[match(x$nodes, labeling$node)]
  if (all(is.na(group))) {
    .thg_bad_input("`node_groups` names none of the hypergraph's nodes")
  }
  levels <- .thg_kw_natural(unique(group[!is.na(group)]))
  palette <- .thg_fill_colours(factor(levels, levels = levels))$palette
  list(group = factor(group, levels = levels),
       palette = palette,
       shapes = stats::setNames(rep_len(c(16, 15, 17, 18, 8, 4, 3, 1, 0, 2),
                                        length(levels)), levels),
       title = attr(labeling, "column"),
       guide = ggplot2::guide_legend(
         nrow = ceiling(length(levels) / 6), byrow = TRUE,
         theme = ggplot2::theme(legend.key.width = grid::unit(1.2, "lines"))
       ))
}

# ---- title boxes and side-by-side pieces -------------------------------------
# Ported from the pipeline helper plot_blobs() (see the node overlays above):
# the same placement rule and constants, so the package draws its figures.

# One title box per hyperedge, in `precedence` order: the name (after
# `prefix`), then the value and `unit`, then the note, each on its own line.
# A box sits `gap` layout units beyond the pebble's furthest reach along the
# direction from the figure's centre (the middle of the pebbles' extent) to
# the pebble's centre, left-, centre- or right-justified by the side it is
# on; a one-member hyperedge, which has no pebble, is placed from its node.
# A box within a quarter of the figure's height across and 7% of it
# vertically of an earlier box moves to 8% below the lowest such box.
.thg_title_boxes <- function(hulls, pos, hyperedges, edge_names, precedence,
                             values, prefix, unit, notes, gap = 0.06) {
  centre <- c(mean(range(hulls$x)), mean(range(hulls$y)))
  boxes <- do.call(rbind, lapply(precedence, function(k) {
    outline <- hulls[hulls$hyperedge == edge_names[k], c("x", "y")]
    if (!nrow(outline)) outline <- pos$nodes[hyperedges[[k]], c("x", "y")]
    heading <- c(mean(outline$x), mean(outline$y)) - centre
    length_heading <- sqrt(sum(heading^2))
    # a pebble centred on the figure has no side of its own: write above it
    heading <- if (length_heading > 0) heading / length_heading else c(0, 1)
    reach <- max((outline$x - centre[1L]) * heading[1L] +
                   (outline$y - centre[2L]) * heading[2L])
    at <- centre + (reach + gap) * heading
    count <- if (is.null(values)) "" else
      sprintf("\n%s%s", .thg_comma(values[k], count = TRUE),
              if (is.null(unit)) "" else paste0(" ", unit))
    note <- if (is.null(notes) || is.na(notes[k])) "" else paste0("\n", notes[k])
    data.frame(x = at[1L], y = at[2L],
               hjust = 0.5 - 0.5 * sign(round(heading[1L], 1L)),
               label = paste0(prefix, edge_names[k], count, note),
               stringsAsFactors = FALSE)
  }))
  spread <- diff(range(hulls$y))
  # each box depends on where the earlier ones ended up, so the positions are
  # carried forward by Reduce()
  boxes$y <- Reduce(function(ys, i) {
    earlier <- seq_len(i - 1L)
    clash <- abs(boxes$x[earlier] - boxes$x[i]) < 0.25 * spread &
      abs(ys[earlier] - ys[i]) < 0.07 * spread
    if (any(clash)) ys[i] <- min(ys[earlier][clash]) - 0.08 * spread
    ys
  }, seq_len(nrow(boxes))[-1L], boxes$y)
  rownames(boxes) <- NULL
  boxes
}

# Node positions for `pieces = "row"`: every connected piece (hyperedges
# joined by a shared node) is laid out on its own with the bipartite layout,
# in its own unit frame, exactly as it would be drawn alone, and piece i is
# shifted 1.4 (i - 1) to the right. Pieces are ordered by their earliest
# hyperedge in `precedence`; a piece of one node sits at (0.5, 0.5) of its
# frame. A node in no hyperedge is a piece of its own, placed after the
# pieces of hyperedges in node order. NULL when the hyperedges form one
# piece, which needs no row.
.thg_row_layout <- function(hg, seed, center, padding, precedence) {
  inc <- as.matrix(hg$incidence != 0)
  if (!ncol(inc)) return(NULL)
  piece <- .thg_components(crossprod(inc) * 1)
  if (max(piece) == 1L) return(NULL)
  isolates <- which(rowSums(inc) == 0)
  earliest <- vapply(seq_len(max(piece)), function(k) {
    min(match(which(piece == k), precedence))
  }, integer(1L))
  lone <- data.frame(node = hg$nodes[isolates],
                     x = 0.5 + (length(earliest) + seq_along(isolates) - 1L) * 1.4,
                     y = rep(0.5, length(isolates)), stringsAsFactors = FALSE)
  pieces <- do.call(rbind, lapply(seq_along(earliest), function(i) {
    edges <- which(piece == .ho_order(earliest)[i])
    rows <- which(rowSums(inc[, edges, drop = FALSE]) > 0)
    shift <- (i - 1L) * 1.4
    if (length(rows) == 1L) {
      return(data.frame(node = hg$nodes[rows], x = 0.5 + shift, y = 0.5,
                        stringsAsFactors = FALSE))
    }
    part <- list(incidence = hg$incidence[rows, edges, drop = FALSE],
                 nodes = hg$nodes[rows])
    at <- .thg_positions(part, "bipartite", seed, center, padding)$nodes
    data.frame(node = at$node, x = at$x + shift, y = at$y,
               stringsAsFactors = FALSE)
  }))
  rbind(pieces, lone)
}

# The distinct member sets of a hypergraph whose hyperedges repeat, as the
# set hypergraph of one group named after the hyperedges ("All trials"), each
# set carrying its number of copies: what plot() draws for such a hypergraph.
.thg_distinct_sets <- function(x) {
  unit <- .thg_unit_name(x$params$hyperedge %||% "hyperedge")
  members <- lapply(x$hyperedges, \(idx) x$nodes[idx])
  grouped <- stats::setNames(list(members), sprintf("All %s", unit))
  out <- .thg_set_hypergraph(grouped, top = Inf, states = NULL,
                             item_order = .ho_sort, prefix = FALSE)
  out$params <- c(out$params, list(source = "frame_sets",
                                   unit = unit,
                                   item = x$params$node %||% "node"))
  out$params <- out$params[!duplicated(names(out$params), fromLast = TRUE)]
  out
}
