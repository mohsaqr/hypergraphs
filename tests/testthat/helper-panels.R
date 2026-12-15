# cograph draws the same panels individually when gridExtra is unavailable.
.expect_hg_panels <- function(panels, hg) {
  count <- sum(lengths(hg$hyperedges) >= 2L)
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    expect_s3_class(panels, "gtable")
    expect_length(panels$grobs, count)
  } else {
    expect_length(panels, count)
    expect_true(all(vapply(panels, inherits, logical(1), "ggplot")))
  }
}
