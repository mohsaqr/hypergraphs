# ---- Non-negative matrix-factorization clustering ----------------------

# Internal symmetric NMF solver for Hayashi et al.'s RDC-Sym objective
#   min_{F >= 0} ||S - F F'||_F^2.
# The multiplicative update follows the positive/negative gradient split;
# a square-root step accounts for updating both tied factors simultaneously.
.hl_symnmf <- function(S, k, nstart = 1L, seed = NULL, max_iter = 5000L,
                       tol = 1e-6, epsilon = 1e-12, parallel = FALSE,
                       n_cores = 2L) {
  n <- nrow(S)
  # start r is seeded with seed + r - 1: the last one is checked first
  .ho_check_seed(seed, nstart)
  objective <- function(F) sum((S - tcrossprod(F))^2)
  # Every start's initial factor is drawn first, in start order (from its
  # own seed, or one after the other from the caller's stream); the updates
  # draw nothing, so the starts can then run in parallel with the result of
  # the serial run.
  scale <- sqrt(max(mean(S), epsilon) / k)
  # seeded starts hand the caller's stream back on exit
  if (!is.null(seed)) .ho_local_seed(NULL)
  initial <- lapply(seq_len(nstart), \(restart) {
    if (!is.null(seed)) set.seed(.ho_run_seed(seed, restart))
    matrix(stats::runif(n * k, 0.5, 1.5) * scale, nrow = n)
  })
  fits <- .ho_apply(seq_len(nstart), \(restart) {
    F <- initial[[restart]]
    history <- objective(F)
    converged <- FALSE
    # Multiplicative updates: each step starts from the previous factor, so
    # the iterations cannot be vectorised; bounded by `max_iter`.
    for (iteration in seq_len(max_iter)) {
      numerator <- S %*% F
      denominator <- F %*% crossprod(F)
      candidate <- F * sqrt(pmax(numerator, 0) /
                              pmax(denominator, epsilon))
      value <- objective(candidate)
      # Numerical guard: backtrack to a monotone non-negative step.
      if (value > history[length(history)] * (1 + 1e-12)) {
        proposal <- candidate
        step <- 0.5
        repeat {
          candidate <- (1 - step) * F + step * proposal
          value <- objective(candidate)
          if (value <= history[length(history)] * (1 + 1e-12) ||
              step < 2^-20) break
          step <- step / 2
        }
      }
      history <- c(history, value)
      change <- abs(history[length(history) - 1L] - value) /
        max(history[length(history) - 1L], epsilon)
      F <- pmax(candidate, epsilon)
      if (change <= tol) {
        converged <- TRUE
        break
      }
    }
    list(factor = F, objective = utils::tail(history, 1L),
         objective_history = history, iterations = iteration,
         converged = converged, restart = restart)
  }, parallel = parallel, n_cores = n_cores)
  # the first start with the lowest objective, as the serial loop kept it
  best <- fits[[which.min(vapply(fits, \(f) f$objective, numeric(1L)))]]
  if (!isTRUE(best$converged)) {
    warning(warningCondition(
      sprintf(paste0("SymNMF did not converge in %d iterations (the kept ",
                     "start); the clusters are those of its last iterate. ",
                     "Raise `max_iter`."), as.integer(max_iter)),
      class = "hypergraphs_no_converge"
    ))
  }
  best
}
