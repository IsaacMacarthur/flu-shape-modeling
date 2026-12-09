# Small shared helpers.

#' Null-coalescing operator.
#'
#' Returns `a` unless it is NULL, in which case `b` is returned (b is only evaluated when needed).
#'
#' @param a  Any R object; the preferred value.
#' @param b  Any R object; the fallback used when `a` is NULL.
#' @return `a` if `a` is not NULL, otherwise `b`.
`%||%` <- function(a, b) if (is.null(a)) b else a

#' Map user time values onto [0, 1].
#'
#' Linearly rescales `x` so that the first element of `time` maps to 0 and the last to 1.
#' All warping functions live on [0, 1]. No clamping: values outside the range of `time` map outside [0, 1].
#'
#' @param x     Numeric vector of times on the user's time scale (e.g. week index of observations).
#' @param time  Numeric vector, the user's (increasing) time grid; only its first and last elements are used.
#' @return Numeric vector, same length as `x`, of times on the unit ("t01") scale.
to_unit_time <- function(x, time) {
  (x - time[1]) / (time[length(time)] - time[1])
}

#' Linear interpolation of a vector (or each column of a matrix) at new points.
#'
#' Wraps stats::approx with rule = 2, i.e. constant extrapolation beyond the ends of `t01`.
#'
#' @param t01     Numeric vector of knot locations (typically the unit-time grid on [0, 1]).
#' @param values  Numeric vector of length length(t01), or a numeric matrix with rows = knots
#'   (length(t01) rows) and columns = separate functions (e.g. PCA basis functions).
#' @param at      Numeric vector of points (on the same scale as `t01`) at which to interpolate.
#' @return If `values` is a vector: numeric vector of length length(at). If a matrix: numeric matrix with
#'   rows = points in `at` (length(at) rows) and one column per column of `values` (dimnames dropped).
interp_at <- function(t01, values, at) {
  if (is.matrix(values)) {
    out <- vapply(seq_len(ncol(values)),
                  function(j) stats::approx(t01, values[, j], xout = at, rule = 2)$y,
                  numeric(length(at)))
    matrix(out, nrow = length(at))
  } else {
    stats::approx(t01, values, xout = at, rule = 2)$y
  }
}

#' Inverse of a monotone warp on [0, 1].
#'
#' Computes gamma^{-1} on the grid by swapping the roles of x and y in linear interpolation.
#' Flat segments (ties in gam), which the DP optimiser in fdasrvf can produce, are averaged.
#'
#' @param gam  Numeric vector, the warping function gamma evaluated on `t01` (non-decreasing, gam[1] = 0,
#'   last element = 1).
#' @param t01  Numeric vector, the unit-time grid on [0, 1] (same length as `gam`).
#' @return Numeric vector, same length as `t01`: the inverse warp gamma^{-1} evaluated at `t01`.
invert_warp <- function(gam, t01) {
  stats::approx(gam, t01, xout = t01, ties = mean, rule = 2)$y
}

#' Root mean squared error.
#'
#' Computes sqrt(mean((a - b)^2)); NA values are not removed.
#'
#' @param a  Numeric vector (e.g. forecast).
#' @param b  Numeric vector of the same length as `a` (e.g. truth).
#' @return Numeric scalar, the RMSE between `a` and `b`.
rmse <- function(a, b) sqrt(mean((a - b)^2))
#' Mean absolute error.
#'
#' Computes mean(abs(a - b)); NA values are not removed.
#'
#' @param a  Numeric vector (e.g. forecast).
#' @param b  Numeric vector of the same length as `a` (e.g. truth).
#' @return Numeric scalar, the MAE between `a` and `b`.
mae <- function(a, b) mean(abs(a - b))

#' Evaluate an expression with messages suppressed.
#'
#' fdasrvf reports progress through cli messages; keep them out of the console.
#' Only messages are suppressed; warnings and errors still propagate.
#'
#' @param expr  An R expression to evaluate (lazily evaluated inside suppressMessages).
#' @return The value of `expr`.
quietly <- function(expr) suppressMessages(expr)
