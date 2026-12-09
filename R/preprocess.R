# Input validation, 52/53-week resampling, and source-specific scaling.

#' Build a (grid x season) matrix from per-season weekly vectors.
#'
#' Seasons may have different lengths (e.g. 52- and 53-week epidemiological seasons).
#' Resampling method: each season with n weeks is placed on normalised season time
#' s = (0, 1/(n-1), ..., 1) and linearly interpolated onto n_grid equally spaced points. For a 53-week
#' season this compresses time by 52/53; the first and last weeks are kept exactly. Missing values are
#' NOT interpolated here -- a season with any NA is resampled with NA at every grid point whose
#' neighbouring weeks are missing, so validate_curves() can apply its explicit missing-data policy
#' afterwards. Seasons with fewer than 50 or more than 54 weeks are an error.
#'
#' @param values  Named list (names = unique, non-empty season labels) of numeric vectors, one per season,
#'   holding the weekly observations (raw counts/rates, NA allowed) in chronological order.
#' @param dates   Optional list of Date vectors (week start/end dates), indexed by season label, each of
#'   the same length as the corresponding element of `values`. Default NULL = no calendar dates in the
#'   date map.
#' @param n_grid  Integer, number of equally spaced grid points in the output (default 52).
#' @return A list with elements:
#'     - `curves`    numeric matrix (n_grid x seasons): rows = grid points, columns = seasons (column
#'                   names = season labels); NA where a neighbouring original week is missing.
#'     - `seasons`   character vector of season labels (names(values)).
#'     - `date_map`  named list (one per season) of data.frames with n_grid rows and columns
#'                   `grid_index` (1..n_grid), `grid_time` (grid position on [0, 1]), `original_week`
#'                   (fractional original week index, 1..n) and, if `dates` is given, `date` (Date:
#'                   first date + (original_week - 1) * 7 days). Each has attribute "n_weeks" = n.
#'     - `n_weeks`   named integer vector: number of original weeks in each season.
build_season_matrix <- function(values, dates = NULL, n_grid = 52) {
  stopifnot(is.list(values), length(values) > 0)
  seasons <- names(values)
  if (is.null(seasons) || any(seasons == "")) stop("`values` must be a named list (names = season labels).")
  if (anyDuplicated(seasons)) stop("Duplicate season labels: ", paste(seasons[duplicated(seasons)], collapse = ", "))
  s_out <- seq(0, 1, length.out = n_grid)
  curves <- matrix(NA_real_, n_grid, length(values), dimnames = list(NULL, seasons))
  date_map <- vector("list", length(values))
  names(date_map) <- seasons
  for (j in seq_along(values)) {
    v <- as.numeric(values[[j]])
    n <- length(v)
    if (n < 50 || n > 54) stop(sprintf("Season %s has %d weeks; expected 52 or 53.", seasons[j], n))
    s_in <- seq(0, 1, length.out = n)
    # Interpolate on index, then blank grid points that touch a missing week.
    idx <- 1 + s_out * (n - 1)
    lo <- floor(idx); hi <- pmin(ceiling(idx), n)
    w <- idx - lo
    vv <- (1 - w) * v[lo] + w * v[hi]
    vv[is.na(v[lo]) | is.na(v[hi])] <- NA
    curves[, j] <- vv
    dm <- data.frame(grid_index = seq_len(n_grid), grid_time = s_out, original_week = idx)
    if (!is.null(dates)) {
      d <- as.Date(dates[[seasons[j]]])
      if (length(d) != n) stop("dates for season ", seasons[j], " must have the same length as its values.")
      dm$date <- d[1] + (idx - 1) * 7
    }
    attr(dm, "n_weeks") <- n
    date_map[[j]] <- dm
  }
  list(curves = curves, seasons = seasons, date_map = date_map,
       n_weeks = vapply(values, length, integer(1)))
}

#' Validate a historical curve matrix and apply the missing-data policy.
#'
#' Policy:
#'   * non-finite values other than NA (Inf, -Inf)  -> error
#'   * negative values                              -> error (counts/rates)
#'   * leading or trailing NA (incomplete season)   -> season dropped, warning
#'   * interior gaps of <= max_gap weeks            -> linear interpolation, warning
#'   * interior gaps longer than max_gap            -> season dropped, warning
#' Missing values are never replaced by zeros. Also errors on fewer than 10 rows, a row count different
#' from `n_grid`, or missing/duplicated/mismatched season labels. Every note is also issued as a warning.
#'
#' @param curves   Numeric matrix or data.frame (rows = weekly grid points, columns = seasons) of raw
#'   (unscaled) observations; NA allowed.
#' @param seasons  Optional character vector of season labels, one per column. Default NULL = use
#'   colnames(curves), or "<source>_1", "<source>_2", ... if there are none.
#' @param source   Character scalar, data-source name used in messages (default "NHSN"; e.g. "ILI+").
#' @param max_gap  Integer, longest interior run of missing weeks that is interpolated (default 2).
#' @param n_grid   Optional integer, required number of rows (grid points). Default NULL = not checked.
#' @return A list with elements:
#'     - `curves`   numeric matrix (grid points x kept seasons), column names = kept season labels, with
#'                  short interior gaps linearly interpolated (no NA remain).
#'     - `seasons`  character vector of kept season labels.
#'     - `dropped`  character vector of labels of excluded seasons (possibly empty).
#'     - `notes`    character vector of the messages describing drops/interpolations (possibly empty).
validate_curves <- function(curves, seasons = NULL, source = "NHSN", max_gap = 2,
                            n_grid = NULL) {
  if (is.data.frame(curves)) curves <- as.matrix(curves)
  if (!is.matrix(curves) || !is.numeric(curves)) stop(source, " curves must be a numeric matrix (rows = weeks, columns = seasons).")
  if (nrow(curves) < 10) stop(source, " curves have only ", nrow(curves), " rows; expected a weekly season grid (e.g. 52).")
  if (!is.null(n_grid) && nrow(curves) != n_grid) {
    stop(sprintf("%s curves have %d rows but the grid has %d points. Resample with build_season_matrix().",
                 source, nrow(curves), n_grid))
  }
  seasons <- as.character(seasons %||% colnames(curves) %||% paste0(source, "_", seq_len(ncol(curves))))
  if (length(seasons) != ncol(curves)) stop(source, ": number of season labels does not match number of columns.")
  if (anyNA(seasons) || any(seasons == "")) stop(source, ": season labels must be non-missing.")
  if (anyDuplicated(seasons)) stop(source, ": duplicate season labels: ", paste(unique(seasons[duplicated(seasons)]), collapse = ", "))
  if (any(is.infinite(curves))) stop(source, " curves contain infinite values.")
  if (any(curves < 0, na.rm = TRUE)) stop(source, " curves contain negative values.")

  colnames(curves) <- seasons
  keep <- rep(TRUE, ncol(curves))
  notes <- character(0)
  for (j in seq_len(ncol(curves))) {
    v <- curves[, j]
    miss <- is.na(v)
    if (!any(miss)) next
    if (miss[1] || miss[length(v)]) {
      keep[j] <- FALSE
      notes <- c(notes, sprintf("%s season %s is incomplete (missing at start/end of season) and was excluded from training.", source, seasons[j]))
      next
    }
    runs <- rle(miss)
    if (max(runs$lengths[runs$values]) > max_gap) {
      keep[j] <- FALSE
      notes <- c(notes, sprintf("%s season %s has a gap longer than %d weeks and was excluded from training.", source, seasons[j], max_gap))
      next
    }
    curves[, j] <- stats::approx(which(!miss), v[!miss], xout = seq_along(v))$y
    notes <- c(notes, sprintf("%s season %s: %d missing week(s) linearly interpolated.", source, seasons[j], sum(miss)))
  }
  for (w in notes) warning(w, call. = FALSE)
  list(curves = curves[, keep, drop = FALSE], seasons = seasons[keep],
       dropped = seasons[!keep], notes = notes)
}

#' Source-specific scaling constant (pooled training quantile).
#'
#' The `prob` quantile (default 95th percentile) of all valid weekly historical training observations of
#' that source, pooled across seasons (stats::quantile type 7). NA (and other non-finite) values are
#' excluded. A non-positive quantile means the source carries no usable signal and is an error.
#'
#' @param curves  Numeric matrix (rows = weekly grid points, columns = seasons) of raw training
#'   observations, typically validate_curves()$curves.
#' @param prob    Numeric scalar in (0, 1], quantile probability (default 0.95).
#' @param source  Character scalar, data-source name used in error messages (default "NHSN").
#' @return Numeric scalar Q > 0, the scaling constant; curves are divided by it to put them on the
#'   normalised scale.
compute_scale <- function(curves, prob = 0.95, source = "NHSN") {
  x <- curves[is.finite(curves)]
  if (length(x) == 0) stop(source, ": no valid observations for computing the scaling quantile.")
  q <- stats::quantile(x, prob, type = 7, names = FALSE)
  if (!is.finite(q) || q <= 0) {
    stop(sprintf("%s: the %g quantile of the training data is %g (must be > 0); cannot scale.", source, prob, q))
  }
  q
}
