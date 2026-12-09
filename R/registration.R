# Elastic (SRVF) registration with fdasrvf.
#
# Warping convention (verified against fdasrvf 2.4.0 source and numerically):
#   time_warping()$fn[, i]   = f_i(gamma_i(t))      (via approx at gamma_i(t))
#   pair_align_functions(f1 = template, f2 = f)$gam returns gamma with
#   f(gamma(t)) ~= template(t), and $f2tilde == warp_f_gamma(f, time, gamma).
# Warps are on [0, 1] regardless of `time`.  Hence the aligned curve is
#   f*_i(t) = f_i(gamma_i(t))   and the original is recovered as
#   f_i(s)  = f*_i(gamma_i^{-1}(s)) = warp_f_gamma(f*_i, time, gamma_i^{-1}).
#
# Shared-reference strategy when both sources are present:
#   1. Each source is scaled by its own Q95 (see compute_scale), so curves from
#      both sources have comparable relative magnitude but remain distinct.
#   2. A timing template is estimated as the elastic Karcher mean
#      (fdasrvf::time_warping) of the overlapping seasons of BOTH sources, with
#      equal numbers of curves per source, so neither source dominates the
#      reference timing.
#   3. Every NHSN and every ILI+ curve (including ILI+-only seasons) is
#      pair-aligned to that template.  Warps of the two sources are therefore
#      expressed relative to one common time reference and are comparable;
#      systematic source differences (e.g. ILI+ peaking earlier) show up as
#      different source-specific mean warps rather than being forced away.
#   4. Amplitude and phase models are then fitted separately per source.
# Fallback: with fewer than `min_overlap` overlapping seasons, the template is
# the Karcher mean of the NHSN curves only (a warning is issued); ILI+ curves
# are still aligned to it.

#' Elastic Karcher-mean template of a set of curves.
#'
#' Runs fdasrvf::time_warping (SRVF elastic registration with messages suppressed) and returns its
#' Karcher mean function. Errors if fdasrvf fails or the template contains non-finite values.
#'
#' @param curves  Numeric matrix (rows = weekly grid points, columns = curves/seasons) on the scaled
#'   (divided by Q95) scale; may mix NHSN and ILI+ curves.
#' @param t01     Numeric vector, unit-time grid on [0, 1] (length = nrow(curves)).
#' @param lambda  Numeric scalar >= 0, fdasrvf elastic penalty on warping (0 = unpenalised).
#' @return Numeric vector (length = grid points): the template f-mean on `t01`.
karcher_template <- function(curves, t01, lambda) {
  tw <- tryCatch(quietly(fdasrvf::time_warping(curves, t01, lambda = lambda)),
                 error = function(e) stop("fdasrvf::time_warping failed: ", conditionMessage(e), call. = FALSE))
  if (any(!is.finite(tw$fmean))) stop("fdasrvf::time_warping returned a non-finite template.")
  tw$fmean
}

#' Pair-align every curve to a fixed template.
#'
#' Calls fdasrvf::pair_align_functions(template, curve) per column, so gamma satisfies
#' f(gamma(t)) ~= template(t). Warps are checked (endpoints within 1e-6, decreases > 1e-8 are an error),
#' then clamped to [0, 1], made monotone with cummax and given exact endpoints 0 and 1.
#'
#' @param curves    Numeric matrix (rows = weekly grid points, columns = seasons, column names = season
#'   labels) on the scaled scale.
#' @param template  Numeric vector (length = grid points), the reference curve (e.g. karcher_template()).
#' @param t01       Numeric vector, unit-time grid on [0, 1].
#' @param lambda    Numeric scalar >= 0, fdasrvf elastic penalty on warping.
#' @return A list with elements:
#'     - `warps`    numeric matrix (grid points x seasons): warp gamma_i on `t01` per season.
#'     - `aligned`  numeric matrix (grid points x seasons): aligned curves f_i(gamma_i(t)).
align_to_template <- function(curves, template, t01, lambda) {
  n <- ncol(curves)
  warps <- aligned <- matrix(NA_real_, nrow(curves), n, dimnames = list(NULL, colnames(curves)))
  for (i in seq_len(n)) {
    pa <- tryCatch(quietly(fdasrvf::pair_align_functions(template, curves[, i], t01, lambda = lambda)),
                   error = function(e) stop("Registration of season ", colnames(curves)[i], " failed: ",
                                            conditionMessage(e), call. = FALSE))
    g <- as.numeric(pa$gam)
    # Enforce exact endpoints and monotonicity (DP output satisfies these up to
    # rounding); larger violations are treated as failed registration.
    if (abs(g[1]) > 1e-6 || abs(g[length(g)] - 1) > 1e-6 || any(diff(g) < -1e-8)) {
      stop("Registration of season ", colnames(curves)[i], " returned an invalid warping function.")
    }
    g <- cummax(pmin(pmax(g, 0), 1)); g[1] <- 0; g[length(g)] <- 1
    warps[, i] <- g
    aligned[, i] <- fdasrvf::warp_f_gamma(curves[, i], t01, g)
  }
  list(warps = warps, aligned = aligned)
}

#' Register NHSN (and optionally ILI+) curves to a shared timing template.
#'
#' Implements the shared-reference strategy described at the top of this file: template = Karcher mean
#' of the overlapping seasons of both sources (if >= min_overlap), else of NHSN only (a note is recorded);
#' every curve of each source is then pair-aligned to it. Also records registration quality (L2
#' distance to the template before/after alignment) and flags seasons whose distance rose by > 5%.
#'
#' @param H            Numeric matrix (rows = weekly grid points, columns = NHSN seasons, column names =
#'   season labels), NHSN curves divided by their Q95 scale.
#' @param L            Optional numeric matrix (rows = grid points, columns = ILI+ seasons), ILI+ curves
#'   divided by their own Q95 scale. Default NULL = NHSN only.
#' @param overlap      Character vector of season labels present in both H and L (column names of both).
#'   Default character(0).
#' @param t01          Numeric vector, unit-time grid on [0, 1] (length = nrow(H)).
#' @param lambda       Numeric scalar >= 0, fdasrvf elastic penalty on warping (default 0).
#' @param min_overlap  Integer, minimum number of overlapping seasons needed for a shared NHSN + ILI+
#'   template (default 3).
#' @return A list with elements:
#'     - `template`         numeric vector (grid points): the reference curve.
#'     - `template_source`  character scalar describing how the template was built.
#'     - `lambda`           the `lambda` used.
#'     - `info`             character scalar listing seasons whose L2 distance to the template rose by
#'                          > 5% after alignment, or NULL if none (information, not a warning).
#'     - `nhsn`             list: `warps`, `aligned` (as align_to_template; grid points x seasons),
#'                          `inverse_warps` (grid points x seasons, gamma_i^{-1} on t01), `quality`
#'                          (data.frame with columns season, dist_before, dist_after = RMS distance to
#'                          the template before/after alignment).
#'     - `ili`              same structure for ILI+ curves, or NULL when `L` is NULL.
#'     - `notes`            character vector (possibly empty), e.g. the NHSN-only fallback message.
register_sources <- function(H, L = NULL, overlap = character(0), t01,
                             lambda = 0, min_overlap = 3) {
  notes <- character(0)
  if (!is.null(L) && length(overlap) >= min_overlap) {
    template <- karcher_template(cbind(H[, overlap, drop = FALSE], L[, overlap, drop = FALSE]), t01, lambda)
    template_source <- sprintf("Karcher mean of %d overlapping seasons (NHSN + ILI+, %d curves)",
                               length(overlap), 2 * length(overlap))
  } else {
    if (!is.null(L)) {
      notes <- c(notes, sprintf(paste0("Only %d overlapping NHSN/ILI+ seasons (< %d): shared template not ",
                                       "estimated; falling back to an NHSN-only template."), length(overlap), min_overlap))
    }
    template <- karcher_template(H, t01, lambda)
    template_source <- sprintf("Karcher mean of %d NHSN seasons", ncol(H))
  }
  regH <- align_to_template(H, template, t01, lambda)
  regL <- if (!is.null(L)) align_to_template(L, template, t01, lambda) else NULL

  # curves, aligned: (grid x season) matrices -> data.frame(season, dist_before, dist_after) RMS vs template
  quality <- function(curves, aligned) {
    data.frame(season = colnames(curves),
               dist_before = sqrt(colMeans((curves - template)^2)),
               dist_after = sqrt(colMeans((aligned - template)^2)))
  }
  qH <- quality(H, regH$aligned)
  qL <- if (!is.null(L)) quality(L, regL$aligned) else NULL
  # Elastic alignment minimises SRVF (not L2) distance, so a small L2 increase
  # can be legitimate; it is recorded as information, not a warning.
  worse <- c(if (any(qH$dist_after > qH$dist_before * 1.05)) paste0("NHSN ", qH$season[qH$dist_after > qH$dist_before * 1.05]),
             if (!is.null(qL) && any(qL$dist_after > qL$dist_before * 1.05)) paste0("ILI+ ", qL$season[qL$dist_after > qL$dist_before * 1.05]))
  info <- if (length(worse)) paste("Registration increased L2 distance to the template by >5% for:", paste(worse, collapse = ", "))

  list(template = template, template_source = template_source, lambda = lambda, info = info,
       nhsn = c(regH, list(inverse_warps = apply(regH$warps, 2, invert_warp, t01 = t01), quality = qH)),
       ili = if (!is.null(L)) c(regL, list(inverse_warps = apply(regL$warps, 2, invert_warp, t01 = t01), quality = qL)),
       notes = notes)
}
