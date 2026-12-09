# Registration (warping function) plots for the empirical-Bayes pooled model (R/bayes_pooled.R).
#
# The pooled model registers every training curve to one Karcher-mean template (R/registration.R):
# curve_i(gamma_i(t)) is aligned with the template, so gamma_i says WHEN that season happens
# (above the diagonal = later in the season than the template, below = earlier).  The phase scores
# c = theta[bm$ic] are coordinates of the warp in a PCA of the centred log-derivative of the warps,
#   gamma_c(t) = clr_to_warp(h_mean + H c),
# so the Bayesian layer gives a distribution over warps:
#   prior      theta ~ N(m, Sigma)                    (the pooled training scores)
#   posterior  theta | observed prefix (stored MCMC draws)
# plot_bayes_registration() shows both next to the training warps, and, when the held-out season's
# curve is supplied, that season's own warp (its full curve registered to the same template) as the
# reference the posterior should contain.

#' Warping function implied by a score vector.
#'
#' @param bm     a "flu_bayes_pooled" model.
#' @param theta  numeric vector (Kp + Ka): phase scores then amplitude scores (only the phase part is used).
#' @return numeric vector (length bm$M): gamma on bm$t01, increasing from 0 to 1; NA for extreme scores.
bayes_warp <- function(bm, theta) {
  g <- clr_to_warp(bm$h_mean + drop(bm$h_basis %*% theta[bm$ic]), bm$t01)
  if (any(!is.finite(g))) rep(NA_real_, length(bm$t01)) else g
}

#' Warps for many score vectors.
#'
#' @param bm     a "flu_bayes_pooled" model.
#' @param theta  numeric matrix (n x d): one score vector per row.
#' @return numeric matrix (bm$M x n') of warps, one column per draw with finite scores.
bayes_warp_draws <- function(bm, theta) {
  W <- vapply(seq_len(nrow(theta)), function(i) bayes_warp(bm, theta[i, ]), numeric(length(bm$t01)))
  W[, colSums(is.na(W)) == 0, drop = FALSE]
}

#' Pointwise band of a set of warps.
#'
#' @param W      numeric matrix (M x n): warps.
#' @param level  central probability of the band (default 0.9).
#' @return list(lo, med, hi, width) with width = mean over t of hi - lo.
warp_band <- function(W, level = 0.9) {
  q <- apply(W, 1, stats::quantile, probs = c((1 - level) / 2, 0.5, 1 - (1 - level) / 2), names = FALSE)
  list(lo = q[1, ], med = q[2, ], hi = q[3, ], width = mean(q[3, ] - q[1, ]))
}

#' A held-out season's own warp: its full curve registered to the model's template.
#'
#' @param bm     a "flu_bayes_pooled" model (fitted WITHOUT this season).
#' @param truth  numeric: the season's weekly values on the original scale (length bm$M).
#' @return numeric vector (bm$M): gamma on bm$t01.
held_out_warp <- function(bm, truth) {
  x <- matrix(truth / bm$Q, ncol = 1, dimnames = list(NULL, "heldout"))
  align_to_template(x, bm$pm$template, bm$t01, bm$pm$settings$reg_lambda)$warps[, 1]
}

#' Registration plots for a fitted empirical-Bayes pooled model.
#'
#' Four panels (two when `draws` is NULL):
#'   1. training warps of every curve in the pool (black = national target, orange = other NHSN,
#'      purple = ILI+), with the identity line;
#'   2. prior over warps: draws from N(m, Sigma), their central band, and the national training warps;
#'   3. posterior warps given `n_main` observed weeks (thin lines = draws), the prior band behind, the
#'      observed part of the season shaded, and the held-out season's own warp if `truth` is given;
#'   4. posterior bands for every prefix length in `draws`, to show how the warp is pinned down as weeks
#'      arrive.
#'
#' @param bm        a "flu_bayes_pooled" model.
#' @param file      PNG path.
#' @param draws     NULL, or a named list (names = weeks observed, e.g. "8", "14") of matrices of posterior
#'   theta draws (n x d), e.g. validate_bayes_pooled()$forecasts[[...]]$theta.
#' @param n_main    weeks observed shown in panel 3 (default: the name in `draws` closest to 18).
#' @param truth     optional numeric: the held-out season on the original scale (length bm$M).
#' @param n_prior   number of prior draws (default 400).
#' @param n_lines   number of draws drawn as lines in panels 2-3 (default 120).
#' @param level     central probability of the bands (default 0.9).
#' @param seed      seed for the prior draws.
#' @param main      overall title.
#' @return Invisibly, a data.frame with one row for the prior (weeks_observed = NA) and one per prefix
#'   length: band width (mean over t of the band's height) and, if `truth` is given, the share of interior
#'   grid points where the held-out warp lies inside the band and the mean |posterior median - held-out warp|.
plot_bayes_registration <- function(bm, file, draws = NULL, n_main = NULL, truth = NULL, n_prior = 400,
                                    n_lines = 120, level = 0.9, seed = 1, main = "") {
  t01 <- bm$t01; M <- length(t01); pm <- bm$pm
  src <- sub(":.*$", "", pm$set); is_t <- pm$set == pm$target
  has_ili <- any(src == "ili")
  col <- ifelse(is_t, "black", ifelse(src == "nhsn", grDevices::adjustcolor("darkorange", 0.35),
                                      grDevices::adjustcolor("purple", 0.25)))
  ord <- order(is_t)                                   # draw the target last
  Wtr <- pm$registration$warps
  # Prior over warps.
  set.seed(seed)
  d <- length(bm$prior$m)
  TH <- t(bm$prior$m + bm$prior$L %*% matrix(stats::rnorm(n_prior * d), d))
  Wpr <- bayes_warp_draws(bm, TH); Bpr <- warp_band(Wpr, level)
  # Posterior bands.
  ns <- if (is.null(draws)) integer(0) else sort(as.integer(names(draws)))
  Wpo <- lapply(as.character(ns), function(k) bayes_warp_draws(bm, draws[[k]])); names(Wpo) <- as.character(ns)
  Bpo <- lapply(Wpo, warp_band, level = level)
  tw <- if (is.null(truth)) NULL else held_out_warp(bm, truth)
  if (is.null(n_main) && length(ns)) n_main <- ns[which.min(abs(ns - 18))]
  inner <- 2:(M - 1)
  summ <- data.frame(weeks_observed = c(NA, ns), band_width = c(Bpr$width, vapply(Bpo, `[[`, 0, "width")),
                     truth_inside = NA_real_, median_abs_err = NA_real_)
  if (!is.null(tw)) {
    inside <- function(B) mean(tw[inner] >= B$lo[inner] & tw[inner] <= B$hi[inner])
    summ$truth_inside <- c(inside(Bpr), vapply(Bpo, inside, 0))
    summ$median_abs_err <- c(mean(abs(Bpr$med[inner] - tw[inner])), vapply(Bpo, function(B) mean(abs(B$med[inner] - tw[inner])), 0))
  }
  grey <- grDevices::adjustcolor("grey50", 0.25); blue <- "#2a78d6"
  band_poly <- function(B, fill, border = NA) graphics::polygon(c(t01, rev(t01)), c(B$lo, rev(B$hi)), col = fill, border = border)
  frame <- function(title) {
    graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "t (template time)", ylab = "gamma(t) (season time)", main = title)
    graphics::abline(0, 1, col = "grey60")
  }
  with_png(file, 1500, if (length(ns)) 1000 else 560, {
    graphics::par(mfrow = c(if (length(ns)) 2 else 1, 2), mar = c(4, 4.5, 2.6, 1), oma = c(0, 0, if (nzchar(main)) 1.8 else 0, 0))
    # 1. Training warps.
    graphics::matplot(t01, Wtr[, ord], type = "l", lty = 1, col = col[ord], lwd = ifelse(is_t[ord], 2, 1),
                      xlab = "t (template time)", ylab = "gamma(t) (season time)",
                      main = sprintf("Training warps (%d curves, %d sets)", ncol(Wtr), length(unique(pm$set))))
    graphics::abline(0, 1, col = "grey60")
    graphics::legend("topleft", c(pm$target, "NHSN (other)", if (has_ili) "ILI+"), col = c("black", "darkorange", if (has_ili) "purple"),
                     lty = 1, lwd = c(2, 1, if (has_ili) 1), bty = "n", cex = 0.85)
    # 2. Prior.
    frame(sprintf("Prior over warps (%d%% band, width %.2f)", round(100 * level), Bpr$width))
    band_poly(Bpr, grey)
    graphics::matlines(t01, Wpr[, seq_len(min(n_lines, ncol(Wpr))), drop = FALSE], lty = 1, col = grDevices::adjustcolor("grey40", 0.12))
    graphics::lines(t01, Bpr$med, col = "grey30", lwd = 2, lty = 2)
    graphics::matlines(t01, Wtr[, is_t, drop = FALSE], lty = 1, col = "black", lwd = 1.5)
    graphics::legend("topleft", c("prior draws and band", "prior median", "national training warps"), col = c("grey50", "grey30", "black"),
                     lty = c(1, 2, 1), lwd = c(6, 2, 1.5), bty = "n", cex = 0.85)
    if (length(ns)) {
      # 3. Posterior at n_main.
      Wm <- Wpo[[as.character(n_main)]]; Bm <- Bpo[[as.character(n_main)]]
      frame(sprintf("Posterior warps after %d weeks (%d%% band, width %.2f)", n_main, round(100 * level), Bm$width))
      band_poly(Bpr, grey)
      graphics::rect(0, 0, t01[n_main], 1, col = grDevices::adjustcolor("goldenrod", 0.12), border = NA)
      graphics::matlines(t01, Wm[, seq_len(min(n_lines, ncol(Wm))), drop = FALSE], lty = 1, col = grDevices::adjustcolor(blue, 0.15))
      graphics::lines(t01, Bm$med, col = "navy", lwd = 2)
      graphics::lines(t01, Bm$lo, col = "navy", lwd = 1, lty = 3); graphics::lines(t01, Bm$hi, col = "navy", lwd = 1, lty = 3)
      if (!is.null(tw)) graphics::lines(t01, tw, col = "red", lwd = 2.5)
      graphics::legend("topleft", c("prior band", "observed weeks", "posterior draws", "posterior median / band", if (!is.null(tw)) "held-out season's own warp"),
                       col = c("grey50", "goldenrod", blue, "navy", if (!is.null(tw)) "red"), lty = c(1, 1, 1, 1, if (!is.null(tw)) 1),
                       lwd = c(6, 6, 1, 2, if (!is.null(tw)) 2.5), bty = "n", cex = 0.85)
      # 4. Bands by prefix length.
      frame(sprintf("Posterior %d%% bands by weeks observed", round(100 * level)))
      band_poly(Bpr, NA, border = "grey50")
      # earliest prefix (widest band) lightest and drawn first; later prefixes darker, on top
      cols <- rev(grDevices::hcl.colors(length(ns) + 1, "Blues 3")[seq_along(ns)])
      for (i in seq_along(ns)) { B <- Bpo[[i]]; band_poly(B, grDevices::adjustcolor(cols[i], 0.45)); graphics::lines(t01, B$med, col = cols[i], lwd = 1.5) }
      if (!is.null(tw)) graphics::lines(t01, tw, col = "red", lwd = 2.5)
      graphics::legend("topleft", c("prior band", sprintf("%d wk (width %.2f)", ns, vapply(Bpo, `[[`, 0, "width")), if (!is.null(tw)) "held-out season's own warp"),
                       col = c("grey50", cols, if (!is.null(tw)) "red"), lty = 1, lwd = c(1, rep(6, length(ns)), if (!is.null(tw)) 2.5), bty = "n", cex = 0.85)
    }
    if (nzchar(main)) graphics::mtext(main, outer = TRUE, font = 2, cex = 1.05)
  })
  invisible(summ)
}
