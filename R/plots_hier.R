# Diagnostic plots for the hierarchical extension (base graphics, PNG).

#' Assign a colour to each geography.
#'
#' The first geography (the nation) is black; the others get "Dark 3" qualitative HCL colours.
#'
#' @param geos  Character vector of geography names (length >= 1; first = nation/reference).
#' @return Named character vector of colours (names = geos).
hier_geo_cols <- function(geos) {
  stats::setNames(c("black", grDevices::hcl.colors(max(length(geos) - 1, 2), "Dark 3")[seq_len(length(geos) - 1)]), geos)
}

#' Plot registration diagnostics for a hierarchical model.
#'
#' Original curves per geography, pooled aligned curves and warps by geography, and the estimated
#' geography effects on phase PC1 (raw and after random-effects shrinkage).
#'
#' @param hm  flu_hier_model from fit_hierarchical_model(); uses `geos`, `geo` (geography of each
#'   pooled training curve), `time`, `t01`, `data$original` (per-geography matrices), `scaling$Q`
#'   (named per-geography constants), `registration$aligned`, `registration$warps`, `template` and
#'   `priors$phase` (geo_effects, mean, grand).
#' @param file  Character, output PNG path.
#' @return Invisibly, `file`.  Writes a 1500 x (360 nr) PNG, 3 columns, nr = ceiling(G / 3) + 1 rows:
#'   one panel per geography with its original curves (title: Q95 and number of seasons), blank fillers,
#'   then a last row with: pooled aligned curves + template, warps coloured by geography (with legend),
#'   and the phase-PC1 geography effects (filled = raw estimate, open = shrunk mean minus grand mean).
plot_hier_registration <- function(hm, file) {
  cols <- hier_geo_cols(hm$geos)
  G <- length(hm$geos)
  nc <- 3; nr <- ceiling(G / nc) + 1
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1500, 360 * nr, {
    graphics::par(mfrow = c(nr, nc), mar = c(4, 4.5, 2.5, 1))
    for (g in hm$geos) {
      C <- hm$data$original[[g]]
      graphics::matplot(hm$time, C, type = "l", lty = 1, col = grDevices::adjustcolor(cols[g], 0.8), xlab = "time",
                        ylab = "NHSN", main = sprintf("%s (Q95 = %.3g, %d seasons)", g, hm$scaling$Q[g], ncol(C)))
    }
    for (k in seq_len(nr * nc - G - 3)) graphics::plot.new()
    graphics::matplot(hm$t01, hm$registration$aligned, type = "l", lty = 1, col = grDevices::adjustcolor(cols[hm$geo], 0.6),
                      xlab = "registered time", ylab = "scaled", main = "Aligned curves (all geographies) + template")
    graphics::lines(hm$t01, hm$template, lwd = 3)
    graphics::matplot(hm$t01, hm$registration$warps, type = "l", lty = 1, col = grDevices::adjustcolor(cols[hm$geo], 0.6),
                      xlab = "t", ylab = "gamma(t)", main = "Warping functions by geography")
    graphics::abline(0, 1, col = "grey60")
    graphics::legend("topleft", hm$geos, col = cols, lty = 1, bty = "n", cex = 0.8)
    pe <- hm$priors$phase
    est <- pe$geo_effects[, 1]; shr <- pe$mean[, 1] - pe$grand[1]
    graphics::plot(seq_along(hm$geos), est, pch = 19, col = cols[hm$geos], xaxt = "n", xlab = "", ylab = "phase PC1 effect",
                   main = "Geography effect on phase PC1\n(open = after shrinkage)", ylim = range(0, est, shr))
    graphics::points(seq_along(hm$geos), shr, pch = 1, cex = 1.6, col = cols[hm$geos])
    graphics::axis(1, seq_along(hm$geos), hm$geos, las = 2, cex.axis = 0.8)
    graphics::abline(h = 0, col = "grey60")
  })
}

#' Plot hierarchical validation error by geography.
#'
#' Tail RMSE (relative to season peak) vs observed fraction, one panel per geography; the persistence
#' baseline is omitted.  hier_* in red, geo_only_* in orange (joint dashed), hist_mean grey.
#'
#' @param val  Result of validate_hierarchical(): uses `scheme` and `summary` (data.frame with columns
#'   geo, config, fraction, rel_rmse_tail, ...).
#' @param file  Character, output PNG path.
#' @return Invisibly, `file`.  Writes a 1400 x (380 nr) PNG (3 columns, nr = ceiling(n_geo / 3)) with
#'   rel_rmse_tail vs observed fraction per configuration in each geography panel; legend in the first.
plot_hier_validation <- function(val, file) {
  s <- val$summary
  geos <- unique(s$geo)
  cfgs <- unique(s$config)
  pal <- c(hier_sep = "firebrick", hier_joint = "firebrick", geo_only_sep = "darkorange", geo_only_joint = "darkorange",
           hist_mean = "grey40", persistence = "steelblue")
  lt <- c(hier_sep = 1, hier_joint = 2, geo_only_sep = 1, geo_only_joint = 2, hist_mean = 1, persistence = 1)
  nc <- 3; nr <- ceiling(length(geos) / nc)
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1400, 380 * nr, {
    graphics::par(mfrow = c(nr, nc), mar = c(4, 4.5, 2.5, 1))
    for (g in geos) {
      d <- s[s$geo == g & s$config != "persistence", ]
      graphics::plot(NA, xlim = range(d$fraction), ylim = range(0, d$rel_rmse_tail), xlab = "observed fraction",
                     ylab = "tail RMSE / season peak", main = sprintf("%s (%s)", g, val$scheme))
      for (cf in setdiff(cfgs, "persistence")) {
        dd <- d[d$config == cf, ]; dd <- dd[order(dd$fraction), ]
        if (nrow(dd)) graphics::lines(dd$fraction, dd$rel_rmse_tail, type = "b", pch = 19, col = pal[cf], lty = lt[cf], lwd = 2)
      }
      if (g == geos[1]) graphics::legend("topright", setdiff(cfgs, "persistence"), col = pal[setdiff(cfgs, "persistence")],
                                         lty = lt[setdiff(cfgs, "persistence")], lwd = 2, bty = "n", cex = 0.75)
    }
  })
}

#' Plot held-out forecasts for one season and fraction across geographies.
#'
#' Forecasts for one season / fraction across geographies (from validate_hierarchical()); persistence
#' is omitted.
#'
#' @param val  Result of validate_hierarchical(): uses `predictions`, a list of list(geo, heldout,
#'   fraction, n_obs, truth, forecasts = named list of numeric forecast vectors incl. hist_mean).
#' @param file  Character, output PNG path.
#' @param heldout  Character, held-out season label to plot (e.g. "2024-25").
#' @param fraction  Numeric, observed fraction to plot (must match a validated fraction exactly).
#' @return Invisibly `file` after writing a 1400 x (340 nr) PNG (3 columns, one panel per geography):
#'   truth (grey), observed points, cut line, and hier/geo_only (separate solid, joint dashed) and
#'   hist_mean (dotted) forecasts; legend in the last panel.  Invisibly NULL (no file) if no
#'   prediction matches heldout and fraction.
plot_hier_validation_forecasts <- function(val, file, heldout, fraction) {
  P <- Filter(function(p) p$heldout == heldout && p$fraction == fraction, val$predictions)
  if (!length(P)) return(invisible(NULL))
  nc <- 3; nr <- ceiling(length(P) / nc)
  pal <- c(hier_sep = "firebrick", hier_joint = "firebrick", geo_only_sep = "darkorange", geo_only_joint = "darkorange",
           hist_mean = "steelblue")
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1400, 340 * nr, {
    graphics::par(mfrow = c(nr, nc), mar = c(3, 4, 2.5, 0.5))
    for (p in P) {
      tt <- seq_along(p$truth)
      fc <- p$forecasts[setdiff(names(p$forecasts), "persistence")]
      graphics::plot(tt, p$truth, type = "l", lwd = 1.5, col = "grey30", ylim = range(0, p$truth, unlist(fc)), xlab = "", ylab = "",
                     main = sprintf("%s %s, %.0f%% observed", p$geo, heldout, 100 * fraction))
      graphics::points(tt[seq_len(p$n_obs)], p$truth[seq_len(p$n_obs)], pch = 19, cex = 0.5)
      graphics::abline(v = p$n_obs + 0.5, lty = 3)
      for (nm in names(fc)) graphics::lines(tt, fc[[nm]], col = pal[nm], lty = if (grepl("joint", nm)) 2 else if (nm == "hist_mean") 3 else 1, lwd = 1.5)
    }
    graphics::legend("topright", c("truth", names(pal)), col = c("grey30", pal), lty = c(1, 1, 2, 1, 2, 3), bty = "n", cex = 0.7)
  })
}

#' Plot current-season hierarchical forecasts per geography.
#'
#' Current-season forecasts per geography (list of list(sep, joint, observed)), each panel showing the
#' separate and joint hierarchical forecasts, the historical mean and the observed weeks.
#'
#' @param fcs  Named list (names = geographies) of lists with elements `sep` and `joint`
#'   (flu_curve_forecast from predict_hierarchical(); `forecast_original` is used), `observed` (numeric
#'   vector of observed weekly values) and `hist_mean` (numeric, mean training curve, original scale).
#' @param file  Character, output PNG path.
#' @param title  Character, appended to each geography name in the panel titles.
#' @return Invisibly, `file`.  Writes a 1400 x (340 nr) PNG (3 columns, nr = ceiling(length(fcs) / 3)):
#'   separate (red solid) and joint (red dashed) forecasts, hist mean (blue dotted), observed points and
#'   a vertical line after the last observed week; legend in the first panel.
plot_hier_current <- function(fcs, file, title) {
  nc <- 3; nr <- ceiling(length(fcs) / nc)
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1400, 340 * nr, {
    graphics::par(mfrow = c(nr, nc), mar = c(3, 4.5, 2.5, 0.5))
    for (g in names(fcs)) {
      f <- fcs[[g]]
      tt <- seq_along(f$sep$forecast_original)
      graphics::plot(tt, f$sep$forecast_original, type = "l", col = "firebrick", lwd = 2,
                     ylim = range(0, f$sep$forecast_original, f$joint$forecast_original, f$observed, f$hist_mean),
                     xlab = "", ylab = "NHSN", main = sprintf("%s %s", g, title))
      graphics::lines(tt, f$joint$forecast_original, col = "firebrick", lty = 2, lwd = 2)
      graphics::lines(tt, f$hist_mean, col = "steelblue", lty = 3)
      graphics::points(seq_along(f$observed), f$observed, pch = 19, cex = 0.7)
      graphics::abline(v = length(f$observed) + 0.5, lty = 3)
      if (g == names(fcs)[1]) graphics::legend("topright", c("hier separate", "hier joint", "hist mean", "observed"),
                                               col = c("firebrick", "firebrick", "steelblue", "black"), lty = c(1, 2, 3, NA),
                                               pch = c(NA, NA, NA, 19), bty = "n", cex = 0.8)
    }
  })
}
