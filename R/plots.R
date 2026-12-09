# Diagnostic plots (base graphics, written to PNG files).

#' Sequential blue palette for NHSN seasons.
#'
#' Sequential palettes with the near-white end trimmed so every season is visible: draws
#' max(n, 2) + ceiling(n / 2) "Blues 3" HCL colours and keeps the first (darkest) n.
#'
#' @param n  Integer, number of colours (seasons).
#' @return Character vector of n hex colours, dark to light.
pal_nhsn <- function(n) grDevices::hcl.colors(max(n, 2) + ceiling(n / 2), "Blues 3")[seq_len(n)]
#' Sequential orange palette for ILI+ seasons.
#'
#' Same construction as pal_nhsn() with the "Oranges" HCL palette (near-white end trimmed).
#'
#' @param n  Integer, number of colours (seasons).
#' @return Character vector of n hex colours, dark to light.
pal_ili <- function(n) grDevices::hcl.colors(max(n, 2) + ceiling(n / 2), "Oranges")[seq_len(n)]

#' Evaluate plotting code into a PNG file.
#'
#' Opens a png() device (res = 110), forces the lazily evaluated plotting expression, and closes the
#' device on exit (also on error).
#'
#' @param file  Character, output PNG path.
#' @param width  Numeric, image width in pixels.
#' @param height  Numeric, image height in pixels.
#' @param expr  Plotting code (passed unevaluated, as a promise); evaluated once with the device open.
#' @return Invisibly, `file`.
with_png <- function(file, width, height, expr) {
  grDevices::png(file, width = width, height = height, res = 110)
  on.exit(grDevices::dev.off())
  force(expr)
  invisible(file)
}

#' Add the columns of a matrix as lines to the current plot.
#'
#' Thin wrapper around graphics::matlines() with explicit colour/line type/width.
#'
#' @param x  Numeric vector, x coordinates (length nrow(Y)).
#' @param Y  Numeric matrix, one line per column.
#' @param col  Colour(s), recycled over columns.
#' @param lty  Line type(s) (default 1 = solid).
#' @param lwd  Line width(s) (default 1).
#' @return NULL invisibly (value of graphics::matlines); called for its side effect on the open device.
matlines0 <- function(x, Y, col, lty = 1, lwd = 1) graphics::matlines(x, Y, col = col, lty = lty, lwd = lwd)

#' Plot registration diagnostics for a fitted base model.
#'
#' Original, scaled, aligned curves, warps and template for both sources (NHSN blues solid, ILI+
#' oranges dashed; ILI+ parts are skipped when the model has no ILI+ data).
#'
#' @param model  flu_curve_model from fit_curve_model(); uses `time`, `t01`, `data` (nhsn_original,
#'   ili_original, nhsn_scaled, ili_scaled), `scaling` (Q_H, Q_L), `registration` (template,
#'   nhsn/ili $aligned, $warps, $quality with dist_before/dist_after), `nhsn$amp$mu`,
#'   `nhsn$phase$mean_warp` and `ili$phase$mean_warp`.
#' @param file  Character, output PNG path.
#' @return Invisibly, `file`.  Writes a 1500 x 950 PNG with a 2 x 3 panel grid:
#'   (1) original NHSN curves; (2) original ILI+ curves (blank if none); (3) scaled curves of both
#'   sources (NHSN / Q_H, ILI+ / Q_L); (4) aligned curves with the template (thick black) and the NHSN
#'   amplitude mean (dark red, dotted); (5) warping functions with identity line and the per-source mean
#'   warps; (6) registration quality: L2 distance to template before vs after alignment (with y = x).
plot_registration <- function(model, file) {
  tm <- model$time
  reg <- model$registration
  H0 <- model$data$nhsn_original; L0 <- model$data$ili_original
  H <- model$data$nhsn_scaled; L <- model$data$ili_scaled
  nH <- ncol(H); nL <- if (!is.null(L)) ncol(L) else 0
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1500, 950, {
    graphics::par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
    graphics::matplot(tm, H0, type = "l", lty = 1, col = pal_nhsn(nH), xlab = "time", ylab = "NHSN admissions",
                      main = "Original NHSN curves")
    if (nL) graphics::matplot(tm, L0, type = "l", lty = 1, col = pal_ili(nL), xlab = "time", ylab = "ILI+",
                              main = "Original ILI+ curves")
    else graphics::plot.new()
    yl <- range(H, L, na.rm = TRUE)
    graphics::matplot(tm, H, type = "l", lty = 1, col = pal_nhsn(nH), ylim = yl, xlab = "time", ylab = "scaled",
                      main = sprintf("Scaled (NHSN / %.3g%s)", model$scaling$Q_H,
                                     if (nL) sprintf(", ILI+ / %.3g", model$scaling$Q_L) else ""))
    if (nL) matlines0(tm, L, pal_ili(nL), lty = 2)
    graphics::legend("topright", c("NHSN", "ILI+"), lty = 1:2, col = c(pal_nhsn(1), pal_ili(1)), bty = "n")
    yl <- range(reg$nhsn$aligned, reg$ili$aligned, reg$template)
    graphics::matplot(tm, reg$nhsn$aligned, type = "l", lty = 1, col = pal_nhsn(nH), ylim = yl, xlab = "registered time",
                      ylab = "scaled", main = "Aligned curves + template")
    if (nL) matlines0(tm, reg$ili$aligned, pal_ili(nL), lty = 2)
    graphics::lines(tm, reg$template, lwd = 3)
    graphics::lines(tm, model$nhsn$amp$mu, lwd = 2, lty = 3, col = "darkred")
    graphics::legend("topright", c("template", "NHSN amplitude mean"), lwd = c(3, 2), lty = c(1, 3),
                     col = c("black", "darkred"), bty = "n")
    graphics::matplot(model$t01, reg$nhsn$warps, type = "l", lty = 1, col = pal_nhsn(nH), xlab = "t", ylab = "gamma(t)",
                      main = "Warping functions")
    if (nL) matlines0(model$t01, reg$ili$warps, pal_ili(nL), lty = 2)
    graphics::abline(0, 1, col = "grey50")
    graphics::lines(model$t01, model$nhsn$phase$mean_warp, lwd = 3, col = "navy")
    if (nL) graphics::lines(model$t01, model$ili$phase$mean_warp, lwd = 3, col = "darkorange3", lty = 2)
    q <- reg$nhsn$quality
    graphics::plot(q$dist_before, q$dist_after, pch = 19, col = pal_nhsn(1), xlab = "L2 distance to template, before",
                   ylab = "after", main = "Registration quality",
                   xlim = range(0, q$dist_before, reg$ili$quality$dist_before),
                   ylim = range(0, q$dist_after, reg$ili$quality$dist_after))
    if (nL) graphics::points(reg$ili$quality$dist_before, reg$ili$quality$dist_after, pch = 17, col = pal_ili(1))
    graphics::abline(0, 1, col = "grey50")
  })
}

#' Plot amplitude and phase principal components for one source.
#'
#' Amplitude FPCA (mean +/- 2 SD per component) and phase PCA (warps at +/- 2 SD, mapped from CLR
#' space with clr_to_warp()).
#'
#' @param model  flu_curve_model (or any list with `t01` and model[[source]]$amp / $phase as produced by
#'   fit_amp_model() / fit_phase_model(): K, eigen, mu or mean, basis, var_explained); the hierarchical
#'   scripts pass list(t01 = hm$t01, nhsn = list(amp = hm$amp, phase = hm$phase)).
#' @param file  Character, output PNG path.
#' @param source  Character, "nhsn" (default) or "ili": which element of model to plot.
#' @return Invisibly `file` after writing a (400 K) x 750 PNG with 2 rows x K columns
#'   (K = max(amp K, phase K)): top row amplitude PC k (mean black, +2 SD red dashed, -2 SD blue
#'   dotted, title with cumulative % variance), bottom row the phase PC k warps likewise with the
#'   identity line; panels beyond a model's K are blank.  Invisibly NULL (no file) if model[[source]]
#'   is NULL.
plot_components <- function(model, file, source = "nhsn") {
  s <- model[[source]]
  if (is.null(s)) return(invisible(NULL))
  K <- max(s$amp$K, s$phase$K)
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 400 * K, 750, {
    graphics::par(mfrow = c(2, K), mar = c(4, 4, 3, 1))
    for (k in seq_len(K)) {
      if (k <= s$amp$K) {
        sd <- sqrt(s$amp$eigen[k])
        Y <- cbind(s$amp$mu, s$amp$mu + 2 * sd * s$amp$basis[, k], s$amp$mu - 2 * sd * s$amp$basis[, k])
        graphics::matplot(model$t01, Y, type = "l", lty = c(1, 2, 3), col = c("black", "firebrick", "steelblue"),
                          xlab = "registered time", ylab = "scaled",
                          main = sprintf("%s amp PC%d (%.0f%% cum.)", toupper(source), k, 100 * s$amp$var_explained[k]))
      } else graphics::plot.new()
    }
    for (k in seq_len(K)) {
      if (k <= s$phase$K) {
        sd <- sqrt(s$phase$eigen[k])
        G <- sapply(c(0, 2, -2), function(z) clr_to_warp(s$phase$mean + z * sd * s$phase$basis[, k], model$t01))
        graphics::matplot(model$t01, G, type = "l", lty = c(1, 2, 3), col = c("black", "firebrick", "steelblue"),
                          xlab = "t", ylab = "gamma(t)",
                          main = sprintf("%s phase PC%d (%.0f%% cum.)", toupper(source), k, 100 * s$phase$var_explained[k]))
        graphics::abline(0, 1, col = "grey70")
      } else graphics::plot.new()
    }
  })
}

#' Plot a partial-season forecast.
#'
#' Forecast on the original scale, the registered forecast, and the warp.
#'
#' @param pred  flu_curve_forecast from predict_partial_curve(); uses `time`, `forecast_original`,
#'   `registered_original`, `warp`, `observed$nhsn`, `observed$nhsn_time`, `basis$amp_mean`,
#'   `basis$phase_mean_warp` and `scaling$Q_H`.
#' @param file  Character, output PNG path.
#' @param truth  Optional numeric vector (length of pred$time), the true full-season curve on the
#'   original scale, drawn grey dashed; NULL (default) = not drawn.
#' @param true_warp  Optional numeric vector, true warp on an equally spaced [0, 1] grid, drawn in the
#'   warp panel; NULL (default) = not drawn.
#' @param extra  Optional named list of numeric vectors (length of pred$time), additional forecasts drawn
#'   dotted in panel 1 and labelled by their names; NULL (default) = none.
#' @param main  Character, title of the first panel (default "").
#' @return Invisibly, `file`.  Writes a 1500 x 480 PNG with 3 panels: (1) original-scale forecast
#'   (red), optional truth and extra forecasts, observed prefix points and a vertical line at the last
#'   observed time; (2) predicted registered curve (original scale) vs historical amplitude mean x Q_H;
#'   (3) predicted warp vs historical mean warp (and optional true warp) with the identity line.
plot_forecast <- function(pred, file, truth = NULL, true_warp = NULL, extra = NULL, main = "") {
  tm <- pred$time
  n_obs <- length(pred$observed$nhsn)
  boundary <- pred$observed$nhsn_time[n_obs]
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1500, 480, {
    graphics::par(mfrow = c(1, 3), mar = c(4, 4.5, 3, 1))
    yl <- range(0, pred$forecast_original, truth, pred$observed$nhsn, unlist(extra), na.rm = TRUE)
    graphics::plot(tm, pred$forecast_original, type = "l", lwd = 2, col = "firebrick", ylim = yl,
                   xlab = "time", ylab = "NHSN (original scale)", main = main)
    if (!is.null(truth)) graphics::lines(tm, truth, col = "grey40", lwd = 1.5, lty = 2)
    if (!is.null(extra)) for (j in seq_along(extra)) graphics::lines(tm, extra[[j]], col = j + 2, lty = 3, lwd = 1.5)
    graphics::points(pred$observed$nhsn_time, pred$observed$nhsn, pch = 19, cex = 0.7)
    graphics::abline(v = boundary, lty = 3)
    graphics::legend("topright", c("forecast", if (!is.null(truth)) "truth", "observed prefix", names(extra)),
                     col = c("firebrick", if (!is.null(truth)) "grey40", "black", seq_along(extra) + 2),
                     lty = c(1, if (!is.null(truth)) 2, NA, rep(3, length(extra))),
                     pch = c(NA, if (!is.null(truth)) NA, 19, rep(NA, length(extra))), bty = "n", cex = 0.85)
    graphics::plot(tm, pred$registered_original, type = "l", lwd = 2, col = "firebrick",
                   xlab = "registered time", ylab = "NHSN (original scale)", main = "Registered forecast",
                   ylim = range(0, pred$registered_original, pred$basis$amp_mean * pred$scaling$Q_H))
    graphics::lines(tm, pred$basis$amp_mean * pred$scaling$Q_H, lty = 2)
    graphics::legend("topright", c("predicted registered", "historical amplitude mean"), lty = 1:2,
                     col = c("firebrick", "black"), bty = "n", cex = 0.85)
    graphics::plot(seq(0, 1, length.out = length(pred$warp)), pred$warp, type = "l", lwd = 2, col = "firebrick",
                   xlab = "t", ylab = "gamma(t)", main = "Predicted vs historical-mean warp")
    graphics::lines(seq(0, 1, length.out = length(pred$warp)), pred$basis$phase_mean_warp, lty = 2)
    if (!is.null(true_warp)) graphics::lines(seq(0, 1, length.out = length(true_warp)), true_warp, col = "grey40", lwd = 1.5)
    graphics::abline(0, 1, col = "grey80")
    graphics::legend("topleft", c("predicted", "historical mean", if (!is.null(true_warp)) "actual (registered)"),
                     col = c("firebrick", "black", if (!is.null(true_warp)) "grey40"), lty = c(1, 2, if (!is.null(true_warp)) 1),
                     bty = "n", cex = 0.85)
  })
}

#' Plot validation error against observed fraction.
#'
#' Tail RMSE vs observed fraction for each configuration (and full-season RMSE).  Colours by base
#' configuration; "_joint" variants share the colour with dashed lines.
#'
#' @param val  Result of validate_model(): uses `scheme` and `summary` (data.frame with columns config,
#'   fraction, rmse_tail, rmse_full, ...).  Configurations are expected among nhsn_only,
#'   nhsn_ili_history, nhsn_ili_current (optionally with "_joint" suffix), hist_mean, persistence.
#' @param file  Character, output PNG path.
#' @return Invisibly, `file`.  Writes a 1300 x 520 PNG with 2 panels: rmse_tail and rmse_full (original
#'   NHSN scale) vs observed fraction, one line per configuration.
plot_validation <- function(val, file) {
  s <- val$summary
  cfgs <- unique(s$config)
  base_cols <- c(nhsn_only = "firebrick", nhsn_ili_history = "darkorange", nhsn_ili_current = "purple",
                 hist_mean = "grey40", persistence = "steelblue")
  cols <- stats::setNames(base_cols[sub("_joint$", "", cfgs)], cfgs)
  ltys <- stats::setNames(ifelse(grepl("_joint$", cfgs), 2, 1), cfgs)
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 1300, 520, {
    graphics::par(mfrow = c(1, 2), mar = c(4, 4.5, 3, 1))
    for (metric in c("rmse_tail", "rmse_full")) {
      yl <- range(0, s[[metric]])
      graphics::plot(NA, xlim = range(s$fraction), ylim = yl, xlab = "observed fraction of season",
                     ylab = paste(metric, "(original NHSN scale)"), main = sprintf("%s validation: %s", val$scheme, metric))
      for (cf in cfgs) {
        d <- s[s$config == cf, ]; d <- d[order(d$fraction), ]
        graphics::lines(d$fraction, d[[metric]], type = "b", pch = 19, col = cols[cf], lwd = 2, lty = ltys[cf])
      }
      graphics::legend("topright", cfgs, col = cols, lwd = 2, lty = ltys, bty = "n", cex = 0.75)
    }
  })
}

#' Plot every held-out forecast at one observed fraction.
#'
#' Grid of held-out forecasts at each fraction for a validation run: one panel per held-out season
#' (up to 4 columns), showing truth, observed prefix, historical mean and every model configuration.
#'
#' @param val  Result of validate_model(): uses `predictions`, a list of
#'   list(heldout, fraction, n_obs, truth, forecasts = named list of flu_curve_forecast,
#'   baselines = list(hist_mean, persistence)).
#' @param file  Character, output PNG path.
#' @param fraction  Numeric, observed fraction to plot; must equal a validated fraction exactly
#'   (default 0.5).
#' @return Invisibly `file` after writing a (380 nc) x (320 nr) PNG (nc = min(4, n), nr = ceiling(n / nc))
#'   with, per held-out season: truth (grey), observed points, a vertical line at the cut, historical
#'   mean (blue dotted) and each forecast (red/orange/purple; dashed for "_joint"); legend in the last
#'   panel.  Invisibly NULL (no file) if no prediction has this fraction.
plot_validation_forecasts <- function(val, file, fraction = 0.5) {
  P <- Filter(function(p) p$fraction == fraction, val$predictions)
  n <- length(P)
  if (!n) return(invisible(NULL))
  nc <- min(4, n); nr <- ceiling(n / nc)
  # with_png(): the { } block below (expr) draws the panels with the PNG device open; returns invisible(file).
  with_png(file, 380 * nc, 320 * nr, {
    graphics::par(mfrow = c(nr, nc), mar = c(3, 3.5, 2.5, 0.5))
    for (p in P) {
      M <- length(p$truth); tt <- seq_len(M)
      fc <- lapply(p$forecasts, function(x) x$forecast_original)
      yl <- range(0, p$truth, unlist(fc), p$baselines$hist_mean)
      graphics::plot(tt, p$truth, type = "l", col = "grey30", lwd = 1.5, ylim = yl, xlab = "", ylab = "",
                     main = sprintf("%s (%.0f%% observed)", p$heldout, 100 * fraction))
      graphics::points(tt[seq_len(p$n_obs)], p$truth[seq_len(p$n_obs)], pch = 19, cex = 0.5)
      graphics::abline(v = p$n_obs + 0.5, lty = 3)
      graphics::lines(tt, p$baselines$hist_mean, col = "steelblue", lty = 3)
      cols <- c(nhsn_only = "firebrick", nhsn_ili_history = "darkorange", nhsn_ili_current = "purple")
      for (nm in names(fc)) graphics::lines(tt, fc[[nm]], col = cols[sub("_joint$", "", nm)], lwd = 1.5,
                                            lty = if (grepl("_joint$", nm)) 2 else 1)
    }
    graphics::legend("topright", c("truth", "hist mean", names(cols), "(dashed = joint)"),
                     col = c("grey30", "steelblue", cols, NA), lty = c(1, 3, 1, 1, 1, NA), bty = "n", cex = 0.7)
  })
}
