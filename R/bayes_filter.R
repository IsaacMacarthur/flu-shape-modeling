# Closeness-filtered forecasts for the empirical-Bayes pooled model (R/bayes_pooled.R).
#
# Keep only the sample trajectories that most closely match the recently observed weeks:
#   "abc"      n_pool parameter draws from the EB prior theta ~ N(m, Sigma), trajectories with
#              observation noise, keep the n_keep closest (ABC rejection; no likelihood or MCMC).
#   "postfilt" n_pool unthinned posterior draws (bayes_posterior(), thin = 1), trajectories with
#              observation noise, keep the n_keep closest.
#   "post"     all n_pool posterior trajectories, unfiltered (reference from the same chain).
# Closeness = mean absolute error between a trajectory and the observed values over the last
# `window` observed weeks (original scale).  Trajectories include observation noise, so the
# comparison is simulated data vs observed data, as in ABC.

#' Indices of the trajectories closest to the recent observations.
#'
#' @param traj      numeric matrix (n x M): trajectories, original scale.
#' @param observed  numeric: observed prefix, original scale.
#' @param window    integer: number of most recent observed weeks compared (default 6).
#' @param n_keep    integer: trajectories kept (default 1000).
#' @return list(idx = kept row indices (random order), dist = MAE of every row,
#'   tol = largest kept MAE).
closest_trajectories <- function(traj, observed, window = 6, n_keep = 1000) {
  n <- length(observed); w <- seq(max(1, n - window + 1), n)
  d <- rowMeans(abs(sweep(traj[, w, drop = FALSE], 2, observed[w])))
  ok <- which(is.finite(d))
  idx <- ok[order(d[ok])][seq_len(min(n_keep, length(ok)))]
  list(idx = sample(idx), dist = d, tol = max(d[idx]))
}

#' Mean curves for parameter draws from the EB prior.
#'
#' @param bm      a "flu_bayes_pooled".
#' @param n_pool  integer: number of prior draws (default 20000).
#' @param seed    integer or NULL.
#' @return numeric matrix (<= n_pool x M) of scaled mean curves; draws whose warp overflows are dropped.
prior_curves <- function(bm, n_pool = 20000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  d <- length(bm$prior$m)
  theta <- sweep(matrix(stats::rnorm(n_pool * d), n_pool) %*% t(bm$prior$L), 2, bm$prior$m, `+`)
  Fm <- t(apply(theta, 1, function(th) bayes_curve(bm, th)))
  Fm[stats::complete.cases(Fm), , drop = FALSE]
}

#' Quantile forecast from a trajectory matrix.
#'
#' @param traj    numeric matrix (n x M).
#' @param n_obs   integer: observed prefix length.
#' @param levels  quantile levels.
#' @param ...     extra list elements.
#' @return list in the format of bayes_predict() (trajectories, quantiles, median, levels, n_obs, ...).
traj_forecast <- function(traj, n_obs, levels = flusight_levels, ...) {
  qs <- apply(traj, 2, stats::quantile, probs = levels, names = FALSE, type = 7)
  c(list(trajectories = traj, quantiles = qs, median = qs[which.min(abs(levels - 0.5)), ],
         levels = levels, n_obs = n_obs), list(...))
}

#' Unfiltered posterior, closeness-filtered posterior, and ABC forecasts for one prefix.
#'
#' @param bm          a "flu_bayes_pooled".
#' @param observed    numeric: observed prefix, original scale.
#' @param likelihood  "gaussian" or "negbin" (posterior likelihood and observation noise).
#' @param prior_Fm    optional matrix from prior_curves() (reused across prefixes; computed if NULL).
#' @param n_pool      integer: draws before filtering (default 20000).
#' @param n_keep      integer: trajectories kept by the filter (default 1000).
#' @param window      integer: recent weeks used for closeness (default 6).
#' @param levels      quantile levels.
#' @param n_burn      integer: MCMC burn-in (default 3000).
#' @param seed        integer or NULL.
#' @return list(post, postfilt, abc) of traj_forecast() results; `postfilt` and `abc` carry `tol`
#'   (largest kept MAE); `post` carries `accept` and `min_ess` of the unthinned chain.
filter_forecasts <- function(bm, observed, likelihood = c("gaussian", "negbin"), prior_Fm = NULL,
                             n_pool = 20000, n_keep = 1000, window = 6, levels = flusight_levels,
                             n_burn = 3000, seed = NULL) {
  likelihood <- match.arg(likelihood)
  if (!is.null(seed)) set.seed(seed)
  n_obs <- length(observed)
  if (is.null(prior_Fm)) prior_Fm <- prior_curves(bm, n_pool)
  post <- bayes_posterior(bm, observed, likelihood = likelihood, n_draws = n_pool, n_burn = n_burn, thin = 1)
  Fp <- t(apply(post$theta, 1, function(th) bayes_curve(bm, th)))
  tp <- bayes_noise(bm, Fp, likelihood)
  ta <- bayes_noise(bm, prior_Fm, likelihood)
  kp <- closest_trajectories(tp, observed, window, n_keep)
  ka <- closest_trajectories(ta, observed, window, n_keep)
  list(post = traj_forecast(tp[sample(nrow(tp)), , drop = FALSE], n_obs, levels,
                            accept = post$accept, min_ess = min(post$ess)),
       postfilt = traj_forecast(tp[kp$idx, , drop = FALSE], n_obs, levels, tol = kp$tol),
       abc = traj_forecast(ta[ka$idx, , drop = FALSE], n_obs, levels, tol = ka$tol))
}

# ---------------------------------------------------------------------------
#' Retrospective validation of the filtered forecasts (same folds and scores as validate_bayes_pooled()).
#'
#' Per fold and pool: fit_bayes_pooled() once and prior_curves() once; then for every prefix in
#' n_obs_grid and every likelihood, filter_forecasts() gives configs
#' post_<pool>_<lik>, postfilt_<pool>_<lik>, abc_<pool>_<lik>; plus the FluSight baseline.
#'
#' @param curve_sets, target, pools, likelihoods, horizons, scheme, min_train_seasons, cores, seed, verbose
#'   as in validate_bayes_pooled().
#' @param n_obs_grid  integer: prefix lengths (default 14:34, mid and late season).
#' @param n_pool, n_keep, window  passed to filter_forecasts().
#' @param plot_n_obs  integer: prefixes whose forecasts (quantiles + 50 trajectories) are kept for plots.
#' @return list(scheme, scores, diagnostics (per run: accept, min_ess, tol), forecasts (for plot_n_obs),
#'   truth).
validate_bayes_filter <- function(curve_sets, target = "nhsn:nation",
                                  pools = list(all = c("nhsn", "ili"), nhsn = "nhsn"),
                                  likelihoods = c("gaussian", "negbin"), n_obs_grid = 14:34, horizons = 1:4,
                                  scheme = c("loso", "rolling"), min_train_seasons = 2, n_pool = 20000,
                                  n_keep = 1000, window = 6, plot_n_obs = c(18, 26), cores = 1, seed = 1,
                                  verbose = TRUE) {
  scheme <- match.arg(scheme)
  force(curve_sets); force(pools); force(likelihoods); force(n_obs_grid); force(horizons)
  force(n_pool); force(n_keep); force(window); force(plot_n_obs); force(seed); force(target)
  tgt_seasons <- colnames(curve_sets[[target]])
  all_seasons <- sort(unique(unlist(lapply(curve_sets, colnames))))
  folds <- list()
  for (s in tgt_seasons) {
    tr <- if (scheme == "loso") setdiff(all_seasons, s) else all_seasons[all_seasons < s]
    if (sum(tgt_seasons %in% tr) >= min_train_seasons) folds[[s]] <- list(heldout = s, train = tr)
  }
  if (!length(folds)) stop("No folds with at least ", min_train_seasons, " target training seasons.")
  src <- sub(":.*$", "", names(curve_sets))

  run_fold <- function(f) {
    quiet <- function(expr) withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"))
    train <- lapply(curve_sets, function(C) C[, intersect(colnames(C), f$train), drop = FALSE])
    keep <- vapply(train, ncol, integer(1)) > 0
    truth <- curve_sets[[target]][, f$heldout]
    hist <- lapply(seq_len(ncol(train[[target]])), function(j) train[[target]][, j])
    rows <- list(); diag_rows <- list(); fcs <- list()
    add <- function(cfg, n_obs, q, levels) {
      for (k in seq_along(horizons)) {
        wk <- n_obs + horizons[k]
        if (wk > length(truth)) next
        qq <- q[, k]; y <- truth[wk]; med <- qq[which.min(abs(levels - 0.5))]
        rows[[length(rows) + 1]] <<- data.frame(heldout = f$heldout, n_obs = n_obs, fraction = n_obs / length(truth),
                                                horizon = horizons[k], week = wk, config = cfg, truth = y, median = med,
                                                wis = wis_score(qq, levels, y), ae = abs(med - y),
                                                cov50 = covers(qq, levels, y, 0.5), cov95 = covers(qq, levels, y, 0.95))
      }
    }
    for (pn in names(pools)) {
      sets <- names(curve_sets)[keep & src %in% pools[[pn]]]
      bm <- quiet(fit_bayes_pooled(train[sets], target = target))
      prior_Fm <- prior_curves(bm, n_pool, seed = seed)
      for (n_obs in n_obs_grid) {
        obs <- truth[seq_len(n_obs)]
        for (lk in likelihoods) {
          ff <- filter_forecasts(bm, obs, lk, prior_Fm = prior_Fm, n_pool = n_pool, n_keep = n_keep,
                                 window = window, seed = seed + n_obs)
          for (m in names(ff)) {
            cfg <- sprintf("%s_%s_%s", m, pn, lk)
            add(cfg, n_obs, ff[[m]]$quantiles[, pmin(n_obs + horizons, length(truth)), drop = FALSE], ff[[m]]$levels)
            if (n_obs %in% plot_n_obs) {
              fcs[[paste(f$heldout, n_obs, cfg, sep = "@")]] <- list(quantiles = ff[[m]]$quantiles, levels = ff[[m]]$levels,
                                                                     n_obs = n_obs, trajectories = ff[[m]]$trajectories[1:50, , drop = FALSE])
            }
          }
          diag_rows[[length(diag_rows) + 1]] <- data.frame(heldout = f$heldout, n_obs = n_obs, pool = pn, likelihood = lk,
                                                           accept = ff$post$accept, min_ess = ff$post$min_ess,
                                                           tol_postfilt = ff$postfilt$tol, tol_abc = ff$abc$tol,
                                                           recent_mean = mean(utils::tail(obs, window)))
        }
      }
    }
    for (n_obs in n_obs_grid) {
      set.seed(seed + n_obs)
      add("flusight_baseline", n_obs, flusight_baseline(hist, truth[seq_len(n_obs)], horizons), flusight_levels)
    }
    list(rows = rows, diag = diag_rows, fcs = fcs, truth = truth)
  }

  if (cores > 1) {
    cl <- parallel::makeCluster(min(cores, length(folds)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    r_files <- normalizePath(list.files("R", pattern = "\\.R$", full.names = TRUE))
    parallel::clusterCall(cl, function(files) { for (ff in files) source(ff); NULL }, r_files)
    if (verbose) message(sprintf("[filter %s] running %d folds on %d workers", scheme, length(folds), length(cl)))
    res <- parallel::parLapplyLB(cl, folds, run_fold)
  } else {
    res <- lapply(folds, function(f) { if (verbose) message(sprintf("[filter %s] held-out %s", scheme, f$heldout)); run_fold(f) })
  }
  list(scheme = scheme,
       scores = do.call(rbind, do.call(c, unname(lapply(res, `[[`, "rows")))),
       diagnostics = do.call(rbind, do.call(c, unname(lapply(res, `[[`, "diag")))),
       forecasts = do.call(c, unname(lapply(res, `[[`, "fcs"))),
       truth = stats::setNames(lapply(res, `[[`, "truth"), names(folds)))
}

# ---------------------------------------------------------------------------
# Plots.

filter_method_cols <- c(post = "firebrick", postfilt = "dodgerblue3", abc = "darkorange", flusight_baseline = "grey40")

#' Validation plot: one panel per pool x likelihood, mean WIS by prefix length for post / postfilt / abc
#' and the baseline, with overall relative WIS and 95% coverage in the legend.
#'
#' @param val    validate_bayes_filter() result.
#' @param file   PNG path.
#' @return invisible(file).
plot_filter_validation <- function(val, file) {
  sc <- val$scores
  ov <- summarise_bayes_scores(sc, character(0))
  combos <- unique(sub("^[a-z]+_", "", sc$config[sc$config != "flusight_baseline"]))
  by_n <- stats::aggregate(wis ~ n_obs + config, data = sc, FUN = mean)
  with_png(file, 1600, 1000, {
    graphics::par(mfrow = c(2, ceiling(length(combos) / 2)), mar = c(4, 4.5, 3, 1))
    for (cb in combos) {
      cfgs <- c(paste0(c("post", "postfilt", "abc"), "_", cb), "flusight_baseline")
      d <- by_n[by_n$config %in% cfgs, ]
      graphics::plot(NA, xlim = range(d$n_obs), ylim = range(0, d$wis), xlab = "weeks observed",
                     ylab = "mean WIS (horizons 1-4)", main = sprintf("%s: %s", val$scheme, cb))
      lab <- character(0)
      for (cf in cfgs) {
        m <- if (cf == "flusight_baseline") cf else sub("_.*$", "", cf)
        graphics::lines(d$n_obs[d$config == cf], d$wis[d$config == cf], col = filter_method_cols[m], lwd = 2)
        o <- ov[ov$config == cf, ]
        lab <- c(lab, sprintf("%s  rel WIS %.2f, cov95 %.2f", m, o$rel_wis, o$cov95))
      }
      graphics::legend("topright", lab, col = filter_method_cols, lwd = 2, bty = "n", cex = 0.85)
    }
  })
}

#' Side-by-side fan charts (post | postfilt | abc) for one held-out season, prefix and pool x likelihood.
#'
#' @param fcs    named list (post, postfilt, abc) of forecasts as stored by validate_bayes_filter().
#' @param truth  numeric: full truth curve.
#' @param file   PNG path.
#' @param main   title prefix.
#' @return invisible(file).
plot_filter_fans <- function(fcs, truth, file, main = "") {
  yl <- range(0, truth, unlist(lapply(fcs, function(f) f$quantiles[which.min(abs(f$levels - 0.975)), ])), na.rm = TRUE)
  with_png(file, 1800, 550, {
    graphics::par(mfrow = c(1, length(fcs)), mar = c(4, 4.5, 3, 1))
    for (m in names(fcs)) {
      pr <- fcs[[m]]; x <- seq_len(ncol(pr$quantiles))
      q <- function(p) pr$quantiles[which.min(abs(pr$levels - p)), ]
      graphics::plot(x, q(0.5), type = "n", ylim = yl, xlab = "week", ylab = "weekly admissions",
                     main = sprintf("%s [%s]", main, m))
      for (i in seq_len(nrow(pr$trajectories))) graphics::lines(x, pr$trajectories[i, ], col = grDevices::adjustcolor("grey50", 0.15))
      graphics::polygon(c(x, rev(x)), c(q(0.025), rev(q(0.975))), col = grDevices::adjustcolor(filter_method_cols[m], 0.15), border = NA)
      graphics::polygon(c(x, rev(x)), c(q(0.25), rev(q(0.75))), col = grDevices::adjustcolor(filter_method_cols[m], 0.3), border = NA)
      graphics::lines(x, q(0.5), col = filter_method_cols[m], lwd = 2)
      graphics::lines(x, truth, lwd = 1.5)
      graphics::points(seq_len(pr$n_obs), truth[seq_len(pr$n_obs)], pch = 19, cex = 0.6)
      graphics::abline(v = pr$n_obs + 0.5, lty = 3)
    }
  })
}
