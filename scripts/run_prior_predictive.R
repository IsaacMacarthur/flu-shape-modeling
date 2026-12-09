# Prior predictive check for the empirical-Bayes pooled model (R/bayes_pooled.R).
#   Rscript scripts/run_prior_predictive.R
# For each national NHSN season held out LOSO-style (the season is removed from every curve set, as in
# validate_bayes_pooled()) and each pool {all, nhsn}:
#   1. Prior predictive: draw theta ~ N(m, Sigma), build mean curves f_theta (x Q) and NegBin
#      trajectories; locate the held-out truth's peak size, peak week, season total and number of
#      peaks in the prior predictive distribution (percentile; extreme if < 2.5% or > 97.5%).
#   2. Representability: least-squares fit of theta to the FULL held-out curve with no prior
#      (can the 3 phase + 3 amplitude component shape space reproduce the season at all?).
#   3. Prior plausibility: Mahalanobis distance of that best-fit theta under the prior
#      (chi-squared, d = 6 df), and where the national NHSN training scores sit relative to the
#      pooled prior mean (the prior mean pools states and ILI+, not just the target).
# Outputs: output/prior_predictive/ (CSV summaries + one PNG per fold and pool).

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
# `Rscript scripts/run_prior_predictive.R target` uses the target-only noise fit (fit_bayes_pooled(noise_source = "target"))
# and writes to output/prior_predictive_target_noise/; the default uses the pooled noise fit.
noise_source <- if ("target" %in% commandArgs(trailingOnly = TRUE)) "target" else "pooled"
out_dir <- file.path("output", if (noise_source == "target") "prior_predictive_target_noise" else "prior_predictive")
cat("Noise source:", noise_source, "\n")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

exclude_seasons <- c("2020-21")
target <- "nhsn:nation"
states <- c(tolower(state.abb), "dc")
ili_states <- sub("^ny$", "ny_minus_nyc", states)
pools <- list(all = c("nhsn", "ili"), nhsn = "nhsn")
n_prior <- 4000

nat <- fetch_flu_data("data", refresh = FALSE)
st_h <- fetch_state_nhsn(states, "data", refresh = FALSE)
st_l <- suppressWarnings(fetch_state_ili_plus(ili_states, "data", refresh = FALSE))
gH <- suppressWarnings(build_geo_matrices(c(list(nation = nat$nhsn[, c("date", "value")]), st_h),
                                          first_season = "2022-23", exclude_seasons = exclude_seasons))
gL <- suppressWarnings(build_geo_matrices(c(list(nation = nat$ili_plus[, c("date", "value")]), st_l),
                                          first_season = "0000", exclude_seasons = exclude_seasons))
curve_sets <- c(stats::setNames(gH$curves, paste0("nhsn:", names(gH$curves))),
                stats::setNames(gL$curves, paste0("ili:", names(gL$curves))))
src <- sub(":.*$", "", names(curve_sets))

# n_peaks(x): number of local maxima above 25% of max(x) separated by a trough that drops at least
# 15% of max(x) below the smaller of the two neighbouring peaks.
n_peaks <- function(x) {
  mx <- max(x); if (!is.finite(mx) || mx <= 0) return(0L)
  pk <- which(diff(sign(diff(c(-Inf, x, -Inf)))) == -2)
  pk <- pk[x[pk] > 0.25 * mx]
  if (length(pk) <= 1) return(length(pk))
  keep <- pk[1]
  for (p in pk[-1]) {
    q <- tail(keep, 1)
    if (min(x[q:p]) < min(x[q], x[p]) - 0.15 * mx) keep <- c(keep, p)
    else if (x[p] > x[q]) keep[length(keep)] <- p
  }
  length(keep)
}
stats_of <- function(x) c(peak_size = max(x), peak_week = which.max(x), total = sum(x), n_peaks = n_peaks(x))
pct <- function(draws, v) mean(draws < v) + 0.5 * mean(draws == v)   # mid-rank percentile

seasons <- colnames(curve_sets[[target]])
summ <- list(); fitrows <- list(); locrows <- list(); noise_rows <- list()
for (s in seasons) {
  truth <- curve_sets[[target]][, s]
  for (pn in names(pools)) {
    t0 <- Sys.time()
    train <- lapply(curve_sets[src %in% pools[[pn]]], function(C) C[, colnames(C) != s, drop = FALSE])
    train <- train[vapply(train, ncol, integer(1)) > 0]
    bm <- suppressWarnings(fit_bayes_pooled(train, target = target, noise_source = noise_source))
    g <- bm$noise$gaussian; nb <- bm$noise$nb
    noise_rows[[length(noise_rows) + 1]] <- data.frame(heldout = s, pool = pn, noise_source = noise_source,
      gauss_sd_pct_f0.1 = 100 * sqrt(g[1] + g[2] * 0.1 + g[3] * 0.01) / 0.1,
      gauss_sd_pct_f1 = 100 * sqrt(sum(g)), nb_cv_pct_f0.1 = 100 * sqrt(nb[1] + nb[2] / 0.1),
      nb_cv_pct_f1 = 100 * sqrt(nb[1] + nb[2]))
    d <- length(bm$prior$m)

    # 1. prior predictive
    Z <- matrix(stats::rnorm(n_prior * d), n_prior)
    TH <- sweep(Z %*% t(bm$prior$L), 2, bm$prior$m, `+`)
    Fm <- t(apply(TH, 1, function(th) bayes_curve(bm, th)))
    ok <- stats::complete.cases(Fm); Fm <- Fm[ok, , drop = FALSE]
    mean_curves <- bm$Q * Fm
    traj <- bayes_noise(bm, Fm, "negbin")
    S_prior <- t(apply(mean_curves, 1, stats_of))
    st <- stats_of(truth)
    for (k in names(st)) {
      summ[[length(summ) + 1]] <- data.frame(heldout = s, pool = pn, stat = k, truth = st[[k]],
        prior_q025 = stats::quantile(S_prior[, k], 0.025), prior_median = stats::median(S_prior[, k]),
        prior_q975 = stats::quantile(S_prior[, k], 0.975), percentile = pct(S_prior[, k], st[[k]]),
        row.names = NULL)
    }
    wk_cov <- mean(truth >= apply(traj, 2, stats::quantile, 0.025) & truth <= apply(traj, 2, stats::quantile, 0.975))

    # 2. representability (no prior) and 3. prior plausibility
    y <- truth / bm$Q
    sse <- function(th) { f <- bayes_curve(bm, th); v <- sum((f - y)^2); if (is.finite(v)) v else 1e10 }
    starts <- rbind(bm$prior$m, TH[ok, , drop = FALSE][order(rowSums((Fm - matrix(y, nrow(Fm), length(y), byrow = TRUE))^2))[1:10], ])
    fits <- lapply(seq_len(nrow(starts)), function(i) stats::optim(starts[i, ], sse, method = "BFGS", control = list(maxit = 500)))
    best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
    f_best <- bm$Q * bayes_curve(bm, best$par)
    zb <- forwardsolve(bm$prior$L, best$par - bm$prior$m)
    d2 <- sum(zb^2)
    # MAP given the FULL season (likelihood + prior): the prior-closest good fit, per likelihood
    zst <- rbind(rep(0, d), zb, forwardsolve(bm$prior$L, t(starts[-1, , drop = FALSE]) - bm$prior$m) |> t())
    map_fit <- function(lk) {
      nlp_full <- function(z) { th <- bm$prior$m + drop(bm$prior$L %*% z)
        v <- -bayes_loglik(bm, bayes_curve(bm, th), truth, lk) + 0.5 * sum(z^2); if (is.finite(v)) v else 1e10 }
      mf <- lapply(seq_len(nrow(zst)), function(i) stats::optim(zst[i, ], nlp_full, method = "BFGS", control = list(maxit = 500)))
      z <- mf[[which.min(vapply(mf, `[[`, numeric(1), "value"))]]$par
      list(z = z, f = bm$Q * bayes_curve(bm, bm$prior$m + drop(bm$prior$L %*% z)))
    }
    mg <- map_fit("gaussian"); mn <- map_fit("negbin")
    zm <- mg$z; f_map <- mg$f
    # reference: in-sample reconstruction error of the target's training curves
    tf <- bm$train_fit[bm$train_fit$set == target, ]
    fitrows[[length(fitrows) + 1]] <- data.frame(
      heldout = s, pool = pn, n_curves = ncol(do.call(cbind, unname(train))),
      best_rel_rmse = sqrt(mean((f_best - truth)^2)) / max(truth),
      train_target_rel_rmse_median = stats::median(tf$rel_rmse),
      best_peak_size = max(f_best), true_peak_size = max(truth),
      best_peak_week = which.max(f_best), true_peak_week = which.max(truth),
      mahal_d2 = d2, mahal_pct = stats::pchisq(d2, d), max_abs_z = max(abs(zb)),
      map_rel_rmse = sqrt(mean((f_map - truth)^2)) / max(truth), map_peak_size = max(f_map),
      map_peak_week = which.max(f_map), map_mahal_d2 = sum(zm^2), map_mahal_pct = stats::pchisq(sum(zm^2), d),
      map_nb_rel_rmse = sqrt(mean((mn$f - truth)^2)) / max(truth), map_nb_peak_size = max(mn$f),
      map_nb_peak_week = which.max(mn$f), map_nb_mahal_pct = stats::pchisq(sum(mn$z^2), d),
      prior_95pi_weekly_coverage = wk_cov)

    # where the national NHSN training scores sit relative to the pooled prior (in prior-SD units)
    S <- cbind(bm$pm$phase$scores, bm$pm$amp$scores)
    it <- bm$pm$set == target
    sdv <- sqrt(diag(bm$prior$Sigma))
    locrows[[length(locrows) + 1]] <- data.frame(heldout = s, pool = pn, score = names(bm$prior$m),
      target_train_mean_sd = round((colMeans(S[it, , drop = FALSE]) - bm$prior$m) / sdv, 2),
      heldout_bestfit_sd = round((best$par - bm$prior$m) / sdv, 2), row.names = NULL)

    # plot
    png(file.path(out_dir, sprintf("prior_predictive_%s_%s.png", s, pn)), 1400, 520)
    graphics::layout(matrix(1:3, 1), widths = c(2.2, 1, 1)); graphics::par(mar = c(4, 4.5, 3, 1))
    qs <- apply(traj, 2, stats::quantile, c(0.025, 0.25, 0.5, 0.75, 0.975))
    yl <- c(0, max(qs[5, ], truth, f_best))
    graphics::plot(seq_along(truth), truth, type = "n", ylim = yl, xlab = "season week", ylab = "weekly admissions",
                   main = sprintf("%s held out, pool = %s: prior predictive (no data)", s, pn))
    graphics::polygon(c(seq_along(truth), rev(seq_along(truth))), c(qs[1, ], rev(qs[5, ])), col = grDevices::adjustcolor("steelblue", 0.15), border = NA)
    graphics::polygon(c(seq_along(truth), rev(seq_along(truth))), c(qs[2, ], rev(qs[4, ])), col = grDevices::adjustcolor("steelblue", 0.3), border = NA)
    for (i in 1:40) graphics::lines(mean_curves[i, ], col = grDevices::adjustcolor("grey30", 0.25))
    graphics::lines(f_best, col = "darkorange", lwd = 2, lty = 2)
    graphics::lines(f_map, col = "forestgreen", lwd = 2, lty = 4)
    graphics::lines(mn$f, col = "purple", lwd = 2, lty = 3)
    graphics::lines(truth, lwd = 2.5)
    graphics::legend("topright", c("truth", "best fit in shape space (no prior)", "full-season MAP, gaussian", "full-season MAP, negbin",
                                   "prior draws (mean curves)", "prior 50% / 95% PI"),
                     col = c("black", "darkorange", "forestgreen", "purple", "grey30", "steelblue"), lty = c(1, 2, 4, 3, 1, NA),
                     pch = c(NA, NA, NA, NA, NA, 15), lwd = c(2.5, 2, 2, 2, 1, NA), bty = "n", cex = 0.9)
    graphics::mtext(sprintf("best fit: rel RMSE %.3f, Mahalanobis pct %.3f | MAP: rel RMSE %.3f, Mahalanobis pct %.3f",
                            sqrt(mean((f_best - truth)^2)) / max(truth), stats::pchisq(d2, d),
                            sqrt(mean((f_map - truth)^2)) / max(truth), stats::pchisq(sum(zm^2), d)), side = 3, line = 0.2, cex = 0.8)
    graphics::hist(log10(S_prior[, "peak_size"]), 40, col = "grey85", border = "white", main = "peak size", xlab = "log10 peak admissions")
    graphics::abline(v = log10(st[["peak_size"]]), lwd = 3)
    graphics::hist(S_prior[, "peak_week"], breaks = 0:52 + 0.5, col = "grey85", border = "white", main = "peak week", xlab = "season week")
    graphics::abline(v = st[["peak_week"]], lwd = 3)
    grDevices::dev.off()
    message(sprintf("%s / %s done in %.0fs", s, pn, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}
summ <- do.call(rbind, summ); fitrows <- do.call(rbind, fitrows); locrows <- do.call(rbind, locrows)
fmt <- function(d) { n <- vapply(d, is.numeric, logical(1)); d[n] <- lapply(d[n], signif, 3); d }
cat("\n=== 1. Held-out season statistics within the prior predictive (percentile; extreme < 0.025 or > 0.975) ===\n")
print(fmt(summ), row.names = FALSE)
cat("\n=== 2/3. Best fit in shape space (no prior) and its prior plausibility ===\n")
print(fmt(fitrows), row.names = FALSE)
cat("\n=== Score locations in prior-SD units: national NHSN training mean, and held-out best fit ===\n")
print(stats::reshape(locrows, idvar = c("heldout", "pool"), timevar = "score", direction = "wide"), row.names = FALSE)
noise_rows <- do.call(rbind, noise_rows)
cat("\n=== Noise level used by the likelihood (SD or CV as % of the mean, at scaled level f = 0.1 and 1) ===\n")
print(fmt(noise_rows), row.names = FALSE)
write.csv(noise_rows, file.path(out_dir, "prior_predictive_noise.csv"), row.names = FALSE)
write.csv(summ, file.path(out_dir, "prior_predictive_stats.csv"), row.names = FALSE)
write.csv(fitrows, file.path(out_dir, "prior_predictive_bestfit.csv"), row.names = FALSE)
write.csv(locrows, file.path(out_dir, "prior_predictive_score_location.csv"), row.names = FALSE)
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
