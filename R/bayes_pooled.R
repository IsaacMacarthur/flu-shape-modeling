# Bayesian pooled shape model (empirical Bayes, joint phase-amplitude).
#
# Built on the pooled model of R/pooled.R: every curve set (source x geography)
# is Q95-scaled, all curves share one template, one amplitude FPCA basis and
# one phase CLR basis.  The Bayesian layer, for the target (national NHSN):
#
#   theta = (c, xi)                        phase scores c (Kp), amplitude scores xi (Ka)
#   theta ~ N(m, Sigma)                    m, Sigma = sample mean / covariance of the
#                                          pooled training scores (empirical Bayes; the
#                                          phase-amplitude cross-covariance is kept, so
#                                          phase and amplitude are modelled jointly)
#   gamma_c = clr_to_warp(h_mean + B c)    warp
#   f_theta(s) = max(mu(gamma_c^{-1}(s)) + Phi(gamma_c^{-1}(s)) xi, 0)   mean curve, scaled
#   likelihood of the observed prefix y_1..n (original counts), Q = Q_target:
#     "gaussian": y_j / Q ~ N(f_j, a + b f_j + c f_j^2)
#     "ar1" / "ar1_target": log(y_j / Q + c0) = log(f_j + c0) + d_j + e_j, d AR(1), e independent
#                 (pooled_bayes_AR1, constant deviation size); "ar_lds" / "ar_lds_target": the same
#                 with a level-dependent deviation size (pooled_ar_lds).  See R/bayes_ar1.R.
#     "negbin"  : y_j ~ NegBin(mean = Q f_j, size = 1 / (k0 + k1 / f_j))
#                 i.e. the squared CV of the extra-Poisson noise is k0 + k1 / f_j:
#                 scale-free across sets, with larger relative noise off-season.  A
#                 single size parameter fitted the training residuals badly (~70%
#                 relative misfit off-season vs ~10% at the peak).
#
# Empirical-Bayes noise parameters are fitted by maximum likelihood to the
# residuals of the training curves around their own K-component
# reconstructions f_theta_i:
#   (a, b, c) from all pooled curves on the scaled scale;
#   (k0, k1) from the NHSN curves only (counts; ILI+ is not count data).
# The posterior of theta given the prefix is sampled with an adaptive
# random-walk Metropolis started at the posterior mode.  Predictive
# trajectories add observation noise to f_theta for every posterior draw.
# Basis, template and noise parameters are plug-in (no uncertainty).

flusight_levels <- c(0.01, 0.025, seq(0.05, 0.95, by = 0.05), 0.975, 0.99)

#' Mean curve(s) on the scaled scale for score vector(s) theta, evaluated at times s.
#'
#' @param bm     a "flu_bayes_pooled" model (uses t01, mu, basis, h_mean, h_basis, ic, ix).
#' @param theta  numeric vector (Kp + Ka): phase scores then amplitude scores.
#' @param s      numeric vector of unit times (default bm$t01).
#' @return Numeric vector (length(s)): f_theta(s) >= 0.
bayes_curve <- function(bm, theta, s = bm$t01) {
  gam <- clr_to_warp(bm$h_mean + drop(bm$h_basis %*% theta[bm$ic]), bm$t01)
  if (any(!is.finite(gam))) return(rep(NA_real_, length(s)))   # overflow for extreme scores
  treg <- stats::approx(gam, bm$t01, xout = s, ties = "ordered", rule = 2)$y   # gamma^{-1}(s)
  reg <- bm$mu + drop(bm$basis %*% theta[bm$ix])
  pmax(stats::approx(bm$t01, reg, xout = treg, rule = 2)$y, 0)
}

#' Log-likelihood of an observed prefix under one likelihood.
#'
#' @param bm          a "flu_bayes_pooled" model.
#' @param f           numeric vector: model mean on the scaled scale at the observed times.
#' @param y           numeric vector (same length): observed values, original scale.
#' @param likelihood  "gaussian" or "negbin".
#' @return Numeric scalar.
bayes_loglik <- function(bm, f, y, likelihood) {
  Q <- bm$Q
  if (likelihood == "gaussian") {
    g <- bm$noise$gaussian
    sum(stats::dnorm(y / Q, f, sqrt(g[1] + g[2] * f + g[3] * f^2), log = TRUE))
  } else {
    sum(stats::dnbinom(round(y), size = nb_size(bm$noise$nb, f), mu = pmax(Q * f, 0.5), log = TRUE))
  }
}

#' Negative-binomial size for scaled mean level f: 1 / (k0 + k1 / f), f floored at 1e-3.
#'
#' @param k  numeric c(k0, k1).
#' @param f  numeric: scaled mean level(s).
#' @return numeric, same shape as f.
nb_size <- function(k, f) 1 / (k[1] + k[2] / pmax(f, 1e-3))

#' Empirical-Bayes noise parameters from training residuals.
#'
#' @param F, X   numeric matrices (M x N): fitted and observed training curves, scaled scale.
#' @param Qs     numeric (N): scaling constant of each curve's set.
#' @param is_count logical (N): curve is count data (NHSN) and enters the NB dispersion fit.
#' @return list(gaussian = c(a, b, c), nb = c(k0, k1) NB dispersion parameters, nb_n = number of
#'   count curves used).
fit_bayes_noise <- function(F, X, Qs, is_count) {
  f <- as.vector(F); x <- as.vector(X)
  nll_g <- function(p) { v <- exp(p[1]) + exp(p[2]) * f + exp(p[3]) * f^2; -sum(stats::dnorm(x, f, sqrt(v), log = TRUE)) }
  r2 <- mean((x - f)^2)
  og <- stats::optim(log(c(r2 / 3, r2 / 3, r2 / 3)), nll_g, control = list(maxit = 2000))
  nb <- c(NA_real_, NA_real_)
  if (any(is_count)) {
    Fc <- F[, is_count, drop = FALSE]
    Y <- round(sweep(X[, is_count, drop = FALSE], 2, Qs[is_count], `*`))
    Mu <- pmax(sweep(Fc, 2, Qs[is_count], `*`), 0.5)
    nll_nb <- function(p) -sum(stats::dnbinom(Y, size = nb_size(exp(p), Fc), mu = Mu, log = TRUE))
    nb <- exp(stats::optim(log(c(0.01, 0.001)), nll_nb, control = list(maxit = 2000))$par)
  }
  list(gaussian = exp(og$par), nb = nb, nb_n = sum(is_count),
       ar1 = fit_ar1_noise(F, X, Qs, is_count),                            # pooled_bayes_AR1
       ar_lds = fit_ar1_noise(F, X, Qs, is_count, level_dependent = TRUE))  # pooled_ar_lds (R/bayes_ar1.R)
}

#' Fit the empirical-Bayes pooled model.
#'
#' Fits fit_pooled_model() (bases, registration, and the tuned penalties used by the frequentist
#' point forecast), then the EB joint score prior and noise parameters.
#'
#' @param curve_sets  named list of (week x season) matrices, names "source:geo" (see fit_pooled_model()).
#' @param target      character: target set (default "nhsn:nation").
#' @param count_source character: source prefix whose curves are counts (default "nhsn").
#' @param noise_source "pooled" (default): noise parameters fitted to all pooled training curves;
#'   "target": noise parameters fitted to the target set's training curves only (`noise_target`).
#' @param ...         passed to fit_pooled_model() (e.g. tune, n_amp_components).
#' @return Object of class "flu_bayes_pooled": a list with
#'     - `pm`         the fitted "flu_pooled_model".
#'     - `t01`, `M`, `Q` (target scaling constant), `target`.
#'     - `mu`, `basis`, `h_mean`, `h_basis`  amplitude mean/basis, phase CLR mean/basis.
#'     - `ic`, `ix`   indices of phase / amplitude scores in theta.
#'     - `prior`      list: m (mean), Sigma (covariance), L (lower Cholesky factor), cor (correlation).
#'     - `noise`      the fit_bayes_noise() result used by the likelihood (per noise_source); also
#'                    `noise_pooled` and `noise_target` (both fits) and `noise_source`.
#'     - `train_fit`  list: per-curve relative RMSE of the K-component reconstructions.
fit_bayes_pooled <- function(curve_sets, target = "nhsn:nation", count_source = "nhsn",
                             noise_source = c("pooled", "target"), ...) {
  noise_source <- match.arg(noise_source)
  pm <- fit_pooled_model(curve_sets, target = target, ...)
  Kp <- pm$phase$K; Ka <- pm$amp$K
  S <- cbind(pm$phase$scores, pm$amp$scores)
  colnames(S) <- c(paste0("phase", seq_len(Kp)), paste0("amp", seq_len(Ka)))
  m <- colMeans(S)
  Sigma <- stats::cov(S) + diag(1e-8 * max(diag(stats::cov(S))), ncol(S))
  bm <- list(pm = pm, t01 = pm$t01, M = pm$M, Q = unname(pm$scaling$Q[target]), target = target,
             mu = pm$amp$mu, basis = pm$amp$basis, h_mean = pm$phase$mean, h_basis = pm$phase$basis,
             ic = seq_len(Kp), ix = Kp + seq_len(Ka),
             prior = list(m = m, Sigma = Sigma, L = t(chol(Sigma)), cor = stats::cov2cor(Sigma)))
  class(bm) <- "flu_bayes_pooled"
  X <- do.call(cbind, unname(pm$data$scaled))
  F <- vapply(seq_len(nrow(S)), function(i) bayes_curve(bm, S[i, ]), numeric(pm$M))
  Qs <- unname(pm$scaling$Q[pm$set])
  is_count <- startsWith(pm$set, paste0(count_source, ":"))
  bm$noise_pooled <- fit_bayes_noise(F, X, Qs, is_count)
  it <- pm$set == target
  bm$noise_target <- fit_bayes_noise(F[, it, drop = FALSE], X[, it, drop = FALSE], Qs[it], rep(TRUE, sum(it)))
  # pooled_ar_lds hybrid: shape of s(x) from the pool, rho / s_inf / reporting noise from the target.
  bm$noise_pooled$ar_lds_pool <- bm$noise_pooled$ar_lds
  bm$noise_pooled$ar_lds <- fit_ar1_noise(F[, it, drop = FALSE], X[, it, drop = FALSE], Qs[it], rep(TRUE, sum(it)),
                                          level_dependent = TRUE, shape = bm$noise_pooled$ar_lds_pool)
  bm$noise_source <- noise_source
  bm$noise <- if (noise_source == "target") bm$noise_target else bm$noise_pooled
  bm$train_fit <- data.frame(set = pm$set, season = pm$season,
                             rel_rmse = sqrt(colMeans((X - F)^2)) / apply(X, 2, max))
  bm
}

#' Print a summary of an EB pooled model.
#'
#' @param x    a "flu_bayes_pooled".
#' @param ...  ignored.
#' @return `x` invisibly.
print.flu_bayes_pooled <- function(x, ...) {
  cat(sprintf("Empirical-Bayes pooled model: %d curves, target %s (Q = %.4g)\n", length(x$pm$set), x$target, x$Q))
  cat(sprintf("  Kp = %d phase, Ka = %d amplitude scores; joint prior N(m, Sigma)\n", length(x$ic), length(x$ix)))
  cat("  prior correlation (phase rows x amplitude cols):\n")
  print(round(x$prior$cor[x$ic, x$ix, drop = FALSE], 2))
  g <- x$noise$gaussian; gt <- x$noise_target$gaussian
  cat(sprintf("  Gaussian noise var = %.3g + %.3g f + %.3g f^2 (pooled) | %.3g + %.3g f + %.3g f^2 (target alone)\n",
              g[1], g[2], g[3], gt[1], gt[2], gt[3]))
  nb <- x$noise$nb; nt <- x$noise_target$nb
  cat(sprintf("  NegBin extra-Poisson CV^2 = %.3g + %.3g / f (pooled, %d count curves) | %.3g + %.3g / f (target alone)\n",
              nb[1], nb[2], x$noise$nb_n, nt[1], nt[2]))
  a <- x$noise$ar1; at <- x$noise_target$ar1
  if (!is.null(a))
    cat(sprintf("  AR(1) log-scale (pooled, %d curves): rho = %.3f, sigma_d = %.3f, c0 = %.4f, sigma_e = %.3f, kappa = %.3g, sigma_ili = %.3f\n                  (target alone): rho = %.3f, sigma_d = %.3f, c0 = %.4f, sigma_e = %.3f, kappa = %.3g\n",
                a$n_curves, a$rho, a$sigma_d, a$c0, a$sigma_e, a$kappa, a$sigma_ili, at$rho, at$sigma_d, at$c0, at$sigma_e, at$kappa))
  lds <- list("hybrid, used by ar_lds" = x$noise_pooled$ar_lds, "pooled only (shape source)" = x$noise_pooled$ar_lds_pool,
              "target alone, ar_lds_target" = x$noise_target$ar_lds)
  for (nm in names(lds)) {
    l <- lds[[nm]]; if (is.null(l)) next
    cat(sprintf("  AR(1) level-dependent (%s): rho = %.3f, s_inf = %.3f, s_0 = %.3f, c1 = %.3g, c0 = %.4f, kappa = %.3g; s at level 0/0.1/0.5/1 = %s\n",
                nm, l$rho, l$s_inf, l$s_0, l$c1, l$c0, l$kappa, paste(sprintf("%.2f", ar_sd(l, c(0, 0.1, 0.5, 1))), collapse = "/")))
  }
  invisible(x)
}

#' Sample the posterior of theta given an observed prefix.
#'
#' Whitened coordinates z (theta = m + L z, prior z ~ N(0, I)).  The mode is found by BFGS from
#' several starts; the proposal covariance is (2.38^2 / d) H^{-1} at the mode, rescaled during
#' burn-in towards 23.4% acceptance; after burn-in the chain is thinned to n_draws.
#'
#' @param bm          a "flu_bayes_pooled".
#' @param y           numeric: observed prefix, original scale (NA dropped).
#' @param s           numeric: unit times of y (default the first length(y) grid points).
#' @param likelihood  "gaussian" or "negbin".
#' @param n_draws     integer: posterior draws kept (default 1000).
#' @param n_burn      integer: adaptive burn-in iterations (default 3000).
#' @param thin        integer: thinning (default 10).
#' @param seed        integer or NULL: RNG seed.
#' @param sampler     NULL (default): "adaptive" for the AR(1) likelihoods (ar_likelihoods), "rwm" for
#'   "gaussian" / "negbin" (default since 2026-12-02; earlier AR(1) runs used "rwm", so pass sampler = "rwm"
#'   to reproduce their saved draws).  "rwm": random walk with a fixed Hessian-shaped proposal and
#'   adaptive step size.  "adaptive": adaptive Metropolis (Haario, Saksman & Tamminen 2001) -- from a
#'   third of the way through burn-in, every 100 iterations the proposal shape is re-estimated from
#'   the chain's own draws (empirical covariance of the second half of the chain so far, small ridge),
#'   with the step size still tuned to 23.4% acceptance; frozen after burn-in.  Same iteration budget.
#' @return list(theta = n_draws x d matrix, accept = acceptance rate after burn-in,
#'   ess = effective sample sizes per coordinate (coda), mode = theta at the mode).
bayes_posterior <- function(bm, y, s = bm$t01[seq_along(y)], likelihood = c("gaussian", "negbin", "ar1", "ar1_target", "ar_lds", "ar_lds_pool", "ar_lds_target"),
                            n_draws = 1000, n_burn = 3000, thin = 10, seed = NULL, sampler = NULL) {
  likelihood <- match.arg(likelihood)
  sampler <- match.arg(sampler %||% if (likelihood %in% ar_likelihoods) "adaptive" else "rwm", c("rwm", "adaptive"))
  if (!is.null(seed)) set.seed(seed)
  ok <- !is.na(y); y <- y[ok]; s <- s[ok]
  d <- length(bm$prior$m)
  th <- function(z) bm$prior$m + drop(bm$prior$L %*% z)
  ll <- if (likelihood %in% ar_likelihoods) {
    pre <- ar1_prep(ar1_params(bm, likelihood), ar1_index(bm, s), y / bm$Q, bm$Q)   # covariance factorised once per prefix
    function(f) ar1_loglik(pre, f)
  } else function(f) bayes_loglik(bm, f, y, likelihood)
  lp <- function(z) ll(bayes_curve(bm, th(z), s)) - 0.5 * sum(z^2)
  nlp <- function(z) { v <- -lp(z); if (is.finite(v)) v else 1e10 }
  starts <- rbind(rep(0, d), diag(1.5, d)[bm$ic, , drop = FALSE], diag(-1.5, d)[bm$ic, , drop = FALSE])
  fits <- lapply(seq_len(nrow(starts)), function(i) stats::optim(starts[i, ], nlp, method = "BFGS"))
  z <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]$par
  H <- tryCatch(stats::optimHess(z, nlp), error = function(e) diag(d))
  Sp <- tryCatch(solve(H), error = function(e) diag(d))
  ev <- eigen((Sp + t(Sp)) / 2, symmetric = TRUE)
  Sp <- ev$vectors %*% diag(pmin(pmax(ev$values, 1e-4), 4), d) %*% t(ev$vectors)   # keep proposal sane
  R <- t(chol(Sp)) * 2.38 / sqrt(d)
  scale <- 1; cur <- lp(z)
  n_iter <- n_burn + n_draws * thin
  out <- matrix(NA_real_, n_draws, d); acc <- 0; acc_win <- 0; k <- 0
  adaptive <- sampler == "adaptive"
  if (adaptive) { hist_z <- matrix(NA_real_, n_burn, d); n_cov_updates <- 0L }
  for (it in seq_len(n_iter)) {
    prop <- z + scale * drop(R %*% stats::rnorm(d))
    lpp <- lp(prop)
    a <- is.finite(lpp) && log(stats::runif(1)) < lpp - cur
    if (a) { z <- prop; cur <- lpp }
    if (it <= n_burn) {
      acc_win <- acc_win + a
      if (adaptive) hist_z[it, ] <- z
      if (it %% 100 == 0) {
        scale <- scale * exp(acc_win / 100 - 0.234); acc_win <- 0
        # Adaptive Metropolis (Haario et al. 2001): from 1/3 of burn-in on, replace the Hessian-based
        # proposal shape with the empirical covariance of the second half of the chain so far (plus a
        # small ridge); the step size keeps adapting towards 23.4% acceptance.  Both are frozen after
        # burn-in, so the kept draws come from a fixed Metropolis kernel.
        if (adaptive && it >= n_burn / 3) {
          Ce <- stats::cov(hist_z[ceiling(it / 2):it, , drop = FALSE])
          Ue <- tryCatch(chol(Ce + diag(1e-6 + 1e-3 * mean(diag(Ce)), d)), error = function(e) NULL)
          if (!is.null(Ue)) { R_new <- t(Ue) * 2.38 / sqrt(d)
            # rescale so the switch does not change the overall step size abruptly
            scale <- scale * sqrt(sum(R^2) / sum(R_new^2)); R <- R_new; n_cov_updates <- n_cov_updates + 1L }
        }
      }
    } else {
      acc <- acc + a
      if ((it - n_burn) %% thin == 0) { k <- k + 1; out[k, ] <- th(z) }
    }
  }
  colnames(out) <- names(bm$prior$m)
  ess <- tryCatch(coda::effectiveSize(coda::mcmc(out)), error = function(e) rep(NA_real_, d))
  list(theta = out, accept = acc / (n_draws * thin), ess = ess, mode = th(fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]$par),
       sampler = sampler)
}

#' Posterior predictive trajectories and quantiles for a partially observed target season.
#'
#' @param bm          a "flu_bayes_pooled".
#' @param observed    numeric: observed prefix, original scale.
#' @param likelihood  "gaussian" or "negbin".
#' @param levels      numeric: quantile levels (default the 23 FluSight levels).
#' @param ...         passed to bayes_posterior() (n_draws, n_burn, thin, seed).
#' @return list with `trajectories` (n_draws x M, original scale, with observation noise),
#'   `mean_curves` (n_draws x M, original scale, no noise), `quantiles` (length(levels) x M),
#'   `median`, `levels`, `n_obs`, `posterior` (bayes_posterior() result).
bayes_predict <- function(bm, observed, likelihood = c("gaussian", "negbin", "ar1", "ar1_target", "ar_lds", "ar_lds_pool", "ar_lds_target"), levels = flusight_levels, ...) {
  likelihood <- match.arg(likelihood)
  post <- bayes_posterior(bm, observed, likelihood = likelihood, ...)
  Fm <- t(apply(post$theta, 1, function(th) bayes_curve(bm, th)))
  traj <- bayes_noise(bm, Fm, likelihood, observed = observed)
  qs <- apply(traj, 2, stats::quantile, probs = levels, names = FALSE, type = 7)
  list(trajectories = traj, mean_curves = bm$Q * Fm, quantiles = qs, median = qs[which.min(abs(levels - 0.5)), ],
       levels = levels, n_obs = length(observed), posterior = post)
}

#' Rebuild posterior predictive trajectories from stored theta draws (no refitting, no MCMC).
#'
#' Mean curves are exact. Observation noise is drawn fresh, so trajectories match the originals in
#' distribution but not draw for draw; for exact draws rerun bayes_predict() with the stored seed.
#'
#' @param bm          a "flu_bayes_pooled" (e.g. validate_bayes_pooled()$models[[heldout]][[pool]]).
#' @param theta       numeric matrix (n_draws x d): posterior draws (e.g. a stored forecast's `theta`).
#' @param likelihood  "gaussian", "negbin", or an AR(1) model: "ar1" / "ar1_target" (pooled_bayes_AR1) or "ar_lds" / "ar_lds_pool" / "ar_lds_target" (pooled_ar_lds: hybrid / pooled-only / target-only noise); "_target" = noise fitted to the target only.
#' @param seed        integer or NULL: RNG seed for the observation noise.
#' @param observed    numeric: the observed prefix (original scale). Required for the AR(1) likelihoods, whose
#'   trajectories are conditioned on it; ignored otherwise.
#' @return list with `trajectories` (with noise) and `mean_curves` (no noise), both n_draws x M, original scale.
bayes_trajectories <- function(bm, theta, likelihood = c("gaussian", "negbin", "ar1", "ar1_target", "ar_lds", "ar_lds_pool", "ar_lds_target"), seed = NULL, observed = NULL) {
  likelihood <- match.arg(likelihood)
  if (likelihood %in% ar_likelihoods && is.null(observed)) stop("AR(1) trajectories need the observed prefix (`observed`).")
  if (!is.null(seed)) set.seed(seed)
  Fm <- t(apply(theta, 1, function(th) bayes_curve(bm, th)))
  list(trajectories = bayes_noise(bm, Fm, likelihood, observed = observed), mean_curves = bm$Q * Fm)
}

#' Add observation noise to mean curves.
#'
#' @param bm          a "flu_bayes_pooled".
#' @param Fm          numeric matrix (n x M): mean curves on the scaled scale.
#' @param likelihood  "gaussian", "negbin", or an AR(1) model: "ar1" / "ar1_target" (pooled_bayes_AR1) or "ar_lds" / "ar_lds_pool" / "ar_lds_target" (pooled_ar_lds: hybrid / pooled-only / target-only noise); "_target" = noise fitted to the target only.
#' @param observed    numeric or NULL: observed prefix, original scale. Used only by the AR(1) likelihoods, whose
#'   trajectories are conditioned on it (NULL = unconditional AR(1) paths).
#' @return numeric matrix (n x M): trajectories on the original scale.
bayes_noise <- function(bm, Fm, likelihood, observed = NULL) {
  n <- nrow(Fm)
  if (likelihood %in% ar_likelihoods) {
    x_obs <- if (is.null(observed)) NULL else c(observed, rep(NA, ncol(Fm) - length(observed))) / bm$Q
    return(ar1_simulate(ar1_params(bm, likelihood), Fm, x_obs, bm$Q))
  }
  if (likelihood == "gaussian") {
    g <- bm$noise$gaussian
    bm$Q * pmax(Fm + matrix(stats::rnorm(length(Fm)), n) * sqrt(g[1] + g[2] * Fm + g[3] * Fm^2), 0)
  } else {
    matrix(stats::rnbinom(length(Fm), size = nb_size(bm$noise$nb, Fm), mu = pmax(bm$Q * Fm, 0.5)), n)
  }
}

# ---------------------------------------------------------------------------
# Baseline and scoring.

#' FluSight-style flat baseline.
#'
#' Median = last observed value; uncertainty from the symmetrised first differences of the
#' available history (training seasons + current prefix), propagated as a random walk over
#' horizons and truncated at 0 (as in the FluSight hub baseline).
#'
#' @param history  list of numeric vectors (training seasons), original scale.
#' @param observed numeric: current prefix.
#' @param horizons integer: weeks ahead (default 1:4).
#' @param levels   quantile levels.
#' @param n_sim    integer: random-walk simulations (default 10000).
#' @return matrix (length(levels) x length(horizons)) of quantiles.
flusight_baseline <- function(history, observed, horizons = 1:4, levels = flusight_levels, n_sim = 10000) {
  d <- unlist(c(lapply(history, diff), list(diff(observed))))
  d <- c(d, -d)
  last <- tail(observed, 1)
  sims <- matrix(sample(d, n_sim * max(horizons), replace = TRUE), n_sim)
  paths <- last + t(apply(sims, 1, cumsum))
  q <- apply(pmax(paths[, horizons, drop = FALSE], 0), 2, stats::quantile, probs = levels, names = FALSE)
  q[which.min(abs(levels - 0.5)), ] <- last
  q
}

#' Weighted interval score (WIS) for one quantile forecast.
#'
#' WIS = (|y - m| / 2 + sum_k (alpha_k / 2) IS_alpha_k) / (K + 1/2) over the K central intervals
#' formed by symmetric level pairs (Bracher et al. 2021), as used by the FluSight hub.
#'
#' @param q       numeric: quantiles at `levels` (must include 0.5 and symmetric pairs).
#' @param levels  numeric: quantile levels (sorted).
#' @param y       numeric scalar: observation.
#' @return numeric scalar.
wis_score <- function(q, levels, y) {
  med <- q[which.min(abs(levels - 0.5))]
  lo <- which(levels < 0.5 - 1e-9)
  tot <- 0.5 * abs(y - med)
  for (i in lo) {
    j <- which.min(abs(levels - (1 - levels[i])))
    alpha <- 2 * levels[i]; l <- q[i]; u <- q[j]
    tot <- tot + alpha / 2 * ((u - l) + 2 / alpha * (l - y) * (y < l) + 2 / alpha * (y - u) * (y > u))
  }
  tot / (length(lo) + 0.5)
}

#' Central-interval coverage indicator.
#'
#' @param q, levels, y  as in wis_score().
#' @param width         numeric: nominal coverage of the central interval (e.g. 0.5, 0.95).
#' @return logical scalar: y inside [q(0.5 - width/2), q(0.5 + width/2)].
covers <- function(q, levels, y, width) {
  l <- q[which.min(abs(levels - (0.5 - width / 2)))]; u <- q[which.min(abs(levels - (0.5 + width / 2)))]
  y >= l && y <= u
}

# ---------------------------------------------------------------------------
#' Retrospective probabilistic validation: k-week-ahead quantile forecasts.
#'
#' Folds are the target's seasons (held-out season removed from every curve set).  Per fold and
#' pool, fit_bayes_pooled() is fitted once; then for every prefix length in n_obs_grid and every
#' likelihood the posterior predictive quantiles of weeks n_obs + horizons are scored.  Also scored:
#' the FluSight baseline, and the frequentist pooled point forecast (as a median-only forecast,
#' whose WIS equals the absolute error).
#'
#' @param curve_sets   named list of matrices (see fit_pooled_model()).
#' @param target       character: target set.
#' @param pools        named list: name -> source prefixes kept (default list(all = c("nhsn", "ili"),
#'                     nhsn = "nhsn")).
#' @param likelihoods  character subset of c("gaussian", "negbin").
#' @param n_obs_grid   integer: prefix lengths (default 5:34, i.e. fractions ~0.1-0.65).
#' @param horizons     integer: weeks ahead (default 1:4).
#' @param scheme       "loso" or "rolling".
#' @param min_train_seasons integer: minimum target training seasons per fold (default 2).
#' @param n_draws      integer: trajectories per forecast (default 1000).
#' @param cores        integer: parallel workers over folds (PSOCK).
#' @param seed         integer: base seed.
#' @param sampler      MCMC sampler passed to bayes_posterior(): NULL (default: adaptive for AR(1) likelihoods,
#'                     rwm otherwise), "rwm" or "adaptive".
#' @param fit_args     named list (by pool) of extra arguments to fit_bayes_pooled(), e.g.
#'                     list(all = list(n_amp_components = 4)); pools not named use the defaults.
#' @return list(scheme, scores = data.frame (one row per heldout x n_obs x horizon x config:
#'   truth, median, wis, ae, cov50, cov95), forecasts = named list ("heldout@n_obs@config") of
#'   list(quantiles (23 x M), n_obs, theta (n_draws x d posterior draws), pool, likelihood, seed),
#'   diagnostics = data.frame of MCMC acceptance / min ESS per run, truth = per-fold held-out
#'   curves, models = per fold, per pool, the full fitted "flu_bayes_pooled").  Rebuild a
#'   forecast's trajectories with bayes_trajectories(models[[heldout]][[pool]], theta, likelihood).
validate_bayes_pooled <- function(curve_sets, target = "nhsn:nation",
                                  pools = list(all = c("nhsn", "ili"), nhsn = "nhsn"),
                                  likelihoods = c("gaussian", "negbin"), n_obs_grid = 5:34, horizons = 1:4,
                                  scheme = c("loso", "rolling"), min_train_seasons = 2, n_draws = 1000,
                                  cores = 1, seed = 1, verbose = TRUE, fit_args = list(), sampler = NULL) {
  scheme <- match.arg(scheme)
  # evaluate promises before shipping run_fold to parallel workers
  force(curve_sets); force(pools); force(likelihoods); force(n_obs_grid); force(horizons)
  force(n_draws); force(seed); force(target); force(fit_args); force(sampler)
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
    rows <- list(); diag_rows <- list(); fcs <- list(); models <- list()
    add <- function(cfg, n_obs, q, levels) {
      for (k in seq_along(horizons)) {
        wk <- n_obs + horizons[k]
        if (wk > length(truth)) next
        qq <- q[, k]; y <- truth[wk]
        rows[[length(rows) + 1]] <<- data.frame(heldout = f$heldout, n_obs = n_obs, fraction = n_obs / length(truth),
                                                horizon = horizons[k], week = wk, config = cfg, truth = y,
                                                median = qq[which.min(abs(levels - 0.5))],
                                                wis = wis_score(qq, levels, y), ae = abs(qq[which.min(abs(levels - 0.5))] - y),
                                                cov50 = covers(qq, levels, y, 0.5), cov95 = covers(qq, levels, y, 0.95))
      }
    }
    for (pn in names(pools)) {
      sets <- names(curve_sets)[keep & src %in% pools[[pn]]]
      bm <- quiet(do.call(fit_bayes_pooled, c(list(train[sets], target = target), fit_args[[pn]])))
      # Full fitted model: with the stored theta draws, bayes_trajectories() rebuilds any forecast's trajectories.
      models[[pn]] <- bm
      for (n_obs in n_obs_grid) {
        obs <- truth[seq_len(n_obs)]
        wk <- n_obs + horizons; wk <- wk[wk <= length(truth)]
        # Frequentist pooled point forecast (median-only forecast).
        pt <- predict_pooled(bm$pm, obs, quiet = TRUE)$forecast_original
        add(paste0("freq_", pn), n_obs, matrix(pt[n_obs + horizons], 1), 0.5)
        for (lk in likelihoods) {
          pr <- bayes_predict(bm, obs, lk, n_draws = n_draws, seed = seed + n_obs, sampler = sampler)
          cfg <- sprintf("bayes_%s_%s", pn, lk)
          q <- pr$quantiles[, pmin(n_obs + horizons, length(truth)), drop = FALSE]
          add(cfg, n_obs, q, pr$levels)
          fcs[[paste(f$heldout, n_obs, cfg, sep = "@")]] <- list(quantiles = pr$quantiles, n_obs = n_obs,
                                                                 theta = pr$posterior$theta, pool = pn,
                                                                 likelihood = lk, seed = seed + n_obs,
                                                                 sampler = pr$posterior$sampler)
          diag_rows[[length(diag_rows) + 1]] <- data.frame(heldout = f$heldout, n_obs = n_obs, config = cfg,
                                                           accept = pr$posterior$accept, min_ess = min(pr$posterior$ess))
        }
      }
    }
    for (n_obs in n_obs_grid) {
      set.seed(seed + n_obs)
      add("flusight_baseline", n_obs, flusight_baseline(hist, truth[seq_len(n_obs)], horizons), flusight_levels)
    }
    list(rows = rows, diag = diag_rows, fcs = fcs, models = models, truth = truth)
  }

  if (cores > 1) {
    cl <- parallel::makeCluster(min(cores, length(folds)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    r_files <- normalizePath(list.files("R", pattern = "\\.R$", full.names = TRUE))
    parallel::clusterCall(cl, function(files) { for (ff in files) source(ff); NULL }, r_files)
    if (verbose) message(sprintf("[bayes %s] running %d folds on %d workers", scheme, length(folds), length(cl)))
    res <- parallel::parLapplyLB(cl, folds, run_fold)
  } else {
    res <- lapply(folds, function(f) { if (verbose) message(sprintf("[bayes %s] held-out %s", scheme, f$heldout)); run_fold(f) })
  }
  list(scheme = scheme,
       scores = do.call(rbind, do.call(c, unname(lapply(res, `[[`, "rows")))),
       diagnostics = do.call(rbind, do.call(c, unname(lapply(res, `[[`, "diag")))),
       forecasts = do.call(c, unname(lapply(res, `[[`, "fcs"))),
       truth = stats::setNames(lapply(res, `[[`, "truth"), names(folds)),
       models = stats::setNames(lapply(res, `[[`, "models"), names(folds)))
}

#' Summarise probabilistic scores.
#'
#' @param scores  data.frame from validate_bayes_pooled()$scores.
#' @param by      character: grouping columns besides config (default "horizon"; character(0) = overall).
#' @param ref     character: reference config for relative WIS (default "flusight_baseline").
#' @return data.frame: grouping columns, config, n, wis (mean), rel_wis (mean WIS / reference mean
#'   WIS in the same group), mae, cov50, cov95 (NA for point forecasts).
summarise_bayes_scores <- function(scores, by = "horizon", ref = "flusight_baseline") {
  key <- if (length(by)) interaction(scores[by], drop = TRUE) else factor(rep("all", nrow(scores)))
  out <- do.call(rbind, lapply(split(scores, list(key, scores$config), drop = TRUE), function(d) {
    pt <- startsWith(d$config[1], "freq_")
    cbind(d[1, by, drop = FALSE], data.frame(config = d$config[1], n = nrow(d), wis = mean(d$wis), mae = mean(d$ae),
                                             cov50 = if (pt) NA else mean(d$cov50), cov95 = if (pt) NA else mean(d$cov95)))
  }))
  gk <- if (length(by)) interaction(out[by], drop = TRUE) else rep("all", nrow(out))
  refw <- tapply(out$wis[out$config == ref], gk[out$config == ref], mean)
  out$rel_wis <- out$wis / refw[as.character(gk)]
  rownames(out) <- NULL
  o <- if (length(by)) order(out[[by[1]]], out$wis) else order(out$wis)
  out[o,c(by, "config", "n", "wis", "rel_wis", "mae", "cov50", "cov95")]
}

# ---------------------------------------------------------------------------
# Plots.

bayes_cfg_cols <- c(bayes_all_gaussian = "firebrick", bayes_all_negbin = "darkorange",
                    bayes_nhsn_gaussian = "purple", bayes_nhsn_negbin = "forestgreen",
                    flusight_baseline = "grey40", freq_all = "pink3", freq_nhsn = "plum3")

#' Fan chart of a Bayesian forecast with sample trajectories.
#'
#' @param pr     bayes_predict() result.
#' @param file   PNG path.
#' @param truth  optional numeric (M): full truth curve.
#' @param main   title.
#' @param n_traj integer: trajectories drawn (default 50).
#' @param x      optional x values (e.g. dates; default week index).
#' @return invisible(file).
plot_bayes_forecast <- function(pr, file, truth = NULL, main = "", n_traj = 50, x = NULL, observed = NULL) {
  M <- ncol(pr$quantiles); x <- x %||% seq_len(M)
  lv <- pr$levels; q <- function(p) pr$quantiles[which.min(abs(lv - p)), ]
  with_png(file, 1100, 600, {
    graphics::par(mar = c(4, 4.5, 3, 1))
    yl <- range(0, q(0.975), truth, observed, na.rm = TRUE)
    graphics::plot(x, q(0.5), type = "n", ylim = yl, xlab = "week", ylab = "weekly admissions", main = main)
    for (i in seq_len(min(n_traj, nrow(pr$trajectories)))) graphics::lines(x, pr$trajectories[i, ], col = grDevices::adjustcolor("grey50", 0.15))
    graphics::polygon(c(x, rev(x)), c(q(0.025), rev(q(0.975))), col = grDevices::adjustcolor("firebrick", 0.15), border = NA)
    graphics::polygon(c(x, rev(x)), c(q(0.25), rev(q(0.75))), col = grDevices::adjustcolor("firebrick", 0.3), border = NA)
    graphics::lines(x, q(0.5), col = "firebrick", lwd = 2)
    if (!is.null(truth)) graphics::lines(x, truth, lwd = 1.5)
    obs <- observed %||% (if (!is.null(truth)) truth[seq_len(pr$n_obs)])
    if (!is.null(obs)) graphics::points(x[seq_along(obs)], obs, pch = 19, cex = 0.7)
    graphics::abline(v = x[pr$n_obs] + 0.5 * (x[2] - x[1]), lty = 3)
    graphics::legend("topright", c("median", "50% PI", "95% PI", "trajectories", "observed", if (!is.null(truth)) "truth"),
                     col = c("firebrick", grDevices::adjustcolor("firebrick", 0.5), grDevices::adjustcolor("firebrick", 0.2), "grey50", "black", "black"),
                     lty = c(1, NA, NA, 1, NA, if (!is.null(truth)) 1), pch = c(NA, 15, 15, NA, 19, if (!is.null(truth)) NA),
                     lwd = c(2, NA, NA, 1, NA, 1.5), bty = "n", cex = 0.85)
  })
}

#' Validation plots: WIS by prefix length, relative WIS and coverage by horizon.
#'
#' @param val   validate_bayes_pooled() result.
#' @param file  PNG path.
#' @return invisible(file).
plot_bayes_validation <- function(val, file) {
  sc <- val$scores
  cfgs <- intersect(names(bayes_cfg_cols), unique(sc$config))
  by_n <- stats::aggregate(wis ~ n_obs + config, data = sc, FUN = mean)
  by_h <- summarise_bayes_scores(sc, "horizon")
  with_png(file, 1600, 900, {
    graphics::par(mfrow = c(2, 2), mar = c(4, 4.5, 3, 1))
    graphics::plot(NA, xlim = range(by_n$n_obs), ylim = range(0, by_n$wis), xlab = "weeks observed",
                   ylab = "mean WIS (horizons 1-4)", main = sprintf("%s: WIS by prefix length", val$scheme))
    for (cf in cfgs) { d <- by_n[by_n$config == cf, ]; graphics::lines(d$n_obs, d$wis, col = bayes_cfg_cols[cf], lwd = 2) }
    graphics::legend("topright", cfgs, col = bayes_cfg_cols[cfgs], lwd = 2, bty = "n", cex = 0.75)
    graphics::plot(NA, xlim = range(by_h$horizon), ylim = range(0, by_h$rel_wis), xlab = "horizon (weeks)",
                   ylab = "WIS / baseline WIS", main = "Relative WIS by horizon", xaxt = "n")
    graphics::axis(1, sort(unique(by_h$horizon))); graphics::abline(h = 1, col = "grey70")
    for (cf in cfgs) { d <- by_h[by_h$config == cf, ]; graphics::lines(d$horizon, d$rel_wis, type = "b", pch = 19, col = bayes_cfg_cols[cf], lwd = 2) }
    for (w in c("cov50", "cov95")) {
      nom <- if (w == "cov50") 0.5 else 0.95
      pc <- cfgs[!startsWith(cfgs, "freq_")]
      graphics::plot(NA, xlim = range(by_h$horizon), ylim = c(0, 1), xlab = "horizon (weeks)", ylab = "empirical coverage",
                     main = sprintf("%.0f%% interval coverage", 100 * nom), xaxt = "n")
      graphics::axis(1, sort(unique(by_h$horizon))); graphics::abline(h = nom, lty = 2)
      for (cf in pc) { d <- by_h[by_h$config == cf, ]; graphics::lines(d$horizon, d[[w]], type = "b", pch = 19, col = bayes_cfg_cols[cf], lwd = 2) }
    }
  })
}
