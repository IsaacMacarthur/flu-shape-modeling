# AR(1) log-scale observation models for the empirical-Bayes pooled shape model:
#   pooled_bayes_AR1   (likelihoods "ar1", "ar1_target")        constant deviation size sigma_d
#   pooled_ar_lds      (likelihoods "ar_lds", "ar_lds_target")  level-dependent deviation size s(x)
#
# Used through the existing pipeline (R/bayes_pooled.R: bayes_posterior(), bayes_predict(),
# bayes_trajectories(), validate_bayes_pooled()).  The shape layer (bases, joint Gaussian prior on
# theta) is unchanged.  Only the observation model differs:
#
#   x_t = y_t / Q                                   scaled observation (Q = the curve's Q95)
#   u_t = log(x_t + c0)                             shifted log scale; c0 > 0 is a floor that keeps
#                                                   low off-season counts from dominating
#   u_t = log(f_theta(t) + c0) + d_t + e_t
#   d_t = s_t z_t                                   smooth shape discrepancy, shared by all sources
#   z_t = rho z_{t-1} + sqrt(1 - rho^2) omega_t     unit-variance stationary AR(1), omega ~ N(0, 1)
#     pooled_bayes_AR1: s_t = sigma_d                                   (constant)
#     pooled_ar_lds:    s_t^2 = s_inf^2 + s_0^2 c1 / (level_t + c1)     (large off-season, s_inf at
#                                                                        the peak; level on the scaled
#                                                                        scale, ~1 at a typical peak)
#       level_t: training fit = the curve's template reconstruction; observed prefix = 3-week running
#       mean of the observations (ar_level()); future weeks = the draw's template f_theta.
#       c0 is fixed at 0.005 and c1 kept in [0.02, 5] (a free c0 collapsed to ~0 and s became a spike
#       at zero).  "ar_lds" is a hybrid: the shape s(x) / s_inf comes from the pooled fit, and
#       rho, s_inf and the reporting noise from the target's training curves (bm$noise$ar_lds; the
#       pure pooled fit is kept as bm$noise$ar_lds_pool for reference).  "ar_lds_target" is a full
#       level-dependent fit to the target's curves alone.
#   e_t ~ N(0, v_t) independent                     reporting noise:
#     count data (NHSN):  v_t = sigma_e^2 + kappa / (counts_t + 1)   Poisson-like, so small states
#                                                                     are noisy and the nation is not
#     ILI+ (not counts):  v_t = sigma_ili^2
#
# The residual vector r = u - log(f + c0) is N(0, Sigma), Sigma_ij = s_i s_j rho^|i-j| + v_i [i = j].
# Observed weeks use the observed level (s_t at x_t, v_t at the observed counts), so Sigma does not
# depend on theta and its Cholesky factor is computed once per prefix.
#
# Forecasts: for each posterior draw, the future unit process z_fut given the observed residuals is
# Gaussian with mean K_z r_obs and covariance C_z (both shared by all draws, since they involve only
# observed-week quantities); the deviation is d_fut = s_fut * z_fut with s_fut evaluated at the draw's
# mean level f_theta.  The current offset is carried forward and decays at rate rho.  Independent
# reporting noise e_fut is added with v evaluated at the draw's mean counts Q f.  Trajectories start
# from the data, follow the shape, and vary smoothly.
#
# Parameters are fitted by maximum likelihood (Kalman filter on z, vectorised over curves), including
# the Jacobian of the log transform, to the residuals of the training curves around their own
# K-component reconstructions (the same residuals as the Gaussian / NegBin noise fits); in the fit, s_t
# uses each curve's template level.  fit_bayes_noise() fits each model twice: to all pooled curves
# (bm$noise$ar1, bm$noise$ar_lds_pool) and to the target's training curves only (bm$noise_target$...);
# fit_bayes_pooled() adds the hybrid bm$noise$ar_lds.
#   "ar1"           pooled, constant sigma_d                          (config bayes_<pool>_ar1)
#   "ar1_target"    target-only, constant sigma_d                     (config bayes_<pool>_ar1_target)
#   "ar_lds"        level-dependent s, hybrid (shape from the pool, size from the target)
#                                                                     (config bayes_<pool>_ar_lds)
#   "ar_lds_pool"   level-dependent s, pooled-only fit                (config bayes_<pool>_ar_lds_pool)
#   "ar_lds_target" level-dependent s, target-only fit                (config bayes_<pool>_ar_lds_target)

#' Likelihood names handled by the AR(1) models.
ar_likelihoods <- c("ar1", "ar1_target", "ar_lds", "ar_lds_pool", "ar_lds_target")

#' AR(1) parameters for a likelihood name.
#'
#' @param bm          a "flu_bayes_pooled".
#' @param likelihood  one of ar_likelihoods.
#' @return parameter list (fit_ar1_noise()).
ar1_params <- function(bm, likelihood) {
  src <- if (endsWith(likelihood, "_target")) bm$noise_target else bm$noise
  p <- if (likelihood == "ar_lds_pool") src$ar_lds_pool else if (startsWith(likelihood, "ar_lds")) src$ar_lds else src$ar1
  if (is.null(p)) stop("This model has no fitted parameters for likelihood '", likelihood, "' (refit it with the current code).")
  p
}

#' Deviation size s at scaled level(s) x.
#'
#' @param p  parameters (fit_ar1_noise()).
#' @param x  numeric (vector or matrix): level on the scaled scale.
#' @return numeric, same shape as x.
ar_sd <- function(p, x) {
  if (isTRUE(p$level_dependent)) sqrt(p$s_inf^2 + p$s_0^2 * p$c1 / (pmax(x, 0) + p$c1))
  else x * 0 + p$sigma_d
}

#' Level of observed weeks used for the deviation size: a 3-week centred running mean of the observed
#' scaled values (shorter at the ends), a stand-in for the template level that keeps Sigma fixed per
#' prefix.  Only the level-dependent model uses it; the constant model's s does not depend on level.
#'
#' @param x  numeric: observed values on the scaled scale (no NA).
#' @return numeric, same length.
ar_level <- function(x) {
  n <- length(x); x <- pmax(x, 0)
  vapply(seq_len(n), function(i) mean(x[max(1, i - 1):min(n, i + 1)]), numeric(1))
}

#' Reporting-noise variance on the log scale.
#'
#' @param p         parameters (fit_ar1_noise()).
#' @param counts    numeric: counts (original scale) at which to evaluate the variance.
#' @param is_count  logical scalar: count data (TRUE) or ILI+ (FALSE).
#' @return numeric, same length as counts.
ar1_evar <- function(p, counts, is_count = TRUE) {
  if (is_count) p$sigma_e^2 + p$kappa / (pmax(counts, 0) + 1) else rep(p$sigma_ili^2, length(counts))
}

#' Fit the AR(1) log-scale noise parameters by maximum likelihood.
#'
#' @param F, X      numeric matrices (M x N): fitted and observed training curves, scaled scale.
#' @param Qs        numeric (N): scaling constant of each curve's set (counts = Q * x).
#' @param is_count  logical (N): count data (NHSN) vs ILI+.
#' @param level_dependent  FALSE (pooled_bayes_AR1: constant sigma_d) or TRUE (pooled_ar_lds:
#'   s^2 = s_inf^2 + s_0^2 c1 / (level + c1), with level = the curve's template reconstruction F, so
#'   zero / noisy observed weeks do not drive s; c1 is kept in [0.02, 5]).
#' @param c0_fixed  NULL (c0 fitted, constant model) or a fixed floor c0 (default for the
#'   level-dependent model: 0.005 on the scaled scale, ~150 national admissions; a free c0 collapses to
#'   ~0 there and lets s absorb near-zero weeks).
#' @param shape     NULL, or a level-dependent fit whose shape s(x) / s_inf (ratio s_0 / s_inf and c1)
#'   is held fixed; then only rho, s_inf and the reporting noise are fitted (the pooled_ar_lds hybrid:
#'   shape from the pool, size at the peak from the target).
#' @return list(level_dependent, rho, c0, sigma_e, kappa, sigma_ili (NA without ILI+ curves), and
#'   sigma_d or (s_inf, s_0, c1), n_curves, converged, nll).
fit_ar1_noise <- function(F, X, Qs, is_count, level_dependent = FALSE,
                          c0_fixed = if (level_dependent) 0.005 else NULL, shape = NULL) {
  ok <- colSums(!is.finite(X)) == 0 & colSums(!is.finite(F)) == 0
  X <- pmax(X[, ok, drop = FALSE], 0); F <- pmax(F[, ok, drop = FALSE], 0); Qs <- Qs[ok]; is_count <- is_count[ok]
  M <- nrow(X); N <- ncol(X)
  Cn <- sweep(X, 2, Qs, `*`)                       # counts (for count curves)
  has_ili <- any(!is_count)
  c1_of <- function(v) 0.02 + 4.98 * stats::plogis(v)
  par_of <- function(q) {
    k <- 1
    nxt <- function() { k <<- k + 1; q[k] }
    p <- list(level_dependent = level_dependent, rho = stats::plogis(q[1]),
              c0 = if (is.null(c0_fixed)) exp(nxt()) else c0_fixed,
              sigma_e = exp(nxt()), kappa = exp(nxt()), sigma_ili = if (has_ili) exp(nxt()) else NA_real_)
    if (!level_dependent) return(c(p, list(sigma_d = exp(nxt()))))
    if (is.null(shape)) return(c(p, list(s_inf = exp(nxt()), s_0 = exp(nxt()), c1 = c1_of(nxt()))))
    s_inf <- exp(nxt())
    c(p, list(s_inf = s_inf, s_0 = s_inf * shape$s_0 / shape$s_inf, c1 = shape$c1))
  }
  # Exact Gaussian likelihood via a Kalman filter on the unit AR(1) state z, vectorised over curves:
  # r_t = s_t z_t + e_t.
  nll <- function(q) {
    p <- par_of(q)
    if (p$c0 < 1e-4 || p$c0 > 0.5) return(1e12)
    R <- log(X + p$c0) - log(F + p$c0)
    V <- matrix(p$sigma_e^2 + p$kappa / (Cn + 1), M, N)
    if (has_ili) V[, !is_count] <- p$sigma_ili^2
    S <- ar_sd(p, F)
    a <- rep(0, N); P <- rep(1, N); tot <- 0; q_om <- 1 - p$rho^2
    for (t in seq_len(M)) {
      st <- S[t, ]
      Ft <- st^2 * P + V[t, ]; nu <- R[t, ] - st * a
      tot <- tot + sum(log(Ft) + nu^2 / Ft)
      K <- P * st / Ft; a <- p$rho * (a + K * nu); P <- p$rho^2 * P * (1 - K * st) + q_om
    }
    v <- 0.5 * tot + 0.5 * N * M * log(2 * pi) + sum(log(X + p$c0))
    if (is.finite(v)) v else 1e12
  }
  q0 <- c(stats::qlogis(0.85), if (is.null(c0_fixed)) log(0.02), log(0.03), log(1), if (has_ili) log(0.1),
          if (!level_dependent) log(0.3) else if (is.null(shape)) c(log(0.2), log(0.8), stats::qlogis(0.03 / 4.98))
          else log(0.2))
  o <- stats::optim(q0, nll, control = list(maxit = 4000, reltol = 1e-9))
  o <- stats::optim(o$par, nll, method = "BFGS", control = list(maxit = 200))   # polish
  c(par_of(o$par), list(n_curves = N, converged = o$convergence == 0, nll = o$value))
}

#' Week indices of observation times on the model grid.
#'
#' @param bm  a "flu_bayes_pooled".
#' @param s   numeric: unit times of the observations.
#' @return integer vector.
ar1_index <- function(bm, s) {
  idx <- match(round(s, 8), round(bm$t01, 8))
  if (anyNA(idx)) stop("The AR(1) likelihood needs observations on the model's weekly grid.")
  idx
}

#' Precompute the AR(1) likelihood for one observed prefix of the (count) target.
#'
#' @param p      parameters (fit_ar1_noise()).
#' @param idx    integer: week indices of the observations.
#' @param x_obs  numeric: observations on the scaled scale (y / Q), no NA.
#' @param Q      numeric: scaling constant (counts = Q * x).
#' @return list(p, idx, u, U) with U the upper Cholesky factor of Sigma_oo.
ar1_prep <- function(p, idx, x_obs, Q) {
  s <- ar_sd(p, ar_level(x_obs))
  S <- outer(s, s) * p$rho^abs(outer(idx, idx, "-"))
  diag(S) <- diag(S) + ar1_evar(p, Q * x_obs)
  list(p = p, idx = idx, u = log(pmax(x_obs, 0) + p$c0), U = chol(S))
}

#' AR(1) log-likelihood of a prefix for a mean curve (constants in theta dropped).
#'
#' @param pre  ar1_prep() result.
#' @param f    numeric: model mean on the scaled scale at the observed weeks.
#' @return numeric scalar.
ar1_loglik <- function(pre, f) {
  r <- pre$u - log(pmax(f, 0) + pre$p$c0)
  z <- backsolve(pre$U, r, transpose = TRUE)
  -0.5 * sum(z^2)
}

#' Simulate AR(1) log-scale trajectories around mean curves, conditional on observed weeks.
#'
#' @param p      parameters (fit_ar1_noise()).
#' @param Fm     numeric matrix (n x M): mean curves, scaled scale.
#' @param x_obs  numeric or NULL: observed prefix on the scaled scale, length M with NA for
#'   unobserved weeks. NULL simulates unconditionally (prior predictive).
#' @param Q      numeric: scaling constant (trajectories are returned as Q * x).
#' @return numeric matrix (n x M), original scale; observed weeks equal the observations.
ar1_simulate <- function(p, Fm, x_obs = NULL, Q = 1) {
  n <- nrow(Fm); M <- ncol(Fm); Lm <- log(pmax(Fm, 0) + p$c0)
  Rz <- p$rho^abs(outer(seq_len(M), seq_len(M), "-"))          # correlation of the unit process z
  o <- if (is.null(x_obs)) integer(0) else which(!is.na(x_obs))
  fut <- setdiff(seq_len(M), o)
  U <- Lm
  if (length(fut)) {
    if (length(o)) {
      so <- ar_sd(p, ar_level(x_obs[o]))
      Soo <- outer(so, so) * Rz[o, o, drop = FALSE]; diag(Soo) <- diag(Soo) + ar1_evar(p, Q * x_obs[o])
      Kz <- (Rz[fut, o, drop = FALSE] * rep(so, each = length(fut))) %*% solve(Soo)   # Cov(z_fut, r_o) Soo^-1
      Cz <- Rz[fut, fut, drop = FALSE] - (Kz * rep(so, each = length(fut))) %*% Rz[o, fut, drop = FALSE]
      Ro <- matrix(log(pmax(x_obs[o], 0) + p$c0), n, length(o), byrow = TRUE) - Lm[, o, drop = FALSE]
      mz <- Ro %*% t(Kz)
    } else {
      Cz <- Rz; mz <- matrix(0, n, M)
    }
    Uc <- chol((Cz + t(Cz)) / 2 + diag(1e-10, length(fut)))
    E <- matrix(stats::rnorm(n * length(fut)), n) * sqrt(ar1_evar(p, Q * pmax(Fm[, fut, drop = FALSE], 0)))
    Z <- mz + matrix(stats::rnorm(n * length(fut)), n) %*% Uc
    U[, fut] <- Lm[, fut, drop = FALSE] + ar_sd(p, Fm[, fut, drop = FALSE]) * Z + E
  }
  X <- pmax(exp(U) - p$c0, 0)
  if (length(o)) X[, o] <- matrix(pmax(x_obs[o], 0), n, length(o), byrow = TRUE)
  Q * X
}
