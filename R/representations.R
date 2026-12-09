# Low-dimensional amplitude and phase representations.
#
# Amplitude: FPCA of the aligned curves in function (f) space,
#   f*_i(t) ~= mu(t) + sum_k xi_ik phi_k(t).
# We deliberately use f-space rather than SRSF-space FPCA (fdasrvf::vertFPCA):
# the f-space reconstruction is linear in the scores, so the partially observed
# prefix enters the score estimate through an exact linear least-squares
# problem.  SRSF-space FPCA would require integrating q|q| plus an initial
# value f(0), which makes prefix fitting nonlinear and lets small SRSF errors
# accumulate along the curve.  The cost is that f-space PCs can reconstruct
# slightly negative values; these are truncated at zero and counted.
#
# Phase: centred log-derivative ("CLR") transform of each warp,
#   h_i(t) = log gamma_i'(t) - int_0^1 log gamma_i'(u) du,
# the same transform as fdasrvf::gam_to_h, computed here on grid intervals with
# gamma' floored at `eps` so that flat DP segments do not give log(0).  The
# inverse  gamma(t) = int_0^t exp(h) / int_0^1 exp(h)  maps ANY function h to a
# strictly increasing warp with gamma(0) = 0 and gamma(1) = 1, so ordinary PCA
# on h can never produce a non-monotone or endpoint-violating warp.

#' Functional PCA of a set of discretised curves via SVD.
#'
#' Centres the columns at the pointwise mean and takes the SVD. K = min(n_comp, n - 1, numerical rank,
#' and if given the first K whose cumulative variance share >= var_threshold). Sign convention: each
#' component has a non-negative sum, for stable plots. Errors if there is no variation.
#'
#' @param X              Numeric matrix (rows = grid points/intervals, columns = seasons, column names =
#'   season labels), e.g. aligned curves or CLR-transformed warps.
#' @param n_comp         Integer, maximum number of components to retain.
#' @param var_threshold  Optional numeric in (0, 1], cumulative variance share at which to stop. Default
#'   NULL = no variance-based truncation.
#' @return A list with elements:
#'     - `mean`           numeric vector (length = nrow(X)): pointwise mean curve.
#'     - `basis`          numeric matrix (nrow(X) x K): orthonormal eigenfunctions (columns).
#'     - `eigen`          numeric vector (length K): eigenvalues (score variances, divisor n - 1).
#'     - `scores`         numeric matrix (seasons x K), row names = colnames(X): PC scores.
#'     - `K`              integer, number of retained components.
#'     - `var_explained`  numeric vector (length K): cumulative proportion of variance explained.
#'     - `n`              integer, number of curves (ncol(X)).
fit_pca <- function(X, n_comp, var_threshold = NULL) {
  n <- ncol(X)
  mu <- rowMeans(X)
  Xc <- X - mu
  sv <- svd(Xc)
  eig_all <- sv$d^2 / (n - 1)
  rank <- sum(eig_all > max(eig_all) * 1e-10)
  if (rank == 0) stop("No variation across training curves; cannot fit a PCA representation.")
  ve <- cumsum(eig_all) / sum(eig_all)
  K <- min(n_comp, n - 1, rank)
  if (!is.null(var_threshold)) K <- min(K, which(ve >= var_threshold)[1])
  basis <- sv$u[, seq_len(K), drop = FALSE]
  # Sign convention: each component has a non-negative sum, for stable plots.
  sgn <- ifelse(colSums(basis) < 0, -1, 1)
  basis <- sweep(basis, 2, sgn, `*`)
  scores <- crossprod(Xc, basis)
  rownames(scores) <- colnames(X)
  list(mean = mu, basis = basis, eigen = eig_all[seq_len(K)], scores = scores,
       K = K, var_explained = ve[seq_len(K)], n = n)
}

#' Measurement-noise variance from second differences.
#'
#' Robust MAD estimate: for iid noise e, var(Delta^2 e) = 6 sigma^2, so
#' sigma^2 = (median|Delta^2 X| / 0.6745)^2 / 6, pooling all seasons.
#'
#' @param X  Numeric matrix (rows = weekly grid points, columns = seasons); second differences are
#'   taken down the rows (along time). A plain vector also works.
#' @return Numeric scalar, the estimated noise variance sigma^2 (on the scale of X).
estimate_noise_var <- function(X) {
  d2 <- diff(X, differences = 2)
  (stats::median(abs(d2)) / 0.6745)^2 / 6
}

#' Fit the amplitude model: f-space FPCA of aligned curves plus noise/variance profiles.
#'
#' Runs fit_pca() on the aligned curves and computes the variance terms used for score estimation:
#' PCA residual variance, second-difference noise variance, and a pointwise residual-variance profile of
#' a scale-only fit a_i * mu(t) (used by the phase matcher). Floors use 1e-6 * mean(aligned^2).
#'
#' @param aligned        Numeric matrix (rows = weekly grid points in registered time, columns = seasons),
#'   aligned curves on the scaled (divided by Q95) scale.
#' @param n_comp         Integer, maximum number of amplitude components.
#' @param var_threshold  Optional numeric cumulative-variance cut-off passed to fit_pca() (default NULL).
#' @return A list with elements:
#'     - `mu`             numeric vector (grid points): mean aligned curve.
#'     - `basis`          numeric matrix (grid points x K): amplitude eigenfunctions.
#'     - `eigen`          numeric vector (K): eigenvalues.
#'     - `scores`         numeric matrix (seasons x K): training amplitude scores.
#'     - `K`              integer, number of components.
#'     - `var_explained`  numeric vector (K): cumulative variance share.
#'     - `n`              integer, number of training seasons.
#'     - `a_range`        numeric length 2: c(min(a)/2, max(a)*2), plausible range of the phase matcher's
#'                        scale nuisance a (historical scale-only fit coefficients widened 2x each way).
#'     - `sigma2`         numeric scalar: max(resid_var, noise_var, floor), noise variance used by
#'                        estimate_amp().
#'     - `noise_var`      numeric scalar: estimate_noise_var(aligned).
#'     - `resid_var`      numeric scalar: mean squared residual of the K-component reconstruction.
#'     - `sigma2_phase`   numeric vector (grid points): smoothed, floored pointwise residual variance of the
#'                        scale-only fit, in registered time.
fit_amp_model <- function(aligned, n_comp, var_threshold = NULL) {
  p <- fit_pca(aligned, n_comp, var_threshold)
  fitted <- p$mean + p$basis %*% t(p$scores)
  resid_var <- mean((aligned - fitted)^2)
  noise_var <- estimate_noise_var(aligned)
  # Scale-only fit of the mean shape to each aligned curve: residual variance
  # used by the phase matcher, which ignores amplitude-shape variation.
  a <- colSums(aligned * p$mean) / sum(p$mean^2)
  floor <- 1e-6 * mean(aligned^2)
  # Pointwise (registered-time) residual variance of the scale-only fit,
  # smoothed with a 5-point running mean and floored.  Weekly counts are
  # strongly heteroscedastic: off-season weeks vary far less than peak weeks,
  # so a constant variance would make an early-season prefix almost
  # uninformative about timing.
  r2 <- rowMeans((aligned - outer(p$mean, a))^2)
  r2s <- as.numeric(stats::filter(r2, rep(1 / 5, 5), sides = 2))
  r2s[is.na(r2s)] <- r2[is.na(r2s)]
  sigma2_phase <- pmax(r2s, noise_var, 1e-3 * max(r2s), floor)
  list(mu = p$mean, basis = p$basis, eigen = p$eigen, scores = p$scores, K = p$K,
       var_explained = p$var_explained, n = p$n,
       # Plausible range of the phase matcher's scale nuisance: historical
       # scales widened by a factor 2 each way.  Without this bound a large
       # scale can explain an elevated early prefix with no timing shift.
       a_range = c(min(a) / 2, max(a) * 2),
       sigma2 = max(resid_var, noise_var, floor), noise_var = noise_var, resid_var = resid_var,
       sigma2_phase = sigma2_phase)
}

#' Centred log-derivative (CLR) transform of a warp.
#'
#' h = log(max(gamma', eps)) - int_0^1 log(max(gamma', eps)), with gamma' computed as finite differences
#' on grid intervals and the integral as a Riemann sum over the intervals (see file header).
#'
#' @param gam  Numeric vector, warp gamma on `t01` (length = grid points).
#' @param t01  Numeric vector, unit-time grid on [0, 1].
#' @param eps  Numeric scalar > 0, floor on gamma' to avoid log(0) on flat DP segments (default 1e-3).
#' @return Numeric vector of length length(t01) - 1 (one value per grid interval): the CLR function h.
warp_to_clr <- function(gam, t01, eps = 1e-3) {
  d <- diff(gam) / diff(t01)
  h <- log(pmax(d, eps))
  h - sum(h * diff(t01))
}

#' Inverse CLR transform: map any function h to a warp.
#'
#' gamma(t) = int_0^t exp(h) / int_0^1 exp(h), integrated as a cumulative sum over grid intervals.
#' The result is strictly increasing with gamma(0) = 0 and gamma(1) = 1 for any finite h.
#'
#' @param h    Numeric vector of length length(t01) - 1, CLR values per grid interval (need not be centred).
#' @param t01  Numeric vector, unit-time grid on [0, 1].
#' @return Numeric vector (length = length(t01)): the warp gamma on `t01`.
clr_to_warp <- function(h, t01) {
  g <- c(0, cumsum(exp(h) * diff(t01)))
  g / g[length(g)]
}

#' Fit the phase model: PCA of CLR-transformed warps.
#'
#' Transforms each warp with warp_to_clr(), runs fit_pca() on the CLR functions, and reports
#' diagnostics on the transform round trip and the K-component reconstruction of the warps.
#'
#' @param warps          Numeric matrix (rows = weekly grid points, columns = seasons), warps gamma_i on t01
#'   from registration (e.g. register_sources()$nhsn$warps).
#' @param t01            Numeric vector, unit-time grid on [0, 1].
#' @param n_comp         Integer, maximum number of phase components.
#' @param var_threshold  Optional numeric cumulative-variance cut-off passed to fit_pca() (default NULL).
#' @param eps            Numeric scalar > 0, floor on gamma' in the CLR transform (default 1e-3).
#' @return A list with elements:
#'     - `mean`           numeric vector (length grid points - 1): mean CLR function.
#'     - `basis`          numeric matrix ((grid points - 1) x K): CLR eigenfunctions.
#'     - `eigen`          numeric vector (K): eigenvalues.
#'     - `scores`         numeric matrix (seasons x K): training phase scores.
#'     - `K`              integer, number of components.
#'     - `var_explained`  numeric vector (K): cumulative variance share.
#'     - `n`              integer, number of training seasons.
#'     - `eps`            the `eps` used.
#'     - `mean_warp`      numeric vector (grid points): clr_to_warp(mean), the warp of the mean CLR.
#'     - `diagnostics`    list: `n_clamped_intervals` (integer, number of season-intervals with
#'                        gamma' < eps, pooled over all seasons), `max_roundtrip_error` (max abs error of
#'                        warp -> CLR -> warp; transform + floor only), `max_truncation_error` (max abs
#'                        error of the K-component reconstruction), `all_monotone` (logical, all
#'                        reconstructed warps strictly increasing).
fit_phase_model <- function(warps, t01, n_comp, var_threshold = NULL, eps = 1e-3) {
  n_clamped <- sum(diff(warps) / diff(t01) < eps)
  H <- apply(warps, 2, warp_to_clr, t01 = t01, eps = eps)
  colnames(H) <- colnames(warps)
  p <- fit_pca(H, n_comp, var_threshold)
  recon <- vapply(seq_len(ncol(H)), function(i) clr_to_warp(p$mean + drop(p$basis %*% p$scores[i, ]), t01),
                  numeric(length(t01)))
  exact <- apply(H, 2, clr_to_warp, t01 = t01)
  list(mean = p$mean, basis = p$basis, eigen = p$eigen, scores = p$scores, K = p$K,
       var_explained = p$var_explained, n = p$n, eps = eps,
       mean_warp = clr_to_warp(p$mean, t01),
       diagnostics = list(
         n_clamped_intervals = n_clamped,
         max_roundtrip_error = max(abs(exact - warps)),       # transform + floor only
         max_truncation_error = max(abs(recon - warps)),      # with K components
         all_monotone = all(diff(recon) > 0)))
}

# ---------------------------------------------------------------------------
# Score estimation from a partially observed season.
# ---------------------------------------------------------------------------

#' Estimate phase scores (and the warp) from a partially observed season.
#'
#' Phase: penalised template matching. For standardised phase scores z
#' (c = prior_mean + z * sqrt(prior_var)), the candidate warp gamma_c maps the observed original times
#' s_j to registered times t_j = gamma_c^{-1}(s_j); the prefix is compared with a * mu(t_j), where a >= 0
#' is a closed-form scale nuisance clamped to `a_range` (no amplitude-shape model enters, keeping phase
#' and amplitude predictions separate):
#'   J(z) = sum_j (y_j - a mu(t_j))^2 / sigma2_phase(t_j) + lambda * ||z||^2 (+ soft barrier),
#' where sigma2_phase(t) is the training residual variance at registered time t (weighted least squares).
#' With little information in the prefix the penalty dominates and the estimate returns to the prior
#' (historical mean warp, or the ILI+-informed prior). `info_share` = data curvature / (data + prior
#' curvature) per component quantifies how much the prefix actually identified. Optimisation: K = 1 uses a
#' grid on [-z_bound, z_bound] (step 0.25) refined by optimize(); K > 1 uses Nelder-Mead from 2K + 1 starts.
#'
#' @param y           Numeric vector, observed prefix values on the scaled (divided by Q95) scale.
#' @param s           Numeric vector (same length as y), observation times in original (unwarped) time on
#'   [0, 1].
#' @param amp         Amplitude model list from fit_amp_model() (uses `mu`, `sigma2_phase`, `a_range`).
#' @param ph          Phase model list from fit_phase_model() (uses `mean`, `basis`, `eigen`, `K`).
#' @param t01         Numeric vector, unit-time grid on [0, 1].
#' @param lambda      Numeric scalar >= 0, weight of the ridge penalty ||z||^2 (default 1).
#' @param prior_mean  Numeric vector (K), prior mean of the phase scores c (default 0 = historical mean
#'   warp; may be ILI+-informed).
#' @param prior_var   Numeric vector (K), prior variances of the phase scores (default ph$eigen).
#' @param a_range     Numeric length 2, allowed range of the scale nuisance a (default amp$a_range).
#' @param z_bound     Numeric scalar, search bound on z for K = 1 (default 4); unused for K > 1.
#' @param max_sd      Numeric scalar, soft barrier on |c_k| / sqrt(ph$eigen[k]) (default 3 historical SDs).
#' @return A list with elements:
#'     - `scores`              numeric vector (K): estimated phase scores c_hat = prior_mean + z * sd.
#'     - `z`                   numeric vector (K): standardised scores z_hat.
#'     - `gam`                 numeric vector (grid points): estimated warp gamma on t01.
#'     - `info_share`          numeric vector (K) in [0, 1): data share of curvature per component (NA if
#'                             the Hessian could not be computed).
#'     - `extrapolation`       logical: any |c_k| beyond max_sd - 0.05 historical SDs, or (K = 1) z at the
#'                             search bound.
#'     - `objective`           numeric scalar: J at z_hat.
#'     - `objective_at_prior`  numeric scalar: J at z = 0 (the prior).
estimate_phase <- function(y, s, amp, ph, t01, lambda = 1,
                           prior_mean = rep(0, ph$K), prior_var = ph$eigen,
                           a_range = amp$a_range, z_bound = 4, max_sd = 3) {
  K <- ph$K
  sd0 <- sqrt(prior_var)
  # z: standardised phase scores (length K) -> warp gamma on t01
  warp_of <- function(z) clr_to_warp(ph$mean + drop(ph$basis %*% (prior_mean + z * sd0)), t01)
  # Soft barrier keeping phase scores within max_sd historical SDs, so the
  # warp never extrapolates far beyond the training warps.
  # z: standardised phase scores -> scalar penalty (0 while all |c_k|/sqrt(eigen_k) <= max_sd)
  barrier <- function(z) 1e3 * sum(pmax(abs((prior_mean + z * sd0) / sqrt(ph$eigen)) - max_sd, 0)^2)
  # z: standardised phase scores -> scalar weighted SSE of y vs a * mu(gamma^{-1}(s)), a profiled out
  data_term <- function(z) {
    gam <- warp_of(z)
    tobs <- stats::approx(gam, t01, xout = s, ties = mean, rule = 2)$y
    m <- stats::approx(t01, amp$mu, xout = tobs, rule = 2)$y
    w <- 1 / stats::approx(t01, amp$sigma2_phase, xout = tobs, rule = 2)$y
    mm <- sum(w * m^2)
    a <- if (mm > 1e-12) min(max(sum(w * y * m) / mm, a_range[1]), a_range[2]) else 1
    sum(w * (y - a * m)^2)
  }
  # z: standardised phase scores -> scalar objective J(z) = data term + ridge penalty + barrier
  obj <- function(z) data_term(z) + lambda * sum(z^2) + barrier(z)
  if (K == 1) {
    grid <- seq(-z_bound, z_bound, by = 0.25)
    z0 <- grid[which.min(vapply(grid, obj, numeric(1)))]
    zhat <- stats::optimize(obj, c(max(-z_bound, z0 - 0.5), min(z_bound, z0 + 0.5)))$minimum
  } else {
    starts <- rbind(rep(0, K), diag(1.5, K), diag(-1.5, K))
    fits <- lapply(seq_len(nrow(starts)), function(i)
      stats::optim(starts[i, ], obj, method = "Nelder-Mead", control = list(reltol = 1e-8, maxit = 2000)))
    zhat <- fits[[which.min(vapply(fits, function(f) f$value, numeric(1)))]]$par
  }
  Hd <- tryCatch(stats::optimHess(zhat, data_term), error = function(e) matrix(NA_real_, K, K))
  dcurv <- pmax(diag(Hd), 0)
  info_share <- dcurv / (dcurv + 2 * lambda)
  c_hat <- prior_mean + zhat * sd0
  list(scores = c_hat, z = zhat, gam = warp_of(zhat), info_share = info_share,
       extrapolation = any(abs(c_hat / sqrt(ph$eigen)) > max_sd - 0.05) || (K == 1 && abs(zhat) >= z_bound - 1e-3),
       objective = obj(zhat), objective_at_prior = obj(rep(0, K)))
}

#' Estimate amplitude scores from a partially observed season, given the phase.
#'
#' Conditional-expectation (PACE / ridge) estimate. The observed prefix is mapped to registered time
#' with the predicted warp, t_j = gamma_hat^{-1}(s_j), then
#'   xi_hat = argmin ||y - mu(t) - Phi(t) xi||^2_W + lambda sigma2 (xi - m)' V^{-1} (xi - m),
#' with W = diag(1 / v(t_j)) the relative heteroscedastic weights (v = sigma2_phase / mean, mean 1),
#' V = diag(prior_var) (historical eigenvalues, or transfer residual variances when ILI+ informs the
#' prior) and m the prior mean. lambda = 1 is the Gaussian conditional expectation; lambda is tuned by
#' retrospective validation inside the training seasons.
#' Extrapolation guard: if any score exceeds max_sd historical SDs, lambda is doubled until all scores are
#' inside (the Lagrangian form of ridge constrained to a ball; at most up to lambda * 1e8). A prefix far
#' outside the training seasons can otherwise only be matched by extreme scores that distort the
#' unobserved part of the curve. The bound per component is max(max_sd, |prior_mean_k| / sqrt(eigen_k)).
#' `lambda_used` and `constrained` report when this happened.
#'
#' @param y           Numeric vector, observed prefix values on the scaled (divided by Q95) scale.
#' @param s           Numeric vector (same length as y), observation times in original time on [0, 1].
#' @param gam         Numeric vector (grid points), estimated warp gamma on t01 (e.g. estimate_phase()$gam).
#' @param amp         Amplitude model list from fit_amp_model() (uses `mu`, `basis`, `eigen`, `K`,
#'   `sigma2`, `sigma2_phase`).
#' @param t01         Numeric vector, unit-time grid on [0, 1].
#' @param lambda      Numeric scalar > 0, initial ridge multiplier (default 1 = Gaussian conditional
#'   expectation).
#' @param prior_mean  Numeric vector (K), prior mean m of the amplitude scores (default 0).
#' @param prior_var   Numeric vector (K), prior variances V of the scores (default amp$eigen).
#' @param max_sd      Numeric scalar, extrapolation bound in historical SDs (default 3).
#' @return A list with elements:
#'     - `scores`         numeric vector (K): estimated amplitude scores xi_hat.
#'     - `info_share`     numeric vector (K): diag(Phi' W Phi) / diag(Phi' W Phi + penalty), the data share
#'                        of the precision per component.
#'     - `constrained`    logical: TRUE if lambda had to be increased by the guard.
#'     - `lambda_used`    numeric scalar: final lambda.
#'     - `extrapolation`  logical: constrained, or scores still outside the bound after the guard.
#'     - `t_registered`   numeric vector (length(s)): registered times gamma_hat^{-1}(s_j) of observations.
estimate_amp <- function(y, s, gam, amp, t01, lambda = 1,
                         prior_mean = rep(0, amp$K), prior_var = amp$eigen, max_sd = 3) {
  K <- amp$K
  tobs <- stats::approx(gam, t01, xout = s, ties = mean, rule = 2)$y
  mu_o <- interp_at(t01, amp$mu, tobs)
  Phi_o <- interp_at(t01, amp$basis, tobs)
  # Heteroscedastic noise: sigma2(t) = sigma2 * v(t) / mean(v), with v the
  # training residual-variance profile (see fit_amp_model).
  v <- amp$sigma2_phase / mean(amp$sigma2_phase)
  w <- 1 / stats::approx(t01, v, xout = tobs, rule = 2)$y
  WPhi <- Phi_o * w
  # lam: ridge multiplier -> list(xi = score vector (K), A = penalised normal-equation matrix (K x K))
  solve_at <- function(lam) {
    P <- diag(lam * amp$sigma2 / prior_var, nrow = K, ncol = K)
    A <- crossprod(Phi_o, WPhi) + P
    list(xi = drop(solve(A, crossprod(WPhi, y - mu_o) + P %*% prior_mean)), A = A)
  }
  # The bound never excludes the prior mean itself (an ILI+-informed prior can
  # lie beyond max_sd), otherwise the guard could not be satisfied.
  bound <- pmax(max_sd, abs(prior_mean) / sqrt(amp$eigen) + 1e-8)
  lam <- lambda
  sol <- solve_at(lam)
  while (any(abs(sol$xi / sqrt(amp$eigen)) > bound) && lam < lambda * 1e8) {
    lam <- lam * 2
    sol <- solve_at(lam)
  }
  list(scores = sol$xi, info_share = diag(crossprod(Phi_o, WPhi)) / diag(sol$A),
       constrained = lam > lambda, lambda_used = lam,
       extrapolation = lam > lambda || any(abs(sol$xi / sqrt(amp$eigen)) > bound), t_registered = tobs)
}

#' Registered -> original-time reconstruction on the normalised scale.
#'
#' Builds the registered curve mu + Phi xi, truncates negative values at zero (counted), and unwarps it
#' with f(s) = f*(gamma^{-1}(s)) (see registration.R for the convention). Output stays on the scaled
#' (divided by Q95) scale; multiply by Q to return to counts/rates.
#'
#' @param amp  Amplitude model list from fit_amp_model() (uses `mu`, `basis`).
#' @param xi   Numeric vector (K), amplitude scores (e.g. estimate_amp()$scores).
#' @param gam  Numeric vector (grid points), warp gamma on t01 (e.g. estimate_phase()$gam).
#' @param t01  Numeric vector, unit-time grid on [0, 1].
#' @return A list with elements:
#'     - `registered`            numeric vector (grid points): registered-time curve, truncated at 0.
#'     - `registered_raw`        numeric vector (grid points): registered-time curve before truncation.
#'     - `normalized`            numeric vector (grid points): forecast curve in original time (scaled).
#'     - `gam_inv`               numeric vector (grid points): inverse warp gamma^{-1} on t01.
#'     - `n_negative_truncated`  integer: number of grid points truncated at zero.
reconstruct_curve <- function(amp, xi, gam, t01) {
  registered <- amp$mu + drop(amp$basis %*% xi)
  n_neg <- sum(registered < 0)
  registered_pos <- pmax(registered, 0)
  gam_inv <- invert_warp(gam, t01)
  # f(s) = f*(gamma^{-1}(s))  (see registration.R for the convention)
  normalized <- fdasrvf::warp_f_gamma(registered_pos, t01, gam_inv)
  list(registered = registered_pos, registered_raw = registered, normalized = normalized,
       gam_inv = gam_inv, n_negative_truncated = n_neg)
}
