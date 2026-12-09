# Optional joint phase-amplitude prediction (fit_curve_model(phase_amp = "joint")).
#
# The default ("separate") model estimates the warp from the prefix with a
# scale-only template match, then the amplitude scores given that warp, each
# with its own independent prior.  The joint option instead treats
#   theta = (c, xi)  =  (phase scores, amplitude scores)
# as one vector with a Gaussian prior N(m, Sigma) whose cross-covariance
# Sigma_c,xi is estimated from the historical seasons, and fits both to the
# prefix at once:
#   J(c, xi) = sum_j w_j (y_j - mu(t_j) - Phi(t_j) xi)^2 / sigma2
#              + lambda (theta - m)' Sigma^{-1} (theta - m),   t_j = gamma_c^{-1}(s_j).
# The full amplitude model (not a scale-only template) enters the phase fit,
# and phase-amplitude correlation (e.g. "earlier seasons are larger") is used.
# For fixed c the problem is quadratic in xi, so xi is profiled out in closed
# form and only c is optimised numerically.
#
# This is the score-space analogue of joint FPCA of (amplitude, log-derivative
# warp) in Lee & Jung (2017) / fdasrvf::jointFPCA: a PCA of the concatenated
# standardised scores is an eigen-decomposition of the same correlation matrix.
# fdasrvf::jointFPCA itself is not used because it requires a time_warping()
# object (our registration aligns to an external shared template) and its
# SRSF reconstruction is nonlinear in the scores.
#
# Covariance estimation with few seasons: the correlation matrix R of the
# standardised (phase, amplitude) scores is shrunk towards the identity with
# the analytic Schafer & Strimmer (2005) intensity alpha, R_s = (1-alpha) R +
# alpha I.  Within-block correlations are zero by construction (PC scores),
# so in practice only the phase-amplitude cross-correlations are shrunk.

#' Shrink the cross-block correlation matrix of phase and amplitude scores.
#'
#' Schafer-Strimmer shrinkage intensity computed over the cross-block
#' (phase x amplitude) pairs only: within-block correlations are exactly zero
#' by construction and are kept at zero, so including their sampling variance
#' would over-shrink.  alpha is then raised in steps of 0.05 until R_s is positive definite.
#'
#' @param X      numeric matrix (seasons x p): concatenated score columns, e.g. cbind(phase scores,
#'               amplitude scores).  Columns are standardised internally; zero-variance columns give 0.
#' @param block  vector of length p: block label of each column of X (here 1 = phase, 2 = amplitude);
#'               only pairs with different labels are treated as cross-block.
#' @return A list with elements:
#'     - `R`      matrix (p x p): shrunk correlation matrix R_s, unit diagonal, within-block
#'                off-diagonals set to 0, cross-block entries (1 - alpha) * R_raw.  Identity if
#'                fewer than 3 seasons or no cross-block pairs.
#'     - `alpha`  numeric scalar in [0, 1]: shrinkage intensity used (1 = full shrinkage to identity).
#'     - `R_raw`  matrix (p x p): unshrunk sample correlation crossprod(Z) / (n - 1) of the standardised
#'                columns.
shrink_correlation <- function(X, block) {
  n <- nrow(X)
  Z <- scale(X)
  Z[!is.finite(Z)] <- 0
  R <- crossprod(Z) / (n - 1)
  p <- ncol(Z)
  cross <- outer(block, block, `!=`)
  if (n < 3 || !any(cross)) return(list(R = diag(p), alpha = 1, R_raw = R))
  num <- 0; den <- 0
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    if (!cross[i, j]) next
    w <- Z[, i] * Z[, j]                       # Var-hat(r_ij) from w_kij = z_ki z_kj
    num <- num + n / (n - 1)^3 * sum((w - mean(w))^2)
    den <- den + R[i, j]^2
  }
  alpha <- if (den > 0) min(1, max(0, num / den)) else 1
  Rs <- (1 - alpha) * R * cross
  diag(Rs) <- 1
  # Guard: shrink further if needed so that R_s is positive definite.
  while (min(eigen(Rs, symmetric = TRUE, only.values = TRUE)$values) < 1e-6 && alpha < 1) {
    alpha <- min(1, alpha + 0.05)
    Rs <- (1 - alpha) * R * cross; diag(Rs) <- 1
  }
  list(R = Rs, alpha = alpha, R_raw = R)
}

#' Fit the joint phase-amplitude prior correlation from historical scores.
#'
#' Concatenates the phase (CLR PCA) and amplitude (FPCA) scores of the training seasons, phase first,
#' and estimates their shrunk correlation with shrink_correlation().  Only correlations are stored;
#' variances are supplied at prediction time (prior_var in estimate_joint()).
#'
#' @param amp  amplitude model from fit_amp_model(); uses `scores` (seasons x Ka) and `K`.
#' @param ph   phase model from fit_phase_model(); uses `scores` (seasons x Kp, same season rows as
#'             amp$scores) and `K`.
#' @return A list with elements:
#'     - `R`       matrix (Kp+Ka x Kp+Ka): shrunk correlation of (phase, amplitude) scores; dimnames
#'                 "phase1".."phaseKp", "amp1".."ampKa".
#'     - `R_raw`   matrix (Kp+Ka x Kp+Ka): unshrunk sample correlation, same dimnames.
#'     - `alpha`   numeric scalar in [0, 1]: Schafer-Strimmer shrinkage intensity used.
#'     - `Kp`      integer: number of phase components.
#'     - `Ka`      integer: number of amplitude components.
#'     - `idx_c`   integer vector (length Kp): positions of the phase scores in theta (1..Kp).
#'     - `idx_xi`  integer vector (length Ka): positions of the amplitude scores in theta (Kp+1..Kp+Ka).
fit_joint_prior <- function(amp, ph) {
  S <- cbind(ph$scores, amp$scores)
  sh <- shrink_correlation(S, block = c(rep(1, ph$K), rep(2, amp$K)))
  Kp <- ph$K; Ka <- amp$K
  names <- c(paste0("phase", seq_len(Kp)), paste0("amp", seq_len(Ka)))
  dimnames(sh$R) <- dimnames(sh$R_raw) <- list(names, names)
  list(R = sh$R, R_raw = sh$R_raw, alpha = sh$alpha, Kp = Kp, Ka = Ka,
       idx_c = seq_len(Kp), idx_xi = Kp + seq_len(Ka))
}

#' Joint estimate of (c, xi) from a prefix.
#'
#' Minimises J(c, xi) (file header) with prior covariance Sigma = R * sd sd', sd = sqrt(prior_var).
#' xi is profiled out in closed form for each c; c is optimised over standardised z = (c - m_c) / sd_c
#' (grid + optimize() if Kp = 1, multi-start Nelder-Mead otherwise) with a soft barrier at max_sd
#' historical SDs.  An amplitude guard then doubles the xi penalty until all xi lie within bound.
#'
#' @param y           numeric vector: observed prefix on the normalised (Q-scaled) scale.
#' @param s           numeric vector (same length as y): observation times on the unit [0, 1] grid
#'                    (original, unregistered time).
#' @param amp         amplitude model from fit_amp_model() (uses mu, basis, eigen, sigma2, sigma2_phase).
#' @param ph          phase model from fit_phase_model() (uses mean, basis, eigen).
#' @param jp          joint prior from fit_joint_prior() / hier_joint_prior() (uses R, Kp, Ka, idx_c, idx_xi).
#' @param t01         numeric vector (M): unit-time grid of the model.
#' @param lambda      positive scalar: prior penalty weight; default 1 (Gaussian posterior mode).
#' @param prior_mean  numeric vector (Kp+Ka), phase scores first: prior mean m; default 0 (historical mean).
#' @param prior_var   numeric vector (Kp+Ka), phase first: prior variances; default the historical
#'                    eigenvalues c(ph$eigen, amp$eigen).
#' @param max_sd      numeric scalar: bound on |score| in historical SDs (sqrt(eigen)) for the phase barrier
#'                    and amplitude guard; default 3.  The amplitude bound is widened to include prior_mean.
#' @return A list with elements:
#'     - `phase`  list:
#'         - `scores`         numeric (Kp): estimated phase (CLR PCA) scores c_hat.
#'         - `gam`            numeric (M): estimated warp gamma_c on t01 (registered -> original time).
#'         - `info_share`     numeric (Kp): data curvature / (data + prior curvature) per phase component
#'                            (NA if the Hessian failed).
#'         - `extrapolation`  logical: TRUE if any |c_hat| reaches about max_sd historical SDs.
#'     - `amp`    list:
#'         - `scores`         numeric (Ka): estimated amplitude scores xi given c_hat.
#'         - `info_share`     numeric (Ka): data / (data + prior) curvature per amplitude component
#'                            (computed at lambda, not lambda_used).
#'         - `lambda_used`    numeric: penalty finally used for xi (>= lambda after the guard).
#'         - `constrained`    logical: TRUE if the guard raised the penalty.
#'         - `extrapolation`  logical: same as `constrained`.
estimate_joint <- function(y, s, amp, ph, jp, t01, lambda = 1,
                           prior_mean = rep(0, jp$Kp + jp$Ka),
                           prior_var = c(ph$eigen, amp$eigen),
                           max_sd = 3) {
  ic <- jp$idx_c; ix <- jp$idx_xi
  sdv <- sqrt(prior_var)
  Sigma <- jp$R * outer(sdv, sdv)
  P <- solve(Sigma)
  Pcc <- P[ic, ic, drop = FALSE]; Pxc <- P[ix, ic, drop = FALSE]; Pxx <- P[ix, ix, drop = FALSE]
  m_c <- prior_mean[ic]; m_x <- prior_mean[ix]
  v <- amp$sigma2_phase / mean(amp$sigma2_phase)
  s2 <- amp$sigma2
  hist_sd <- sqrt(c(ph$eigen, amp$eigen))
  bound_x <- pmax(max_sd, abs(m_x) / hist_sd[ix] + 1e-8)

  # warp_of: phase scores c (Kp) -> warp gamma_c on t01 (numeric M).
  warp_of <- function(c) clr_to_warp(ph$mean + drop(ph$basis %*% c), t01)
  # design: phase scores c -> list(mu, Phi (n_obs x Ka), w): mean, basis, weights at gamma_c^{-1}(s).
  design <- function(c) {
    tobs <- stats::approx(warp_of(c), t01, xout = s, ties = mean, rule = 2)$y
    list(mu = interp_at(t01, amp$mu, tobs), Phi = interp_at(t01, amp$basis, tobs),
         w = 1 / stats::approx(t01, v, xout = tobs, rule = 2)$y)
  }
  # xi_given_c: (c, design d, penalty lam_x) -> closed-form conditional minimiser xi (numeric Ka).
  xi_given_c <- function(c, d = design(c), lam_x = lambda) {
    WPhi <- d$Phi * d$w
    A <- crossprod(d$Phi, WPhi) / s2 + lam_x * Pxx
    b <- crossprod(WPhi, y - d$mu) / s2 + lam_x * (Pxx %*% m_x - Pxc %*% (c - m_c))
    drop(solve(A, b))
  }
  # data_term: (c, xi, design d) -> weighted residual sum of squares / sigma2 (scalar).
  data_term <- function(c, xi, d) sum(d$w * (y - d$mu - drop(d$Phi %*% xi))^2) / s2
  # prior_term: (c, xi) -> Mahalanobis distance (theta - m)' P (theta - m) (scalar).
  prior_term <- function(c, xi) {
    th <- c(c, xi) - prior_mean
    drop(t(th) %*% P %*% th)
  }
  # barrier: c -> soft penalty (scalar) for phase scores beyond max_sd historical SDs.
  barrier <- function(c) 1e3 * sum(pmax(abs(c / hist_sd[ic]) - max_sd, 0)^2)
  # obj_c: standardised phase scores z (Kp) -> profiled objective J(c, xi_given_c(c)) + barrier (scalar).
  obj_c <- function(z) {
    c <- m_c + z * sdv[ic]
    d <- design(c)
    xi <- xi_given_c(c, d)
    data_term(c, xi, d) + lambda * prior_term(c, xi) + barrier(c)
  }
  Kp <- jp$Kp
  if (Kp == 1) {
    grid <- seq(-4, 4, by = 0.25)
    z0 <- grid[which.min(vapply(grid, obj_c, numeric(1)))]
    zhat <- stats::optimize(obj_c, c(max(-4, z0 - 0.5), min(4, z0 + 0.5)))$minimum
  } else {
    starts <- rbind(rep(0, Kp), diag(1.5, Kp), diag(-1.5, Kp))
    fits <- lapply(seq_len(nrow(starts)), function(i)
      stats::optim(starts[i, ], obj_c, method = "Nelder-Mead", control = list(reltol = 1e-8, maxit = 2000)))
    zhat <- fits[[which.min(vapply(fits, function(f) f$value, numeric(1)))]]$par
  }
  c_hat <- m_c + zhat * sdv[ic]
  d <- design(c_hat)
  # Amplitude extrapolation guard, as in estimate_amp(): raise the penalty on
  # xi (c held fixed) until all amplitude scores are within bound.
  lam_x <- lambda
  xi <- xi_given_c(c_hat, d, lam_x)
  while (any(abs(xi / hist_sd[ix]) > bound_x) && lam_x < lambda * 1e8) {
    lam_x <- lam_x * 2
    xi <- xi_given_c(c_hat, d, lam_x)
  }
  # Information shares (data vs prior curvature), per block.
  WPhi <- d$Phi * d$w
  dx <- diag(crossprod(d$Phi, WPhi)) / s2
  amp_share <- dx / (dx + lambda * diag(Pxx))
  Hd <- tryCatch(stats::optimHess(zhat, function(z) {
    c <- m_c + z * sdv[ic]; dd <- design(c); data_term(c, xi_given_c(c, dd), dd)
  }), error = function(e) matrix(NA_real_, Kp, Kp))
  dc <- pmax(diag(Hd), 0)
  phase_share <- dc / (dc + 2 * lambda * diag(Pcc) * sdv[ic]^2)
  list(phase = list(scores = c_hat, gam = warp_of(c_hat), info_share = phase_share,
                    extrapolation = any(abs(c_hat / hist_sd[ic]) > max_sd - 0.05)),
       amp = list(scores = xi, info_share = amp_share, lambda_used = lam_x,
                  constrained = lam_x > lambda, extrapolation = lam_x > lambda))
}

#' Tune the joint penalty lambda by inner leave-one-season-out validation.
#'
#' Inner leave-one-season-out tuning of the single joint penalty (same design
#' as tune_penalties(): registration fixed, representations and the joint
#' prior refitted without the held-out training season).  Each held-out curve is truncated at each
#' fraction and the tail RMSE (normalised scale) of estimate_joint() forecasts is averaged per lambda.
#'
#' @param curves         numeric matrix (M grid points x n seasons): scaled (normalised) training curves.
#' @param aligned        numeric matrix (M x n): registered curves, same column order as curves.
#' @param warps          numeric matrix (M x n): warps on t01, same column order.
#' @param t01            numeric vector (M): unit-time grid.
#' @param n_amp          integer: max amplitude components (passed to fit_amp_model()).
#' @param n_phase        integer: max phase components (passed to fit_phase_model()).
#' @param var_threshold  NULL or numeric in (0, 1]: optional variance-explained cap on K.
#' @param grid           numeric vector: candidate lambda values; default c(0.03, 0.1, 0.3, 1, 3, 10).
#' @param fractions      numeric vector in (0, 1): observed fractions of the season used as prefixes;
#'                       prefix length is max(2, floor(fraction * M)); default c(0.25, 0.5, 0.75).
#' @return A list with elements:
#'     - `lambda`      numeric: selected joint penalty (1 if not tuned).
#'     - `tuned`       logical: FALSE when n < 4 seasons (no tuning), TRUE otherwise.
#'     - `error_grid`  named numeric (length(grid); names = grid values): mean tail RMSE per lambda.
#'                     Present only when tuned.
#'     - `note`        character: human-readable description of what was done.
tune_joint <- function(curves, aligned, warps, t01, n_amp, n_phase, var_threshold,
                       grid = c(0.03, 0.1, 0.3, 1, 3, 10), fractions = c(0.25, 0.5, 0.75)) {
  n <- ncol(curves)
  M <- length(t01)
  if (n < 4) return(list(lambda = 1, tuned = FALSE,
                         note = sprintf("Only %d NHSN seasons (< 4): joint penalty not tuned; lambda = 1.", n)))
  err <- numeric(length(grid)); count <- 0
  for (i in seq_len(n)) {
    amp <- fit_amp_model(aligned[, -i, drop = FALSE], n_amp, var_threshold)
    ph <- fit_phase_model(warps[, -i, drop = FALSE], t01, n_phase, var_threshold)
    jp <- fit_joint_prior(amp, ph)
    truth <- curves[, i]
    for (fr in fractions) {
      n_obs <- max(2, floor(fr * M)); tail_idx <- (n_obs + 1):M
      for (g in seq_along(grid)) {
        je <- estimate_joint(truth[seq_len(n_obs)], t01[seq_len(n_obs)], amp, ph, jp, t01, lambda = grid[g])
        rc <- reconstruct_curve(amp, je$amp$scores, je$phase$gam, t01)
        err[g] <- err[g] + rmse(rc$normalized[tail_idx], truth[tail_idx])
      }
      count <- count + 1
    }
  }
  err <- err / count
  list(lambda = grid[which.min(err)], tuned = TRUE, error_grid = stats::setNames(err, grid),
       note = sprintf("Joint penalty tuned by inner leave-one-season-out over %d NHSN seasons.", n))
}
