# Extension 2: hierarchical multi-geography model (national + state NHSN).
#
# With only ~4 NHSN seasons per geography, a model fitted to one geography has
# too few curves to estimate a template, a basis or a score distribution.  The
# hierarchical model pools curves across geographies while keeping them
# distinct:
#   1. Scaling: each geography g is divided by its own training Q95, Q_g (as
#      NHSN and ILI+ are scaled separately in the base model).  Forecasts for
#      g are back-transformed with Q_g only.
#   2. Registration: one template = Karcher mean of all geography-season curves;
#      every curve is pair-aligned to it (as in registration.R).
#   3. Representation: one amplitude FPCA basis and one phase (CLR) PCA basis
#      from the pooled aligned curves / warps (shared shape vocabulary).
#   4. Hierarchy on the scores (per component k, amplitude and phase), with
#      geography and season crossed (seasons are shared national events):
#         score_{g,s,k} = mu_k + a_{g,k} + b_{s,k} + e_{g,s,k}
#      a ~ N(0, tau2) geography, b ~ N(0, sigma2_s) season, e ~ N(0, sigma2_e).
#      The prior for a NEW season of geography g is the empirical-Bayes
#      predictive distribution (see random_effects_prior())
#         mean_g = mu + w_g a_hat_g,   w_g = tau2 / (tau2 + sigma2_e / n_g),
#         var_g  = sigma2_s + sigma2_e + tau2 (1 - w_g),
#      so geographies with few seasons borrow strength from the others and a
#      persistent geography offset (e.g. a state that is always late) is kept
#      to the extent the data support it.
#   5. Prediction re-uses predict_partial_curve() through a per-geography view
#      of the model (hier_geo_model()) that carries Q_g and the geography
#      prior; separate and joint (R/joint.R) prediction are both available.
#      For the joint prior the phase-amplitude correlation is estimated from
#      within-geography-centred scores.
#   6. Penalties are tuned by leave-one-SEASON-out inside the training data
#      (all geographies of a season held out together, with the hierarchical
#      priors refitted), matching how forecasts are made.
# The base model (fit_curve_model) is not changed.  ILI+ is not used in this
# extension (see README).

#' Crossed geography + season random-effects prior for PCA scores.
#'
#' Crossed geography + season random-effects prior (used when there are >= 2
#' geographies and >= 2 seasons; otherwise the one-way model below).
#'   score_{g,s} = mu + a_g + b_s + e_{g,s},  a ~ N(0, tau2), b ~ N(0, sigma2_s), e ~ N(0, sigma2_e)
#' Flu seasons are shared across geographies, so season-to-season variation
#' must not be mistaken for within-geography noise (a one-way model would hide
#' persistent geography offsets).  Effects are estimated by backfitting the
#' additive model (handles unbalanced designs; up to 200 sweeps, sum-to-zero effects); variance
#' components by moments: tau2 = var(a_hat) - mean(sigma2_e / n_g), sigma2_s likewise, both floored
#' at 0; sigma2_e = RSS / (N - k - n_seasons + 1).  Each score component k is treated independently.
#' For a NEW season of geography g the season effect is unknown, so
#'   mean_g = mu + w_g a_hat_g,  w_g = tau2 / (tau2 + sigma2_e / n_g),
#'   var_g  = sigma2_s + sigma2_e + tau2 (1 - w_g).
#' Falls back to random_effects_prior_oneway() if season is NULL, there are < 2 geographies or
#' < 2 seasons, or no residual degrees of freedom remain.
#'
#' @param S          numeric matrix (N geography-seasons x K): PCA scores (amplitude or phase), one row
#'                   per training curve.
#' @param geo        character vector (N): geography of each row of S.
#' @param season     character vector (N) or NULL: season label of each row of S (default NULL ->
#'                   one-way model).
#' @param floor_var  positive scalar: lower bound on the within (residual) variance sigma2_e;
#'                   default 1e-8 (callers pass 1e-6 * max eigenvalue).
#' @return A list with elements:
#'     - `model`          character: "crossed geography + season" (or "one-way geography" on fallback,
#'                        see random_effects_prior_oneway()).
#'     - `geos`           character (k): unique geographies, in order of first appearance in geo.
#'     - `n`              named integer (k): number of seasons (rows of S) per geography.
#'     - `grand`          numeric (K): grand mean mu of each score column.
#'     - `tau2`           numeric (K): geography variance component.
#'     - `sigma2_season`  numeric (K): season variance component sigma2_s.
#'     - `sigma2_within`  numeric (K): residual variance sigma2_e (>= floor_var).
#'     - `weights`        matrix (k x K, rownames geos): shrinkage weights w_g per component.
#'     - `mean`           matrix (k x K, rownames geos): predictive prior mean for a new season of g.
#'     - `var`            matrix (k x K, rownames geos): predictive prior variance for a new season of g.
#'     - `geo_effects`    matrix (k x K): unshrunk backfitted geography effects a_hat (rows in geos
#'                        order; rownames are integer codes from rowsum(), not geography names).
#'     - `new`            list, prior for a geography with no training seasons:
#'         - `mean`  numeric (K): grand mean mu.
#'         - `var`   numeric (K): sigma2_s + sigma2_e + tau2.
random_effects_prior <- function(S, geo, season = NULL, floor_var = 1e-8) {
  geos <- unique(geo); k <- length(geos); N <- nrow(S); K <- ncol(S)
  seas <- unique(season)
  if (is.null(season) || k < 2 || length(seas) < 2 || N - k - length(seas) + 1 < 1) {
    return(random_effects_prior_oneway(S, geo, floor_var))
  }
  gi <- match(geo, geos); si <- match(season, seas)
  ng <- tabulate(gi, k); ns <- tabulate(si, length(seas))
  mu <- colMeans(S)
  a <- matrix(0, k, K); b <- matrix(0, length(seas), K)
  for (it in 1:200) {
    a_old <- a
    R <- S - matrix(mu, N, K, byrow = TRUE) - b[si, , drop = FALSE]
    a <- rowsum(R, gi) / ng; a <- sweep(a, 2, colMeans(a))
    R <- S - matrix(mu, N, K, byrow = TRUE) - a[gi, , drop = FALSE]
    b <- rowsum(R, si) / ns; b <- sweep(b, 2, colMeans(b))
    if (max(abs(a - a_old)) < 1e-10) break
  }
  E <- S - matrix(mu, N, K, byrow = TRUE) - a[gi, , drop = FALSE] - b[si, , drop = FALSE]
  s2e <- pmax(colSums(E^2) / (N - k - length(seas) + 1), floor_var)
  tau2 <- pmax(0, apply(a, 2, stats::var) - s2e * mean(1 / ng))
  s2s <- pmax(0, apply(b, 2, stats::var) - s2e * mean(1 / ns))
  w <- matrix(sapply(seq_len(K), function(j) tau2[j] / (tau2[j] + s2e[j] / ng)), nrow = k)
  mean <- sweep(w * a, 2, mu, `+`)
  var <- sweep(sweep(1 - w, 2, tau2, `*`), 2, s2s + s2e, `+`)
  dimnames(mean) <- dimnames(var) <- dimnames(w) <- list(geos, NULL)
  list(model = "crossed geography + season", geos = geos, n = stats::setNames(ng, geos), grand = mu,
       tau2 = tau2, sigma2_season = s2s, sigma2_within = s2e,
       weights = w, mean = mean, var = var, geo_effects = a,
       new = list(mean = mu, var = s2s + s2e + tau2))
}

#' One-way geography random-effects prior for PCA scores (fallback).
#'
#' score_{g,s} = mu + a_g + e_{g,s}, with ANOVA (method-of-moments) estimates per component:
#' sigma2_e = within-geography mean square, tau2 = max(0, (MSB - MSW) / n0).  Season variation is
#' not separated (it is absorbed in sigma2_e).  With one season per geography (N <= k) the within
#' variance is the total variance of each column and tau2 = 0.
#'
#' @param S          numeric matrix (N geography-seasons x K): PCA scores, one row per training curve.
#' @param geo        character vector (N): geography of each row of S.
#' @param floor_var  positive scalar: lower bound on the within variance (applied after tau2 is
#'                   computed); default 1e-8.
#' @return A list with elements:
#'     - `model`          character: "one-way geography".
#'     - `geos`           character (k): unique geographies, in order of first appearance.
#'     - `n`              named numeric (k): number of rows of S per geography.
#'     - `grand`          numeric (K): grand mean of each score column.
#'     - `tau2`           numeric (K): geography variance component (0 if k = 1 or N <= k).
#'     - `sigma2_season`  numeric (K): all zeros (no season effect in this model).
#'     - `sigma2_within`  numeric (K): within-geography variance MSW (>= floor_var).
#'     - `weights`        matrix (k x K, rownames geos): shrinkage weights w_g = tau2 / (tau2 + MSW / n_g).
#'     - `mean`           matrix (k x K, rownames geos): prior mean grand + w_g (geo mean - grand).
#'     - `var`            matrix (k x K, rownames geos): prior variance MSW + tau2 (1 - w_g).
#'     - `geo_effects`    matrix (k x K, no rownames, rows in geos order): unshrunk geography mean minus
#'                        grand mean.
#'     - `new`            list, prior for a geography with no training seasons:
#'         - `mean`  numeric (K): grand mean.
#'         - `var`   numeric (K): MSW + tau2.
random_effects_prior_oneway <- function(S, geo, floor_var = 1e-8) {
  geos <- unique(geo)
  k <- length(geos); N <- nrow(S); K <- ncol(S)
  ng <- as.numeric(table(factor(geo, levels = geos)))
  gm <- do.call(rbind, lapply(geos, function(g) colMeans(S[geo == g, , drop = FALSE])))
  grand <- colMeans(S)
  if (N > k) {
    msw <- colSums((S - gm[match(geo, geos), , drop = FALSE])^2) / (N - k)
  } else {
    msw <- apply(S, 2, stats::var)       # one season per geography: no within estimate
  }
  if (k > 1 && N > k) {
    msb <- colSums(ng * sweep(gm, 2, grand)^2) / (k - 1)
    n0 <- (N - sum(ng^2) / N) / (k - 1)
    tau2 <- pmax(0, (msb - msw) / n0)
  } else tau2 <- rep(0, K)
  msw <- pmax(msw, floor_var)
  w <- matrix(sapply(seq_len(K), function(j) tau2[j] / (tau2[j] + msw[j] / ng)), nrow = k)
  mean <- sweep(w * sweep(gm, 2, grand), 2, grand, `+`)
  var <- sweep(sweep(1 - w, 2, tau2, `*`), 2, msw, `+`)
  dimnames(mean) <- dimnames(var) <- dimnames(w) <- list(geos, NULL)
  list(model = "one-way geography", geos = geos, n = stats::setNames(ng, geos), grand = grand, tau2 = tau2,
       sigma2_season = rep(0, K), sigma2_within = msw,
       weights = w, mean = mean, var = var, geo_effects = sweep(gm, 2, grand),
       new = list(mean = grand, var = msw + tau2))
}

#' Joint phase-amplitude prior correlation from within-geography-centred scores.
#'
#' Subtracts each geography's mean from the pooled amplitude and phase scores (so persistent
#' geography offsets do not create spurious phase-amplitude correlation), then calls
#' fit_joint_prior().  Only scores are centred; eigenvalues and bases are unchanged.
#'
#' @param amp  pooled amplitude model from fit_amp_model() (scores: N curves x Ka).
#' @param ph   pooled phase model from fit_phase_model() (scores: N curves x Kp, same row order).
#' @param geo  character vector (N): geography of each score row.
#' @return The list returned by fit_joint_prior(), with elements:
#'     - `R`       matrix (Kp+Ka x Kp+Ka): shrunk correlation of the centred (phase, amplitude) scores.
#'     - `R_raw`   matrix (Kp+Ka x Kp+Ka): unshrunk correlation of the centred scores.
#'     - `alpha`   numeric scalar: shrinkage intensity.
#'     - `Kp`, `Ka`  integers: numbers of phase and amplitude components.
#'     - `idx_c`, `idx_xi`  integer vectors: positions of phase / amplitude scores in theta.
hier_joint_prior <- function(amp, ph, geo) {
  # centre: score matrix S (N x K) -> S minus its per-geography column means (N x K).
  centre <- function(S) S - apply(S, 2, function(x) stats::ave(x, geo))
  a2 <- amp; a2$scores <- centre(amp$scores)
  p2 <- ph; p2$scores <- centre(ph$scores)
  fit_joint_prior(a2, p2)
}

#' Extract the score prior for one geography.
#'
#' Returns the row of the hierarchical prior for geography g, or the new-geography prior
#' (pr$new) when g had no training seasons.
#'
#' @param pr  prior list from random_effects_prior() / random_effects_prior_oneway().
#' @param g   character scalar: geography name.
#' @return A list with elements:
#'     - `mean`  numeric (K): prior mean of the scores for a new season of g.
#'     - `var`   numeric (K): prior variance of the scores for a new season of g.
geo_prior <- function(pr, g) {
  i <- match(g, pr$geos)
  if (is.na(i)) pr$new else list(mean = pr$mean[i, ], var = pr$var[i, ])
}

#' Tune the penalties by leave-one-season-out with hierarchical priors.
#'
#' Season-grouped penalty tuning with hierarchical priors (see header, item 6).  For each training
#' season all its geography curves are held out; bases and random-effects priors (and the joint prior)
#' are refitted on the rest with registration fixed.  Each held-out curve is truncated at each fraction
#' and the tail RMSE (normalised scale) is accumulated over the lambda grid.
#'
#' @param X              numeric matrix (M grid points x N geography-seasons): Q_g-scaled curves.
#' @param aligned        numeric matrix (M x N): registered curves, same column order as X.
#' @param warps          numeric matrix (M x N): warps on t01, same column order.
#' @param geo            character vector (N): geography of each column.
#' @param season         character vector (N): season label of each column.
#' @param t01            numeric vector (M): unit-time grid.
#' @param n_amp          integer: max amplitude components.
#' @param n_phase        integer: max phase components.
#' @param var_threshold  NULL or numeric in (0, 1]: optional variance-explained cap on K.
#' @param grid           numeric vector (length G): candidate lambda values (no default).
#' @param fractions      numeric vector in (0, 1): observed fractions; prefix length
#'                       max(2, floor(fraction * M)) (no default).
#' @param joint          logical: also tune the joint penalty with estimate_joint().
#' @return If fewer than 3 distinct seasons, a list with elements:
#'     - `lambda_amp`, `lambda_phase`, `lambda_joint`  numeric: all 1 (lambda_joint is 1 even if
#'                                                     joint = FALSE).
#'     - `tuned`  logical FALSE.
#'     - `note`   character: explanation.
#'   Otherwise a list with elements:
#'     - `lambda_phase`      numeric: selected phase penalty (separate mode).
#'     - `lambda_amp`        numeric: selected amplitude penalty (separate mode).
#'     - `lambda_joint`      numeric selected joint penalty, or NULL if joint = FALSE.
#'     - `tuned`             logical TRUE.
#'     - `error_grid`        matrix (G x G, no dimnames): mean tail RMSE; rows = lambda_phase index,
#'                           columns = lambda_amp index into grid.
#'     - `error_grid_joint`  named numeric (G; names = grid) of mean joint tail RMSE, or NULL.
#'     - `note`              character: description of the tuning performed.
tune_hierarchical <- function(X, aligned, warps, geo, season, t01, n_amp, n_phase, var_threshold,
                              grid, fractions, joint) {
  seasons <- unique(season)
  if (length(seasons) < 3) {
    return(list(lambda_amp = 1, lambda_phase = 1, lambda_joint = 1, tuned = FALSE,
                note = sprintf("Only %d training seasons (< 3): penalties not tuned; lambda = 1.", length(seasons))))
  }
  M <- length(t01); G <- length(grid)
  err <- matrix(0, G, G); err_j <- numeric(G); cnt <- 0
  for (s in seasons) {
    tr <- season != s
    amp <- fit_amp_model(aligned[, tr, drop = FALSE], n_amp, var_threshold)
    ph <- fit_phase_model(warps[, tr, drop = FALSE], t01, n_phase, var_threshold)
    pa <- random_effects_prior(amp$scores, geo[tr], season[tr], 1e-6 * max(amp$eigen))
    pp <- random_effects_prior(ph$scores, geo[tr], season[tr], 1e-6 * max(ph$eigen))
    jp <- if (joint) hier_joint_prior(amp, ph, geo[tr])
    for (j in which(!tr)) {
      qa <- geo_prior(pa, geo[j]); qp <- geo_prior(pp, geo[j])
      truth <- X[, j]
      for (fr in fractions) {
        n_obs <- max(2, floor(fr * M)); ti <- (n_obs + 1):M
        y <- truth[seq_len(n_obs)]; so <- t01[seq_len(n_obs)]
        for (a in seq_len(G)) {
          pe <- estimate_phase(y, so, amp, ph, t01, grid[a], qp$mean, qp$var)
          for (b in seq_len(G)) {
            ae <- estimate_amp(y, so, pe$gam, amp, t01, grid[b], qa$mean, qa$var)
            err[a, b] <- err[a, b] + rmse(reconstruct_curve(amp, ae$scores, pe$gam, t01)$normalized[ti], truth[ti])
          }
          if (joint) {
            je <- estimate_joint(y, so, amp, ph, jp, t01, grid[a], c(qp$mean, qa$mean), c(qp$var, qa$var))
            err_j[a] <- err_j[a] + rmse(reconstruct_curve(amp, je$amp$scores, je$phase$gam, t01)$normalized[ti], truth[ti])
          }
        }
        cnt <- cnt + 1
      }
    }
  }
  err <- err / cnt
  best <- arrayInd(which.min(err), dim(err))
  list(lambda_phase = grid[best[1]], lambda_amp = grid[best[2]],
       lambda_joint = if (joint) grid[which.min(err_j)] else NULL, tuned = TRUE,
       error_grid = err, error_grid_joint = if (joint) stats::setNames(err_j / cnt, grid),
       note = sprintf("Penalties tuned by leave-one-season-out over %d seasons x %d geographies.",
                      length(seasons), length(unique(geo))))
}

#' Fit the hierarchical multi-geography model.
#'
#' Validates and scales each geography by its own training quantile Q_g, registers all pooled
#' geography-season curves to one Karcher-mean template, fits shared amplitude FPCA and phase CLR PCA
#' bases, fits crossed geography x season random-effects priors on the scores, and tunes penalties by
#' leave-one-season-out (steps 1-6 of the file header).  Other arguments are as in fit_curve_model().
#'
#' @param curves_by_geo       named list of (week x season) matrices, one per
#'                            geography; column names are season labels.  All matrices must have
#'                            the same number of rows M (the first one defines M).  Geographies
#'                            with no complete season are dropped with a warning.
#' @param time                optional numeric vector (M): time grid (default seq(0, 1, length.out = M)).
#' @param n_amp_components    integer: max amplitude components (capped at N - 1); default 3.
#' @param n_phase_components  integer: max phase components (capped at N - 1); default 3.
#' @param var_threshold       NULL (default) or numeric in (0, 1]: variance-explained cap on K.
#' @param reg_lambda          numeric: fdasrvf elastic-registration roughness penalty; default 0.05.
#' @param quantile_prob       numeric in (0, 1): quantile defining the per-geography scale Q_g;
#'                            default 0.95.
#' @param max_gap             integer: longest interior NA gap (weeks) that is interpolated; longer
#'                            gaps drop the season; default 2.
#' @param phase_amp           "separate" or "joint" (joint also supports separate): "joint" also fits
#'                            the joint prior (hier_joint_prior()) and tunes its penalty.
#' @param tune                logical: tune penalties with tune_hierarchical(); FALSE uses lambda = 1.
#' @param lambda_grid         numeric vector: candidate penalties; default c(0.03, 0.1, 0.3, 1, 3, 10).
#' @param tune_fractions      numeric vector: prefix fractions used in tuning; default c(0.25, 0.5, 0.75).
#' @return Object of class "flu_hier_model": a list with elements:
#'     - `time`          numeric (M): time grid.
#'     - `t01`           numeric (M): time grid mapped to [0, 1].
#'     - `M`             integer: number of weekly grid points.
#'     - `geos`          character: retained geographies (those with >= 1 complete season).
#'     - `geo`           character (N): geography of each pooled curve (column order of the matrices).
#'     - `season`        character (N): season label of each pooled curve.
#'     - `scaling`       list:
#'         - `Q`     named numeric (one per geography): training quantile Q_g (original units).
#'         - `prob`  numeric: quantile_prob.
#'     - `data`          list:
#'         - `original`  named list of matrices (M x n_g): validated (interpolated) curves, original scale.
#'         - `scaled`    named list of matrices (M x n_g): original / Q_g.
#'     - `template`      numeric (M): Karcher-mean template on the scaled scale.
#'     - `registration`  list of matrices (M x N; columns named "geo|season"):
#'         - `aligned`        registered curves.
#'         - `warps`          warps gamma on t01.
#'         - `inverse_warps`  inverse warps gamma^{-1} on t01.
#'     - `amp`           pooled amplitude model from fit_amp_model() (mu, basis, eigen, scores N x Ka,
#'                       K, var_explained, n, a_range, sigma2, noise_var, resid_var, sigma2_phase).
#'     - `phase`         pooled phase model from fit_phase_model() (mean, basis, eigen, scores N x Kp,
#'                       K, var_explained, n, eps, mean_warp, diagnostics).
#'     - `priors`        list:
#'         - `amp`    random_effects_prior() result for the amplitude scores.
#'         - `phase`  random_effects_prior() result for the phase scores.
#'     - `joint_prior`   hier_joint_prior() result if phase_amp = "joint", else NULL.
#'     - `tuning`        tune_hierarchical() result, or if tune = FALSE list(lambda_amp = 1,
#'                       lambda_phase = 1, lambda_joint = 1 or NULL (separate), tuned = FALSE, note).
#'     - `settings`      list: phase_amp, reg_lambda, n_amp_components, n_phase_components, max_gap.
#'     - `sample_sizes`  data.frame, one row per geography: geography, n_seasons,
#'                       amp_shrink_weight_pc1, phase_shrink_weight_pc1 (prior weights w_g for PC1).
#'     - `notes`         character: validation notes, exclusion warnings and the tuning note.
fit_hierarchical_model <- function(curves_by_geo,
                                   time = NULL,
                                   n_amp_components = 3,
                                   n_phase_components = 3,
                                   var_threshold = NULL,
                                   reg_lambda = 0.05,
                                   quantile_prob = 0.95,
                                   max_gap = 2,
                                   phase_amp = c("separate", "joint"),
                                   tune = TRUE,
                                   lambda_grid = c(0.03, 0.1, 0.3, 1, 3, 10),
                                   tune_fractions = c(0.25, 0.5, 0.75)) {
  phase_amp <- match.arg(phase_amp)
  if (!is.list(curves_by_geo) || is.null(names(curves_by_geo)) || anyDuplicated(names(curves_by_geo))) {
    stop("curves_by_geo must be a list with unique geography names.")
  }
  M <- nrow(curves_by_geo[[1]])
  time <- time %||% seq(0, 1, length.out = M)
  t01 <- to_unit_time(time, time)

  # 1. Validate and scale each geography separately.
  val <- lapply(names(curves_by_geo), function(g)
    validate_curves(curves_by_geo[[g]], colnames(curves_by_geo[[g]]), g, max_gap, n_grid = M))
  names(val) <- names(curves_by_geo)
  notes <- unlist(lapply(val, `[[`, "notes"), use.names = FALSE)
  keep <- vapply(val, function(v) length(v$seasons) > 0, logical(1))
  if (any(!keep)) {
    w <- paste("No complete training seasons (geography excluded):", paste(names(val)[!keep], collapse = ", "))
    warning(w, call. = FALSE); notes <- c(notes, w)
  }
  val <- val[keep]
  geos <- names(val)
  Q <- vapply(geos, function(g) compute_scale(val[[g]]$curves, quantile_prob, g), numeric(1))
  scaled <- lapply(geos, function(g) val[[g]]$curves / Q[[g]])
  names(scaled) <- geos
  X <- do.call(cbind, unname(scaled))
  geo <- rep(geos, vapply(scaled, ncol, integer(1)))
  season <- unlist(lapply(scaled, colnames), use.names = FALSE)
  colnames(X) <- paste(geo, season, sep = "|")
  if (ncol(X) < 3) stop("At least 3 complete geography-seasons are required.")

  # 2-3. Shared template, registration and bases.
  template <- karcher_template(X, t01, reg_lambda)
  reg <- align_to_template(X, template, t01, reg_lambda)
  amp <- fit_amp_model(reg$aligned, n_amp_components, var_threshold)
  ph <- fit_phase_model(reg$warps, t01, n_phase_components, var_threshold)

  # 4. Hierarchical score priors.
  priors <- list(amp = random_effects_prior(amp$scores, geo, season, 1e-6 * max(amp$eigen)),
                 phase = random_effects_prior(ph$scores, geo, season, 1e-6 * max(ph$eigen)))
  joint_prior <- if (phase_amp == "joint") hier_joint_prior(amp, ph, geo)

  # 6. Tuning.
  tuning <- if (tune) {
    tune_hierarchical(X, reg$aligned, reg$warps, geo, season, t01, n_amp_components, n_phase_components,
                      var_threshold, lambda_grid, tune_fractions, joint = phase_amp == "joint")
  } else list(lambda_amp = 1, lambda_phase = 1, lambda_joint = if (phase_amp == "joint") 1, tuned = FALSE,
              note = "Tuning disabled; lambda = 1.")
  notes <- c(notes, tuning$note)

  hm <- list(time = time, t01 = t01, M = M, geos = geos, geo = geo, season = season,
             scaling = list(Q = Q, prob = quantile_prob),
             data = list(original = lapply(val, `[[`, "curves"), scaled = scaled),
             template = template, registration = list(aligned = reg$aligned, warps = reg$warps,
                                                       inverse_warps = apply(reg$warps, 2, invert_warp, t01 = t01)),
             amp = amp, phase = ph, priors = priors, joint_prior = joint_prior, tuning = tuning,
             settings = list(phase_amp = phase_amp, reg_lambda = reg_lambda, n_amp_components = n_amp_components,
                             n_phase_components = n_phase_components, max_gap = max_gap),
             sample_sizes = data.frame(geography = geos, n_seasons = as.integer(table(factor(geo, levels = geos))),
                                       amp_shrink_weight_pc1 = priors$amp$weights[, 1],
                                       phase_shrink_weight_pc1 = priors$phase$weights[, 1]),
             notes = notes)
  class(hm) <- "flu_hier_model"
  hm
}

#' Build a per-geography flu_curve_model view of the hierarchical model.
#'
#' A flu_curve_model view of the hierarchical model for one geography, so the
#' base predict_partial_curve() (and its checks/warnings) can be reused.  The shared bases are
#' carried with the geography's score priors (prior_mean / prior_var) and scale Q_g.
#'
#' @param hm   fitted "flu_hier_model" from fit_hierarchical_model().
#' @param geo  character scalar: a geography in hm$geos (error otherwise).
#' @return Object of class "flu_curve_model" (a reduced version of fit_curve_model()'s output), a list:
#'     - `time`, `t01`, `M`  as in hm.
#'     - `scaling`       list: `Q_H` numeric (Q_g of this geography), `Q_L` NULL, `prob` numeric.
#'     - `registration`  list: `template` numeric (M), the shared template.
#'     - `nhsn`          list:
#'         - `amp`    hm$amp plus `prior_mean`, `prior_var` (numeric Ka) from geo_prior(hm$priors$amp, geo).
#'         - `phase`  hm$phase plus `prior_mean`, `prior_var` (numeric Kp) from the phase prior.
#'     - `ili`, `transfer`  NULL (ILI+ not used).
#'     - `tuning`        list: `lambda_amp`, `lambda_phase` numeric.
#'     - `joint`         NULL, or list: `prior` = hm$joint_prior,
#'                       `tuning` = list(lambda = hm$tuning$lambda_joint).
#'     - `settings`      list: `phase_amp` character.
#'     - `historical_mean_nhsn`  numeric (M): mean of this geography's training curves, original scale.
#'     - `geography`     character: geo.
#'     - `hierarchical`  logical TRUE.
hier_geo_model <- function(hm, geo) {
  if (!geo %in% names(hm$scaling$Q)) {
    stop("Geography '", geo, "' has no training seasons, so no scaling constant Q_g; add at least one complete season.")
  }
  qa <- geo_prior(hm$priors$amp, geo); qp <- geo_prior(hm$priors$phase, geo)
  amp <- hm$amp; amp$prior_mean <- qa$mean; amp$prior_var <- qa$var
  ph <- hm$phase; ph$prior_mean <- qp$mean; ph$prior_var <- qp$var
  m <- list(time = hm$time, t01 = hm$t01, M = hm$M,
            scaling = list(Q_H = unname(hm$scaling$Q[geo]), Q_L = NULL, prob = hm$scaling$prob),
            registration = list(template = hm$template),
            nhsn = list(amp = amp, phase = ph), ili = NULL, transfer = NULL,
            tuning = list(lambda_amp = hm$tuning$lambda_amp, lambda_phase = hm$tuning$lambda_phase),
            joint = if (!is.null(hm$joint_prior)) list(prior = hm$joint_prior, tuning = list(lambda = hm$tuning$lambda_joint)),
            settings = list(phase_amp = hm$settings$phase_amp),
            historical_mean_nhsn = rowMeans(hm$data$original[[geo]]),
            geography = geo, hierarchical = TRUE)
  class(m) <- "flu_curve_model"
  m
}

#' Forecast a partially observed season for one geography of a hierarchical model.
#'
#' Thin wrapper: predict_partial_curve(hier_geo_model(hm, geo), observed, ...).
#'
#' @param hm        fitted "flu_hier_model" from fit_hierarchical_model().
#' @param geo       character scalar: geography in hm$geos.
#' @param observed  numeric vector: the geography's NHSN prefix on the original scale (NA allowed).
#' @param ...       further arguments to predict_partial_curve() (e.g. observed_time, lambda_amp,
#'                  lambda_phase, continuity, decay_weeks, phase_amp, lambda_joint, quiet).
#' @return Object of class "flu_curve_forecast" from predict_partial_curve() (forecast_normalized,
#'   forecast_original, forecast_combined, registered_*, scores, warp, diagnostics, ...), with the
#'   geography's Q_g as Q_H.
predict_hierarchical <- function(hm, geo, observed, ...) {
  predict_partial_curve(hier_geo_model(hm, geo), observed, ...)
}

#' Print a summary of a hierarchical model.
#'
#' Prints the numbers of geographies, curves and seasons, the template, the numbers of components
#' (with cumulative variance explained), the per-component geography / season / residual variance
#' shares of the amplitude and phase score priors, the penalties, the joint shrinkage alpha (if
#' any) and the sample_sizes table.
#'
#' @param x    "flu_hier_model" from fit_hierarchical_model().
#' @param ...  ignored.
#' @return x, invisibly (called for its printed side effect).
print.flu_hier_model <- function(x, ...) {
  cat("Hierarchical functional NHSN model\n")
  cat(sprintf("  geographies: %d | curves: %d | seasons: %s\n", length(x$geos), length(x$geo),
              paste(sort(unique(x$season)), collapse = " ")))
  cat("  template: Karcher mean of all", length(x$geo), "geography-season curves\n")
  cat(sprintf("  amplitude K = %d (%.1f%% var) | phase K = %d (%.1f%% var)\n", x$amp$K, 100 * tail(x$amp$var_explained, 1),
              x$phase$K, 100 * tail(x$phase$var_explained, 1)))
  # vs: prior list p -> 3 x K matrix of variance shares (geography, season, residual), rounded.
  vs <- function(p) round(rbind(geography = p$tau2, season = p$sigma2_season, residual = p$sigma2_within) /
                            matrix(p$tau2 + p$sigma2_season + p$sigma2_within, 3, length(p$tau2), byrow = TRUE), 2)
  cat("  score prior:", x$priors$amp$model, "random effects. Variance shares by component:\n")
  cat("  amplitude:\n"); print(vs(x$priors$amp))
  cat("  phase:\n"); print(vs(x$priors$phase))
  cat(sprintf("  lambda_amp = %g | lambda_phase = %g%s (%s)\n", x$tuning$lambda_amp, x$tuning$lambda_phase,
              if (!is.null(x$tuning$lambda_joint)) sprintf(" | lambda_joint = %g", x$tuning$lambda_joint) else "",
              if (isTRUE(x$tuning$tuned)) "tuned" else "default"))
  if (!is.null(x$joint_prior)) cat(sprintf("  joint prior shrinkage alpha = %.2f\n", x$joint_prior$alpha))
  print(x$sample_sizes, row.names = FALSE, digits = 3)
  invisible(x)
}

# ---------------------------------------------------------------------------
#' Retrospective validation of the hierarchical model against per-geography and baseline forecasts.
#'
#' Validation: hold out a whole season for every geography (its full curves
#' are never in training), refit everything, reveal each geography's prefix,
#' and score national and state forecasts.
#'   loso:    train on all other seasons
#'   rolling: train on strictly earlier seasons (>= min_train_seasons)
#' Configurations per geography:
#'   hier_sep / hier_joint         hierarchical model (all geographies)
#'   geo_only_sep / geo_only_joint base fit_curve_model() on that geography only
#'                                 (needs >= 3 training seasons)
#'   hist_mean, persistence        baselines (training mean curve; last observed value carried forward)
#' Folds run serially or on a PSOCK cluster (workers source every R/*.R file relative to the working
#' directory).  Fit warnings are muffled.
#'
#' @param curves_by_geo      named list of (week x season) matrices, original scale, one per geography;
#'                           column names are season labels.
#' @param fractions          numeric vector in (0, 1): observed fractions of the held-out season;
#'                           prefix length max(2, floor(fraction * M)); default c(0.25, 0.5, 0.75).
#' @param scheme             "loso" (default) or "rolling" (see above; rolling compares season labels
#'                           as strings).
#' @param min_train_seasons  integer: folds with fewer training seasons are skipped; default 2.
#' @param phase_amp_modes    character subset of c("separate", "joint"): prediction modes evaluated;
#'                           the models are fitted with phase_amp = "joint" if "joint" is included.
#' @param geo_only           logical: also evaluate the base single-geography model; default TRUE.
#' @param fit_args           list: extra arguments for fit_hierarchical_model(); default list().  The
#'                           ones that fit_curve_model() also accepts (e.g. time, n_amp_components,
#'                           reg_lambda, tune, lambda_grid) are passed to the geo-only fit as well, so
#'                           both models are compared under the same settings.
#' @param cores              integer: number of parallel workers; 1 (default) runs serially.
#' @param verbose            logical: print a progress message per fold (or once in parallel).
#' @return A list with elements:
#'     - `scheme`       character: the scheme used.
#'     - `metrics`      data.frame, one row per (geography, held-out season, fraction, config), columns:
#'                      scheme, geo, heldout, fraction, config, n_train_geo (training seasons of geo),
#'                      rmse_full, mae_full (whole season, original scale), rmse_tail, mae_tail
#'                      (unobserved weeks only), rel_rmse_tail (rmse_tail / held-out season peak).
#'     - `summary`      data.frame of means over held-out seasons by geo x config x fraction, columns:
#'                      geo, config, fraction, rmse_full, mae_full, rmse_tail, mae_tail, rel_rmse_tail,
#'                      skill_vs_hist_mean (1 - rmse_tail / hist_mean rmse_tail); sorted by geo,
#'                      fraction, rmse_tail.
#'     - `predictions`  named list (names "geo@heldout@fraction"), each a list:
#'         - `geo`, `heldout`  character; `fraction` numeric; `n_obs` integer prefix length.
#'         - `truth`      numeric (M): held-out curve, original scale.
#'         - `forecasts`  named list (by config) of numeric (M) forecasts, original scale.
#'     - `folds`        named list (by held-out season), each a list:
#'         - `Q`                named numeric: per-geography scales Q_g of the fold's model.
#'         - `tuning`           list: lambda_amp, lambda_phase, lambda_joint of the fold's model.
#'         - `geo_share_amp`    numeric (Ka): tau2 / (tau2 + sigma2_season + sigma2_within), amplitude.
#'         - `geo_share_phase`  numeric (Kp): same for phase.
validate_hierarchical <- function(curves_by_geo, fractions = c(0.25, 0.5, 0.75),
                                  scheme = c("loso", "rolling"), min_train_seasons = 2,
                                  phase_amp_modes = c("separate", "joint"), geo_only = TRUE,
                                  fit_args = list(), cores = 1, verbose = TRUE) {
  scheme <- match.arg(scheme)
  phase_amp_modes <- match.arg(phase_amp_modes, c("separate", "joint"), several.ok = TRUE)
  force(curves_by_geo); force(fit_args)   # evaluate promises before shipping to parallel workers
  joint <- "joint" %in% phase_amp_modes
  all_seasons <- sort(unique(unlist(lapply(curves_by_geo, colnames))))
  folds <- list()
  for (s in all_seasons) {
    tr <- if (scheme == "loso") setdiff(all_seasons, s) else all_seasons[all_seasons < s]
    if (length(tr) >= min_train_seasons) folds[[s]] <- list(heldout = s, train = tr)
  }
  if (!length(folds)) stop("No folds with at least ", min_train_seasons, " training seasons.")
  sfx <- c(separate = "sep", joint = "joint")
  # quiet_fit: (function f, argument list args) -> do.call(f, args) with all warnings muffled.
  quiet_fit <- function(f, args) withCallingHandlers(do.call(f, args), warning = function(w) invokeRestart("muffleWarning"))

  # run_fold: fold f = list(heldout, train) -> list(rows = metric data.frames, preds, info).
  run_fold <- function(f) {
    train <- lapply(curves_by_geo, function(C) C[, intersect(colnames(C), f$train), drop = FALSE])
    train <- train[vapply(train, ncol, integer(1)) > 0]
    hm <- quiet_fit(fit_hierarchical_model, c(list(curves_by_geo = train, phase_amp = if (joint) "joint" else "separate"), fit_args))
    rows <- list(); preds <- list()
    for (g in names(curves_by_geo)) {
      C <- curves_by_geo[[g]]
      if (!f$heldout %in% colnames(C) || anyNA(C[, f$heldout]) || !g %in% hm$geos) next
      truth <- C[, f$heldout]
      M <- length(truth)
      go <- NULL
      if (geo_only && ncol(hm$data$original[[g]]) >= 3) {
        shared_args <- fit_args[intersect(names(fit_args), setdiff(names(formals(fit_curve_model)), "phase_amp"))]
        go <- quiet_fit(fit_curve_model, c(list(nhsn_curves = hm$data$original[[g]], phase_amp = if (joint) "joint" else "separate"),
                                           shared_args))
      }
      view <- hier_geo_model(hm, g)
      hist_mean <- rowMeans(hm$data$original[[g]])
      for (fr in fractions) {
        n_obs <- max(2, floor(fr * M)); ti <- (n_obs + 1):M
        obs <- truth[seq_len(n_obs)]
        cand <- list()
        for (mode in phase_amp_modes) {
          cand[[paste0("hier_", sfx[[mode]])]] <- predict_partial_curve(view, obs, phase_amp = mode, quiet = TRUE)
          if (!is.null(go)) cand[[paste0("geo_only_", sfx[[mode]])]] <- predict_partial_curve(go, obs, phase_amp = mode, quiet = TRUE)
        }
        curves <- lapply(cand, function(p) p$forecast_original)
        curves$hist_mean <- hist_mean
        curves$persistence <- c(obs, rep(obs[n_obs], M - n_obs))
        for (cfg in names(curves)) {
          fc <- curves[[cfg]]
          rows[[length(rows) + 1]] <- data.frame(
            scheme = scheme, geo = g, heldout = f$heldout, fraction = fr, config = cfg,
            n_train_geo = ncol(hm$data$original[[g]]),
            rmse_full = rmse(fc, truth), mae_full = mae(fc, truth),
            rmse_tail = rmse(fc[ti], truth[ti]), mae_tail = mae(fc[ti], truth[ti]),
            # relative tail RMSE (scale-free, for pooling across geographies)
            rel_rmse_tail = rmse(fc[ti], truth[ti]) / max(truth))
        }
        preds[[paste(g, f$heldout, fr, sep = "@")]] <- list(geo = g, heldout = f$heldout, fraction = fr, n_obs = n_obs,
                                                            truth = truth, forecasts = curves)
      }
    }
    list(rows = rows, preds = preds,
         info = list(Q = hm$scaling$Q, tuning = hm$tuning[c("lambda_amp", "lambda_phase", "lambda_joint")],
                     geo_share_amp = with(hm$priors$amp, tau2 / (tau2 + sigma2_season + sigma2_within)),
                     geo_share_phase = with(hm$priors$phase, tau2 / (tau2 + sigma2_season + sigma2_within))))
  }

  if (cores > 1) {
    cl <- parallel::makeCluster(min(cores, length(folds)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    r_files <- normalizePath(list.files("R", pattern = "\\.R$", full.names = TRUE))
    parallel::clusterCall(cl, function(files) { for (ff in files) source(ff); NULL }, r_files)
    if (verbose) message(sprintf("[hier %s] running %d folds on %d workers", scheme, length(folds), length(cl)))
    res <- parallel::parLapplyLB(cl, folds, run_fold)
  } else {
    res <- lapply(folds, function(f) {
      if (verbose) message(sprintf("[hier %s] held-out %s", scheme, f$heldout))
      run_fold(f)
    })
  }
  metrics <- do.call(rbind, do.call(c, unname(lapply(res, `[[`, "rows"))))
  preds <- do.call(c, unname(lapply(res, `[[`, "preds")))
  summary <- stats::aggregate(cbind(rmse_full, mae_full, rmse_tail, mae_tail, rel_rmse_tail) ~ geo + config + fraction,
                              data = metrics, FUN = mean)
  hm_ref <- summary[summary$config == "hist_mean", c("geo", "fraction", "rmse_tail")]
  key <- paste(summary$geo, summary$fraction)
  summary$skill_vs_hist_mean <- 1 - summary$rmse_tail / hm_ref$rmse_tail[match(key, paste(hm_ref$geo, hm_ref$fraction))]
  summary <- summary[order(summary$geo, summary$fraction, summary$rmse_tail), ]
  list(scheme = scheme, metrics = metrics, summary = summary, predictions = preds,
       folds = stats::setNames(lapply(res, `[[`, "info"), names(folds)))
}

#' Pooled validation summary over a group of geographies.
#'
#' Pooled summary over a set of geographies using the scale-free relative tail
#' RMSE (tail RMSE / season peak), so large and small geographies count equally.
#'
#' @param val    result of validate_hierarchical() (uses val$metrics).
#' @param geos   character vector: geographies to pool.
#' @param label  character scalar: group name written to the `group` column.
#' @return data.frame, one row per config x fraction, sorted by fraction then rel_rmse_tail, columns:
#'   group (label), config, fraction, rel_rmse_tail (mean), rmse_tail (mean, original scale; mixes
#'   geographies of different size), rel_skill_vs_hist_mean (1 - rel_rmse_tail / hist_mean's).
summarise_hier_group <- function(val, geos, label) {
  m <- val$metrics[val$metrics$geo %in% geos, ]
  s <- stats::aggregate(cbind(rel_rmse_tail, rmse_tail) ~ config + fraction, data = m, FUN = mean)
  hm <- s[s$config == "hist_mean", c("fraction", "rel_rmse_tail")]
  s$rel_skill_vs_hist_mean <- 1 - s$rel_rmse_tail / hm$rel_rmse_tail[match(s$fraction, hm$fraction)]
  s$group <- label
  s[order(s$fraction, s$rel_rmse_tail), c("group", "config", "fraction", "rel_rmse_tail", "rmse_tail", "rel_skill_vs_hist_mean")]
}

#' Paired comparison of two validation configurations.
#'
#' Paired comparison of two configurations on relative tail RMSE, over
#' (geography, held-out season, fraction) for the given geographies, with a Wilcoxon signed-rank
#' test on the paired differences.
#'
#' @param val    result of validate_hierarchical() (uses val$metrics and val$scheme).
#' @param a      character scalar: first config name (e.g. "hier_sep").
#' @param b      character scalar: second config name (e.g. "geo_only_sep").
#' @param geos   character vector: geographies included.
#' @param label  character scalar: group label; default the geographies joined by ",".
#' @return NULL if there are no matched pairs; otherwise a one-row data.frame with columns:
#'   scheme, group (label), config_a, config_b, n_pairs, mean_rel_diff (mean of a - b relative tail
#'   RMSE; negative = a better), frac_a_better (share of pairs with a strictly better), wilcoxon_p
#'   (NA if fewer than 6 pairs or all differences zero).
compare_hier <- function(val, a, b, geos, label = paste(geos, collapse = ",")) {
  m <- val$metrics[val$metrics$geo %in% geos, ]
  x <- merge(m[m$config == a, c("geo", "heldout", "fraction", "rel_rmse_tail")],
             m[m$config == b, c("geo", "heldout", "fraction", "rel_rmse_tail")],
             by = c("geo", "heldout", "fraction"), suffixes = c("_a", "_b"))
  if (!nrow(x)) return(NULL)
  d <- x$rel_rmse_tail_a - x$rel_rmse_tail_b
  p <- if (nrow(x) >= 6 && any(d != 0)) suppressWarnings(stats::wilcox.test(d)$p.value) else NA
  data.frame(scheme = val$scheme, group = label, config_a = a, config_b = b, n_pairs = nrow(x),
             mean_rel_diff = mean(d), frac_a_better = mean(d < 0), wilcoxon_p = p)
}
