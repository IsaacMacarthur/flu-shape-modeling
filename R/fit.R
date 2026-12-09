# Model fitting: fit_curve_model() and its components.

# ---------------------------------------------------------------------------
# Cross-source transfer: ridge regression of NHSN scores on ILI+ scores using
# overlapping seasons only.  NHSN and ILI+ have separate bases, so their scores
# are never treated as interchangeable; the regression learns the mapping.
# For each NHSN component the ridge model is compared with an intercept-only
# model by leave-one-season-out CV within the overlap; the transfer is used for
# that component only if it reduces LOO MSE by at least 5%.  The LOO MSE of the
# chosen model becomes the prior variance at prediction time.
# The number of ILI+ predictors is capped at n_overlap - 2.

#' Fit a ridge regression on standardised predictors.
#'
#' Columns of X are centred and scaled by their SD (zero/non-finite SDs replaced by 1); y is
#' centred only.  The intercept (mean of y) is not penalised.  Closed-form solution
#' b = (Z'Z + lam I)^{-1} Z'(y - mean(y)).
#'
#' @param X    numeric matrix (rows = observations, here overlap seasons; columns = predictors,
#'             here ILI+ scores).
#' @param y    numeric vector (length = nrow(X)): response (one NHSN score component).
#' @param lam  non-negative numeric scalar: ridge penalty on the standardised coefficients.
#' @return A list with elements:
#'     - `xm`      numeric vector (length = ncol(X)): column means of X.
#'     - `xs`      numeric vector (length = ncol(X)): column SDs of X (degenerate ones set to 1).
#'     - `ym`      numeric scalar: mean of y (the intercept).
#'     - `b`       numeric vector (length = ncol(X)): coefficients on the standardised scale.
#'     - `lambda`  numeric scalar: the penalty `lam` used.
ridge_fit <- function(X, y, lam) {
  xm <- colMeans(X)
  xs <- apply(X, 2, stats::sd)
  xs[!is.finite(xs) | xs == 0] <- 1
  Z <- sweep(sweep(X, 2, xm), 2, xs, `/`)
  ym <- mean(y)
  b <- solve(crossprod(Z) + lam * diag(ncol(Z)), crossprod(Z, y - ym))
  list(xm = xm, xs = xs, ym = ym, b = drop(b), lambda = lam)
}

#' Predict one response value from a ridge_fit() object.
#'
#' Standardises x with the training means/SDs stored in `fit` and returns ym + sum(z * b).
#'
#' @param fit  list returned by ridge_fit() (uses `xm`, `xs`, `ym`, `b`).
#' @param x    numeric vector (length = number of predictors in `fit`): one predictor row.
#' @return Numeric scalar: the predicted response.
ridge_predict <- function(fit, x) {
  fit$ym + sum(((x - fit$xm) / fit$xs) * fit$b)
}

#' Fit the ILI+ -> NHSN score transfer regressions, one per NHSN component, with a LOO gate.
#'
#' For each column of Y, the ridge penalty is chosen by leave-one-season-out (LOO) MSE over
#' `ridge_grid`, and the ridge model is used only if its LOO MSE is below
#' (1 - min_gain) * LOO MSE of the intercept-only model.  X is truncated to its first
#' max(1, n - 2) columns (n = number of overlap seasons).
#'
#' @param Y           numeric matrix (rows = overlap seasons, columns = NHSN score components):
#'                    response scores (amplitude or phase).
#' @param X           numeric matrix (rows = the same overlap seasons in the same order,
#'                    columns = ILI+ score components): predictor scores.
#' @param ridge_grid  numeric vector of candidate ridge penalties (default 10^seq(-2, 3, by = 0.5)).
#' @param min_gain    numeric scalar in [0, 1): minimum relative LOO-MSE reduction over the
#'                    intercept-only model required to use the transfer (default 0.05 = 5%).
#' @return A list with elements:
#'     - `components`    list (length = ncol(Y)), one list per NHSN component with elements:
#'         - `fit`        ridge_fit() object refitted on all n seasons with the chosen lambda.
#'         - `lambda`     numeric scalar: chosen ridge penalty.
#'         - `loo_null`   numeric scalar: LOO MSE of the intercept-only model.
#'         - `loo_model`  numeric scalar: LOO MSE of the ridge model at the chosen lambda.
#'         - `use`        logical scalar: TRUE if the transfer passed the LOO gate.
#'     - `n`             integer scalar: number of overlap seasons (nrow(Y)).
#'     - `n_predictors`  integer scalar: number of ILI+ score columns actually used.
#'     - `use`           logical vector (length = ncol(Y)): per-component `use` flags.
#'     - `table`         data.frame (one row per component) with columns `component`,
#'                       `loo_mse_null`, `loo_mse_transfer`, `ridge_lambda`, `used`.
fit_transfer <- function(Y, X, ridge_grid = 10^seq(-2, 3, by = 0.5), min_gain = 0.05) {
  n <- nrow(Y)
  X <- X[, seq_len(min(ncol(X), max(1, n - 2))), drop = FALSE]
  comps <- lapply(seq_len(ncol(Y)), function(k) {
    y <- Y[, k]
    loo_null <- mean(vapply(seq_len(n), function(i) (y[i] - mean(y[-i]))^2, numeric(1)))
    loo <- vapply(ridge_grid, function(lam) {
      mean(vapply(seq_len(n), function(i) {
        f <- ridge_fit(X[-i, , drop = FALSE], y[-i], lam)
        (y[i] - ridge_predict(f, X[i, ]))^2
      }, numeric(1)))
    }, numeric(1))
    best <- which.min(loo)
    list(fit = ridge_fit(X, y, ridge_grid[best]), lambda = ridge_grid[best],
         loo_null = loo_null, loo_model = loo[best],
         use = loo[best] < (1 - min_gain) * loo_null)
  })
  list(components = comps, n = n, n_predictors = ncol(X),
       use = vapply(comps, function(cc) cc$use, logical(1)),
       table = data.frame(component = seq_along(comps),
                          loo_mse_null = vapply(comps, function(cc) cc$loo_null, numeric(1)),
                          loo_mse_transfer = vapply(comps, function(cc) cc$loo_model, numeric(1)),
                          ridge_lambda = vapply(comps, function(cc) cc$lambda, numeric(1)),
                          used = vapply(comps, function(cc) cc$use, logical(1))))
}

#' Prior (mean, variance) for NHSN scores given estimated ILI+ scores.
#'
#' Components whose transfer passed the LOO gate get mean = ridge prediction and
#' variance = min(eigenvalue, LOO MSE of the transfer); other components keep the
#' historical prior (mean 0, variance = eigenvalue).
#'
#' @param tr     list returned by fit_transfer() (model$transfer$amp or model$transfer$phase).
#' @param x      numeric vector: current-season ILI+ scores (amplitude or phase, matching `tr`);
#'               only the first tr$n_predictors entries are used.
#' @param eigen  numeric vector (length = number of NHSN components K): historical NHSN
#'               eigenvalues (score variances) of the matching representation.
#' @return A list with elements:
#'     - `mean`  numeric vector (length K): prior mean of the NHSN scores.
#'     - `var`   numeric vector (length K): prior variance of the NHSN scores.
transfer_prior <- function(tr, x, eigen) {
  x <- x[seq_len(tr$n_predictors)]
  m <- rep(0, length(eigen)); v <- eigen
  for (k in seq_along(eigen)) {
    cc <- tr$components[[k]]
    if (cc$use) {
      m[k] <- ridge_predict(cc$fit, x)
      v[k] <- min(eigen[k], cc$loo_model)
    }
  }
  list(mean = m, var = v)
}

# ---------------------------------------------------------------------------
#' Tune (lambda_phase, lambda_amp) by retrospective validation inside the training seasons.
#'
#' For each training season i: the amplitude and phase models are refitted without season i,
#' its curve is truncated at each fraction, and the tail is predicted for every
#' (lambda_phase, lambda_amp) on the grid.  The pair with the lowest mean tail RMSE
#' (normalised scale) is selected.  Registration is held fixed inside this inner loop
#' (season i still contributed to the template) to keep cost low; the outer validation in
#' validate.R refits everything, including registration, per fold.  NHSN-only predictions
#' are used (historical priors, no ILI+).  With fewer than 4 seasons nothing is tuned.
#'
#' @param curves         numeric matrix (rows = weekly grid points M, columns = training seasons):
#'                       NHSN curves on the normalised (Q_H-scaled, possibly smoothed) scale;
#'                       used as the truth and to form prefixes.
#' @param aligned        numeric matrix (M x seasons, same column order): registered curves.
#' @param warps          numeric matrix (M x seasons, same column order): warps on [0, 1].
#' @param t01            numeric vector (length M): unit-time grid on [0, 1].
#' @param n_amp          integer: maximum number of amplitude components.
#' @param n_phase        integer: maximum number of phase components.
#' @param var_threshold  numeric in (0, 1] or NULL: optional variance-explained cap on K.
#' @param grid           numeric vector of candidate penalties used for both lambdas
#'                       (default c(0.1, 0.3, 1, 3, 10)).
#' @param fractions      numeric vector of observed fractions of the season used as
#'                       prefixes (default c(0.25, 0.5, 0.75)); n_obs = max(2, floor(fr * M)).
#' @return A list with elements:
#'     - `lambda_amp`    numeric scalar: selected amplitude penalty (1 if not tuned).
#'     - `lambda_phase`  numeric scalar: selected phase penalty (1 if not tuned).
#'     - `tuned`         logical scalar: TRUE if tuning was performed (n >= 4).
#'     - `error_grid`    (tuned only) numeric matrix (length(grid) x length(grid)), dimnames
#'                       lambda_phase (rows) x lambda_amp (columns): mean tail RMSE.
#'     - `n_inner`       (tuned only) integer scalar: number of inner folds (= training seasons).
#'     - `note`          character scalar: human-readable description of what was done.
tune_penalties <- function(curves, aligned, warps, t01, n_amp, n_phase, var_threshold,
                           grid = c(0.1, 0.3, 1, 3, 10), fractions = c(0.25, 0.5, 0.75)) {
  n <- ncol(curves)
  M <- length(t01)
  if (n < 4) {
    return(list(lambda_amp = 1, lambda_phase = 1, tuned = FALSE,
                note = sprintf("Only %d NHSN training seasons (< 4): penalties not tuned; using lambda = 1 (conditional expectation).", n)))
  }
  err <- array(0, c(length(grid), length(grid)), dimnames = list(lambda_phase = grid, lambda_amp = grid))
  count <- 0
  for (i in seq_len(n)) {
    amp <- fit_amp_model(aligned[, -i, drop = FALSE], n_amp, var_threshold)
    ph <- fit_phase_model(warps[, -i, drop = FALSE], t01, n_phase, var_threshold)
    truth <- curves[, i]
    for (fr in fractions) {
      n_obs <- max(2, floor(fr * M))
      tail_idx <- (n_obs + 1):M
      s <- t01[seq_len(n_obs)]
      y <- truth[seq_len(n_obs)]
      for (a in seq_along(grid)) {
        pe <- estimate_phase(y, s, amp, ph, t01, lambda = grid[a])
        for (b in seq_along(grid)) {
          ae <- estimate_amp(y, s, pe$gam, amp, t01, lambda = grid[b])
          rc <- reconstruct_curve(amp, ae$scores, pe$gam, t01)
          err[a, b] <- err[a, b] + rmse(rc$normalized[tail_idx], truth[tail_idx])
        }
      }
      count <- count + 1
    }
  }
  err <- err / count
  best <- arrayInd(which.min(err), dim(err))
  list(lambda_phase = grid[best[1]], lambda_amp = grid[best[2]], tuned = TRUE,
       error_grid = err, n_inner = n,
       note = sprintf("Penalties tuned by inner leave-one-season-out over %d NHSN training seasons.", n))
}

# ---------------------------------------------------------------------------

#' Fit the functional curve model.
#'
#' Validates and scales each source by its training quantile, registers all curves elastically
#' (fdasrvf) to a shared template, fits per-source amplitude FPCA (f-space) and phase PCA (CLR of
#' warps), learns ILI+ -> NHSN score transfers on overlap seasons, tunes penalties by inner
#' leave-one-season-out, and optionally fits the joint phase-amplitude prior (R/joint.R).
#'
#' @param nhsn_curves      numeric matrix, rows = weekly grid points (M), columns = seasons:
#'                         historical NHSN admissions on the original scale (NA allowed; see
#'                         validate_curves() for the missing-data policy).  >= 3 complete seasons.
#' @param ili_plus_curves  optional numeric matrix with the same number of rows (M x ILI+ seasons):
#'                         historical ILI+ on its original scale.  NULL (default) = NHSN only.
#' @param nhsn_seasons     character vector of NHSN season labels (default NULL: column names, or
#'                         "NHSN_1", ... if there are none).
#' @param ili_plus_seasons character vector of ILI+ season labels (default NULL: column names, or
#'                         "ILI+_1", ...).  Overlap with NHSN is determined by matching labels.
#' @param time             optional strictly increasing numeric time grid, one value per row
#'                         (default seq(0, 1, length.out = nrow)); mapped to unit time t01.
#' @param n_amp_components   integer, max amplitude FPCA components (default 3; capped at
#'                           n - 1 and the rank).
#' @param n_phase_components integer, max phase PCA components (default 3; capped likewise).
#' @param var_threshold    optional variance-explained threshold in (0, 1] (further caps K;
#'                         default NULL = no cap).
#' @param smoothing        logical, default FALSE.  If TRUE, scaled curves are smoothed with
#'                         fdasrvf::smooth.data(sparam) (and floored at 0) before registration/FPCA.
#' @param sparam           integer number of smoothing passes for fdasrvf::smooth.data (default 5);
#'                         used only when smoothing = TRUE.
#' @param reg_lambda       fdasrvf elastic-registration roughness penalty (default 0.05).  With
#'                         lambda = 0 the warps chase noise in the flat
#'                         off-season; 0.05 (on Q95-scaled curves) gave warps
#'                         whose PC1 tracked true timing in simulation (r ~ 0.98)
#'                         without over-stiffening (see README).
#' @param quantile_prob    numeric in (0, 1), default 0.95: probability of the pooled training
#'                         quantile used as each source's scaling constant (Q_H, Q_L).
#' @param max_gap          integer, default 2: interior gaps of <= max_gap missing weeks are
#'                         linearly interpolated; longer gaps (or leading/trailing NA) drop the season.
#' @param min_overlap_template  integer, default 3: min overlapping NHSN/ILI+ seasons for the
#'                         shared template; below this an NHSN-only template is used.
#' @param min_overlap_transfer  integer, default 4: min overlapping seasons for the ILI+ -> NHSN
#'                         transfer regressions; below this no transfer is fitted.
#' @param tune             logical, default TRUE: tune penalties by inner retrospective validation
#'                         (tune_penalties(), and tune_joint() if phase_amp = "joint"); FALSE
#'                         uses lambda = 1 (conditional expectation).
#' @param lambda_grid      numeric vector of candidate penalties for tuning
#'                         (default c(0.03, 0.1, 0.3, 1, 3, 10)).
#' @param date_maps        optional list from build_season_matrix(), stored only
#' @param phase_amp        "separate" (default, original model) or "joint": also
#'                         fit the joint phase-amplitude prior of R/joint.R and
#'                         tune its penalty.  A "joint" model can still predict
#'                         with phase_amp = "separate" (everything else is shared).
#' @param verbose          logical, default FALSE.  Currently unused in the function body.
#' @return An object of class "flu_curve_model": a list with elements:
#'   - `time`          numeric vector (length M): the time grid.
#'   - `t01`           numeric vector (length M): the grid mapped to [0, 1].
#'   - `M`             integer: number of grid points.
#'   - `seasons`       list: `nhsn`, `ili` (labels of seasons kept for training; `ili` NULL if no
#'                     ILI+), `overlap` (labels in both sources, character(0) if none),
#'                     `dropped_nhsn`, `dropped_ili` (labels excluded by validate_curves()).
#'   - `scaling`       list: `Q_H`, `Q_L` (numeric scalars; Q_L NULL without ILI+), `prob`
#'                     (= quantile_prob), `method` (character description).
#'   - `data`          list of matrices (M x seasons): `nhsn_original`, `ili_original` (validated,
#'                     gaps interpolated, original scale), `nhsn_scaled`, `ili_scaled` (divided by
#'                     Q, smoothed if smoothing = TRUE).  ILI+ entries NULL without ILI+.
#'   - `registration`  list from register_sources(): `template` (numeric, length M),
#'                     `template_source` (character), `lambda` (= reg_lambda), `info` (character
#'                     or NULL), `notes` (character), and `nhsn` / `ili` (ili NULL without ILI+),
#'                     each a list with `warps`, `aligned`, `inverse_warps` (M x seasons matrices)
#'                     and `quality` (data.frame: season, dist_before, dist_after).
#'   - `nhsn`          list with `amp` (fit_amp_model(): mu, basis [M x K], eigen, scores
#'                     [seasons x K], K, var_explained (cumulative), n, a_range, sigma2, noise_var,
#'                     resid_var, sigma2_phase [length M]) and `phase` (fit_phase_model(): mean
#'                     and basis on the M - 1 grid intervals (CLR scale), eigen, scores, K,
#'                     var_explained, n, eps, mean_warp [length M], diagnostics list).
#'   - `ili`           same structure as `nhsn` for ILI+, or NULL without ILI+.
#'   - `transfer`      NULL, or list: `amp`, `phase` (fit_transfer() objects) and `overlap`
#'                     (character labels used).  NULL if no ILI+ or overlap < min_overlap_transfer.
#'   - `tuning`        list from tune_penalties() (lambda_amp, lambda_phase, tuned, note, and when
#'                     tuned error_grid, n_inner), or list(lambda_amp = 1, lambda_phase = 1,
#'                     tuned = FALSE, note) when tune = FALSE.
#'   - `joint`         NULL for phase_amp = "separate"; otherwise list: `prior` (fit_joint_prior():
#'                     R, R_raw, alpha, Kp, Ka, idx_c, idx_xi) and `tuning` (tune_joint(): lambda,
#'                     tuned, note, error_grid when tuned).
#'   - `historical_mean_nhsn`  numeric vector (length M): pointwise mean of the validated NHSN
#'                     training curves, original scale.
#'   - `settings`      list: n_amp_components, n_phase_components, var_threshold, smoothing,
#'                     sparam, reg_lambda, max_gap, phase_amp, min_overlap_template,
#'                     min_overlap_transfer (as supplied / resolved).
#'   - `sample_sizes`  data.frame with columns `component` (character) and `n_seasons` (integer):
#'                     seasons used by each model stage (0 if a stage was not fitted).
#'   - `date_maps`     the `date_maps` argument, stored unchanged (or NULL).
#'   - `notes`         character vector: validation, registration, transfer and tuning notes.
#'   Side effects: issues warnings for validation notes (inside validate_curves()) and for
#'   registration/transfer notes.
fit_curve_model <- function(nhsn_curves,
                            ili_plus_curves = NULL,
                            nhsn_seasons = NULL,
                            ili_plus_seasons = NULL,
                            time = NULL,
                            n_amp_components = 3,
                            n_phase_components = 3,
                            var_threshold = NULL,
                            smoothing = FALSE,
                            sparam = 5,
                            reg_lambda = 0.05,
                            quantile_prob = 0.95,
                            max_gap = 2,
                            min_overlap_template = 3,
                            min_overlap_transfer = 4,
                            tune = TRUE,
                            lambda_grid = c(0.03, 0.1, 0.3, 1, 3, 10),
                            date_maps = NULL,
                            phase_amp = c("separate", "joint"),
                            verbose = FALSE) {
  phase_amp <- match.arg(phase_amp)
  notes <- character(0)
  M <- nrow(nhsn_curves)
  time <- time %||% seq(0, 1, length.out = M)
  if (length(time) != M || any(diff(time) <= 0)) stop("`time` must be increasing with one value per row.")
  t01 <- to_unit_time(time, time)

  # 1. Validate.
  vH <- validate_curves(nhsn_curves, nhsn_seasons, "NHSN", max_gap, n_grid = M)
  if (length(vH$seasons) < 3) stop("At least 3 complete NHSN seasons are required; got ", length(vH$seasons), ".")
  vL <- if (!is.null(ili_plus_curves)) validate_curves(ili_plus_curves, ili_plus_seasons, "ILI+", max_gap, n_grid = M)
  notes <- c(notes, vH$notes, vL$notes)

  # 2. Source-specific scaling (training data only).
  Q_H <- compute_scale(vH$curves, quantile_prob, "NHSN")
  Q_L <- if (!is.null(vL)) compute_scale(vL$curves, quantile_prob, "ILI+")
  H <- vH$curves / Q_H
  L <- if (!is.null(vL)) vL$curves / Q_L
  if (smoothing) {
    H <- pmax(fdasrvf::smooth.data(H, sparam), 0)
    if (!is.null(L)) L <- pmax(fdasrvf::smooth.data(L, sparam), 0)
    dimnames(H) <- list(NULL, vH$seasons)
    if (!is.null(L)) dimnames(L) <- list(NULL, vL$seasons)
  }
  overlap <- if (!is.null(L)) intersect(vH$seasons, vL$seasons) else character(0)

  # 3. Registration.
  reg <- register_sources(H, L, overlap, t01, reg_lambda, min_overlap_template)
  notes <- c(notes, reg$notes)
  info <- reg$info

  # 4. Amplitude and phase representations, per source.
  nhsn <- list(amp = fit_amp_model(reg$nhsn$aligned, n_amp_components, var_threshold),
               phase = fit_phase_model(reg$nhsn$warps, t01, n_phase_components, var_threshold))
  ili <- if (!is.null(L)) list(amp = fit_amp_model(reg$ili$aligned, n_amp_components, var_threshold),
                               phase = fit_phase_model(reg$ili$warps, t01, n_phase_components, var_threshold))

  # 5. Cross-source transfer, overlap seasons only.
  transfer <- NULL
  if (!is.null(L)) {
    if (length(overlap) >= min_overlap_transfer) {
      transfer <- list(
        amp = fit_transfer(nhsn$amp$scores[overlap, , drop = FALSE], ili$amp$scores[overlap, , drop = FALSE]),
        phase = fit_transfer(nhsn$phase$scores[overlap, , drop = FALSE], ili$phase$scores[overlap, , drop = FALSE]),
        overlap = overlap)
      if (!any(transfer$amp$use) && !any(transfer$phase$use)) {
        notes <- c(notes, "ILI+ -> NHSN transfer did not beat the intercept-only model in LOO-CV for any component; current-season ILI+ will not change forecasts.")
      }
    } else {
      notes <- c(notes, sprintf(paste0("Only %d overlapping seasons (< %d): ILI+ -> NHSN transfer is not identifiable ",
                                       "(regression would have more parameters than reliable LOO folds). ",
                                       "Predictions use NHSN only; ILI+ history is used only for registration."),
                                length(overlap), min_overlap_transfer))
    }
  }

  # 6. Penalty tuning (NHSN training seasons only).
  tuning <- if (tune) {
    tune_penalties(H, reg$nhsn$aligned, reg$nhsn$warps, t01, n_amp_components, n_phase_components,
                   var_threshold, grid = lambda_grid)
  } else list(lambda_amp = 1, lambda_phase = 1, tuned = FALSE, note = "Tuning disabled; lambda = 1.")
  # 7. Optional joint phase-amplitude prior (R/joint.R).
  joint <- NULL
  if (phase_amp == "joint") {
    joint <- list(prior = fit_joint_prior(nhsn$amp, nhsn$phase),
                  tuning = if (tune) tune_joint(H, reg$nhsn$aligned, reg$nhsn$warps, t01, n_amp_components,
                                                n_phase_components, var_threshold, grid = lambda_grid)
                           else list(lambda = 1, tuned = FALSE, note = "Joint tuning disabled; lambda = 1."))
    notes <- c(notes, joint$tuning$note)
  }

  for (w in setdiff(notes, c(vH$notes, vL$notes, joint$tuning$note))) warning(w, call. = FALSE)
  notes <- c(notes, tuning$note, info)

  model <- list(
    time = time, t01 = t01, M = M,
    seasons = list(nhsn = vH$seasons, ili = vL$seasons, overlap = overlap,
                   dropped_nhsn = vH$dropped, dropped_ili = vL$dropped),
    scaling = list(Q_H = Q_H, Q_L = Q_L, prob = quantile_prob, method = "divide by source-specific training quantile"),
    data = list(nhsn_original = vH$curves, ili_original = vL$curves, nhsn_scaled = H, ili_scaled = L),
    registration = reg,
    nhsn = nhsn, ili = ili, transfer = transfer, tuning = tuning, joint = joint,
    historical_mean_nhsn = rowMeans(vH$curves),
    settings = list(n_amp_components = n_amp_components, n_phase_components = n_phase_components,
                    var_threshold = var_threshold, smoothing = smoothing, sparam = sparam,
                    reg_lambda = reg_lambda, max_gap = max_gap, phase_amp = phase_amp,
                    min_overlap_template = min_overlap_template, min_overlap_transfer = min_overlap_transfer),
    sample_sizes = data.frame(
      component = c("NHSN scaling / registration / amplitude FPCA / phase PCA",
                    "ILI+ scaling / registration / amplitude FPCA / phase PCA",
                    "Shared template (overlap seasons)",
                    "ILI+ -> NHSN transfer regressions",
                    "Penalty tuning (inner LOSO)"),
      n_seasons = c(length(vH$seasons), length(vL$seasons) %||% 0L,
                    if (length(overlap) >= min_overlap_template) length(overlap) else 0L,
                    if (!is.null(transfer)) length(overlap) else 0L,
                    if (isTRUE(tuning$tuned)) length(vH$seasons) else 0L)),
    date_maps = date_maps,
    notes = notes)
  class(model) <- "flu_curve_model"
  model
}

#' Print a summary of a fitted flu_curve_model.
#'
#' S3 print method: grid size, season counts, scaling constants, template source, component
#' counts with variance explained, penalties, joint-prior summary, transfer use, and notes.
#'
#' @param x    a "flu_curve_model" object from fit_curve_model().
#' @param ...  ignored (S3 method compatibility).
#' @return Prints the summary to the console with cat(); returns `x` invisibly.
print.flu_curve_model <- function(x, ...) {
  cat("Functional NHSN curve model\n")
  cat(sprintf("  grid points: %d | NHSN seasons: %d | ILI+ seasons: %d | overlap: %d\n",
              x$M, length(x$seasons$nhsn), length(x$seasons$ili), length(x$seasons$overlap)))
  cat(sprintf("  Q_H = %.4g%s\n", x$scaling$Q_H, if (!is.null(x$scaling$Q_L)) sprintf(" | Q_L = %.4g", x$scaling$Q_L) else ""))
  cat("  template:", x$registration$template_source, "\n")
  cat(sprintf("  NHSN amplitude K = %d (%.1f%% var) | NHSN phase K = %d (%.1f%% var)\n",
              x$nhsn$amp$K, 100 * tail(x$nhsn$amp$var_explained, 1),
              x$nhsn$phase$K, 100 * tail(x$nhsn$phase$var_explained, 1)))
  cat(sprintf("  lambda_amp = %g | lambda_phase = %g (%s)\n", x$tuning$lambda_amp, x$tuning$lambda_phase,
              if (isTRUE(x$tuning$tuned)) "tuned" else "default"))
  if (!is.null(x$joint)) {
    cat(sprintf("  joint phase-amplitude prior: shrinkage alpha = %.2f | lambda_joint = %g (%s)\n",
                x$joint$prior$alpha, x$joint$tuning$lambda, if (isTRUE(x$joint$tuning$tuned)) "tuned" else "default"))
  }
  if (!is.null(x$transfer)) {
    cat("  ILI+ transfer used for amplitude comps:", paste(which(x$transfer$amp$use), collapse = ",") %||% "",
        "| phase comps:", paste(which(x$transfer$phase$use), collapse = ","), "\n")
  }
  if (length(x$notes)) cat("  notes:\n", paste0("   - ", x$notes, "\n"), sep = "")
  invisible(x)
}
