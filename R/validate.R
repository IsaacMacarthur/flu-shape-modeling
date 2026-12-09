# Retrospective validation with all preprocessing refitted inside each fold.
#
# scheme = "loso":    hold out each NHSN season; train on all other NHSN
#                     seasons and all ILI+ seasons except the held-out one.
# scheme = "rolling": hold out each NHSN season with at least `min_train`
#                     earlier NHSN seasons; train only on seasons (both
#                     sources) strictly earlier than it (chronological order of
#                     the sorted season labels).
# In every fold Q_H, Q_L, the template, registration, FPCA bases, phase PCA,
# transfer regressions and penalties are re-estimated from that fold's
# training seasons.  The held-out season enters only as a prefix
# truth[1:n_obs] (plus, for "nhsn_ili_current", its ILI+ prefix of the same
# length); its remaining values are used solely to score the forecast.
#
# Configurations compared:
#   nhsn_only          model fitted without ILI+
#   nhsn_ili_history   model fitted with ILI+ history (shared template,
#                      transfer learned), no current-season ILI+ supplied
#   nhsn_ili_current   same model, current-season ILI+ prefix supplied
#   hist_mean          pointwise mean of training NHSN curves (original scale)
#   persistence        last observed value carried forward

#' Build the training/held-out season splits for retrospective validation.
#'
#' One candidate fold per NHSN season; chronology for "rolling" is the sort() order of the
#' union of season labels.  Folds with fewer than `min_train` NHSN training seasons are skipped.
#'
#' @param nhsn_seasons  character vector of NHSN season labels.
#' @param ili_seasons   character vector of ILI+ season labels (or NULL).
#' @param scheme        "loso" (all other seasons) or "rolling" (strictly earlier seasons only).
#' @param min_train     integer: minimum number of NHSN training seasons for a fold to be kept.
#' @return A named list (names = held-out season labels), each element a list with:
#'     - `heldout`     character scalar: held-out NHSN season.
#'     - `train_nhsn`  character vector: NHSN training seasons.
#'     - `train_ili`   character vector: ILI+ training seasons (held-out label excluded).
validation_folds <- function(nhsn_seasons, ili_seasons, scheme, min_train) {
  ord <- sort(unique(c(nhsn_seasons, ili_seasons)))
  # rank_of(x): character labels -> integer positions in the sorted label order `ord`.
  rank_of <- function(x) match(x, ord)
  folds <- list()
  for (h in nhsn_seasons) {
    if (scheme == "loso") {
      trH <- setdiff(nhsn_seasons, h); trL <- setdiff(ili_seasons, h)
    } else {
      trH <- nhsn_seasons[rank_of(nhsn_seasons) < rank_of(h)]
      trL <- ili_seasons[rank_of(ili_seasons) < rank_of(h)]
    }
    if (length(trH) >= min_train) folds[[h]] <- list(heldout = h, train_nhsn = trH, train_ili = trL)
  }
  folds
}

#' Retrospective validation of the curve model with full per-fold refitting.
#'
#' For each fold (see validation_folds()) fits an NHSN-only model and, if ILI+ is available, an
#' NHSN + ILI+ model on the training seasons; truncates the held-out season at each fraction and
#' scores forecasts of all configurations (see file header) on the original NHSN scale.
#'
#' @param nhsn_curves      numeric matrix, rows = weekly grid points (M), columns = NHSN seasons
#'                         (original scale).
#' @param nhsn_seasons     character labels of the NHSN columns (default colnames(nhsn_curves));
#'                         assigned as column names.
#' @param ili_plus_curves  optional numeric matrix (M x ILI+ seasons), original scale; NULL = none.
#' @param ili_plus_seasons character labels of the ILI+ columns (default colnames(ili_plus_curves)).
#' @param fractions        numeric vector of observed season fractions (default c(0.25, 0.5, 0.75));
#'                         n_obs = max(2, floor(fraction * M)) grid points are revealed.
#' @param scheme           "loso" (default) or "rolling"; see the file header.
#' @param min_train        integer, default 3: minimum NHSN training seasons per fold.
#' @param fit_args         list of extra arguments passed to fit_curve_model() in every fold
#'                         (default list()); `phase_amp` is overwritten with "joint" if
#'                         "joint" %in% phase_amp_modes.
#' @param phase_amp_modes  "separate" (default, original configurations) and/or
#'                         "joint".  With "joint", each fold's models are fitted with
#'                         fit_curve_model(phase_amp = "joint") -- the separate components are
#'                         identical -- and every model configuration is also predicted jointly,
#'                         reported with the suffix "_joint" (e.g. nhsn_only_joint).
#' @param cores            integer, default 1: number of PSOCK workers; > 1 runs folds in parallel
#'                         (each worker sources every R/*.R file relative to the working directory).
#' @param verbose          logical, default TRUE: print per-fold progress messages.
#' @return A list with elements:
#'   - `scheme`       character: the scheme used.
#'   - `metrics`      data.frame, one row per fold x fraction x configuration, columns:
#'                    `scheme`, `heldout` (season label), `fraction`, `config` (nhsn_only,
#'                    nhsn_ili_history, nhsn_ili_current, their "_joint" variants, hist_mean,
#'                    persistence), `rmse_full`, `mae_full` (whole season), `rmse_tail`,
#'                    `mae_tail` (unobserved grid points only), `ili_used` (logical: ILI+ informed
#'                    the phase or amplitude prior; NA for the baselines).
#'   - `summary`      data.frame, one row per config x fraction (sorted by fraction, then
#'                    rmse_tail), columns: `config`, `fraction`, mean `rmse_full`, `mae_full`,
#'                    `rmse_tail`, `mae_tail`, `skill_vs_hist_mean` and `skill_vs_persistence`
#'                    (1 - rmse_tail / baseline rmse_tail at the same fraction).
#'   - `predictions`  named list (names "<heldout>@<fraction>"), each a list with: `heldout`,
#'                    `fraction`, `n_obs`, `truth` (held-out NHSN curve, length M), `ili_truth`
#'                    (held-out ILI+ curve or NULL), `forecasts` (named list of
#'                    "flu_curve_forecast" objects per model configuration), `baselines` (list:
#'                    `hist_mean`, `persistence` numeric vectors of length M).
#'   - `folds`        named list (names = held-out seasons), each a list with: `Q_H`, `Q_L`,
#'                    `lambda_amp`, `lambda_phase`, `lambda_joint`, `joint_alpha` (from the
#'                    NHSN-only model; joint entries NULL in separate mode), `transfer_amp`,
#'                    `transfer_phase` (logical use flags of the NHSN + ILI+ model, or NULL),
#'                    `model_nhsn`, `model_joint` (the fitted "flu_curve_model" objects; note
#'                    `model_joint` is the NHSN + ILI+ model, NULL without ILI+ training data).
validate_model <- function(nhsn_curves, nhsn_seasons = colnames(nhsn_curves),
                           ili_plus_curves = NULL, ili_plus_seasons = colnames(ili_plus_curves),
                           fractions = c(0.25, 0.5, 0.75),
                           scheme = c("loso", "rolling"), min_train = 3,
                           fit_args = list(), phase_amp_modes = "separate", cores = 1,
                           verbose = TRUE) {
  scheme <- match.arg(scheme)
  phase_amp_modes <- match.arg(phase_amp_modes, c("separate", "joint"), several.ok = TRUE)
  force(fit_args)   # evaluate promises before shipping to parallel workers
  if ("joint" %in% phase_amp_modes) fit_args$phase_amp <- "joint"
  colnames(nhsn_curves) <- nhsn_seasons
  if (!is.null(ili_plus_curves)) colnames(ili_plus_curves) <- ili_plus_seasons
  M <- nrow(nhsn_curves)
  folds <- validation_folds(nhsn_seasons, ili_plus_seasons, scheme, min_train)
  if (!length(folds)) stop("No validation folds with at least ", min_train, " training seasons.")

  # One fold: everything is refitted from that fold's training seasons only.
  # run_fold(f): fold list (heldout, train_nhsn, train_ili) -> list(rows = list of metric
  # data.frames, preds = named list of per-fraction predictions, info = fold summary list).
  run_fold <- function(f) {
    rows <- list(); preds <- list()
    h <- f$heldout
    if (verbose) message(sprintf("[%s] held-out %s: %d NHSN / %d ILI+ training seasons", scheme, h,
                                 length(f$train_nhsn), length(f$train_ili)))
    trainH <- nhsn_curves[, f$train_nhsn, drop = FALSE]
    trainL <- if (!is.null(ili_plus_curves) && length(f$train_ili)) ili_plus_curves[, f$train_ili, drop = FALSE]
    # fit_quiet(...): fit_curve_model() arguments (plus fit_args) -> "flu_curve_model"; warnings muffled.
    fit_quiet <- function(...) withCallingHandlers(do.call(fit_curve_model, c(list(...), fit_args)),
                                                   warning = function(w) invokeRestart("muffleWarning"))
    m_nhsn <- fit_quiet(nhsn_curves = trainH)
    m_joint <- if (!is.null(trainL)) fit_quiet(nhsn_curves = trainH, ili_plus_curves = trainL)
    info <- list(Q_H = m_nhsn$scaling$Q_H, Q_L = m_joint$scaling$Q_L,
                           lambda_amp = m_nhsn$tuning$lambda_amp, lambda_phase = m_nhsn$tuning$lambda_phase,
                           lambda_joint = m_nhsn$joint$tuning$lambda, joint_alpha = m_nhsn$joint$prior$alpha,
                           transfer_amp = if (!is.null(m_joint$transfer)) m_joint$transfer$amp$use,
                           transfer_phase = if (!is.null(m_joint$transfer)) m_joint$transfer$phase$use,
                           model_nhsn = m_nhsn, model_joint = m_joint)
    truth <- nhsn_curves[, h]
    ili_truth <- if (!is.null(ili_plus_curves) && h %in% ili_plus_seasons) ili_plus_curves[, h]
    hist_mean <- rowMeans(trainH)

    for (fr in fractions) {
      n_obs <- max(2, floor(fr * M))
      obs <- truth[seq_len(n_obs)]                    # the only part of the held-out NHSN season revealed
      tail_idx <- (n_obs + 1):M
      cand <- list()
      for (mode in phase_amp_modes) {
        sfx <- if (mode == "joint") "_joint" else ""
        cand[[paste0("nhsn_only", sfx)]] <- predict_partial_curve(m_nhsn, obs, phase_amp = mode, quiet = TRUE)
        if (!is.null(m_joint)) {
          cand[[paste0("nhsn_ili_history", sfx)]] <- predict_partial_curve(m_joint, obs, phase_amp = mode, quiet = TRUE)
          if (!is.null(ili_truth)) {
            cand[[paste0("nhsn_ili_current", sfx)]] <- predict_partial_curve(m_joint, obs, observed_ili_plus = ili_truth[seq_len(n_obs)],
                                                                             phase_amp = mode, quiet = TRUE)
          }
        }
      }
      curves <- lapply(cand, function(p) p$forecast_original)
      curves$hist_mean <- hist_mean
      curves$persistence <- c(obs, rep(obs[n_obs], M - n_obs))
      for (cfg in names(curves)) {
        fc <- curves[[cfg]]
        rows[[length(rows) + 1]] <- data.frame(
          scheme = scheme, heldout = h, fraction = fr, config = cfg,
          rmse_full = rmse(fc, truth), mae_full = mae(fc, truth),
          rmse_tail = rmse(fc[tail_idx], truth[tail_idx]), mae_tail = mae(fc[tail_idx], truth[tail_idx]),
          ili_used = if (cfg %in% names(cand)) cand[[cfg]]$diagnostics$ili$used_phase || cand[[cfg]]$diagnostics$ili$used_amp else NA)
      }
      preds[[paste(h, fr, sep = "@")]] <- list(heldout = h, fraction = fr, n_obs = n_obs, truth = truth,
                                               ili_truth = ili_truth, forecasts = cand, baselines = curves[c("hist_mean", "persistence")])
    }
    list(rows = rows, preds = preds, info = info)
  }

  if (cores > 1) {
    # PSOCK workers (works on Windows): each sources the project's R/ files.
    cl <- parallel::makeCluster(min(cores, length(folds)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    r_files <- normalizePath(list.files("R", pattern = "\\.R$", full.names = TRUE))
    parallel::clusterCall(cl, function(files) { for (ff in files) source(ff); NULL }, r_files)
    if (verbose) message(sprintf("[%s] running %d folds on %d workers", scheme, length(folds), length(cl)))
    res <- parallel::parLapplyLB(cl, folds, run_fold)
  } else {
    res <- lapply(folds, run_fold)
  }
  rows <- do.call(c, unname(lapply(res, `[[`, "rows")))
  preds <- do.call(c, unname(lapply(res, `[[`, "preds")))
  fold_info <- stats::setNames(lapply(res, `[[`, "info"), names(folds))
  metrics <- do.call(rbind, rows)
  summary <- stats::aggregate(cbind(rmse_full, mae_full, rmse_tail, mae_tail) ~ config + fraction, data = metrics, FUN = mean)
  hm <- summary[summary$config == "hist_mean", c("fraction", "rmse_tail")]
  summary$skill_vs_hist_mean <- 1 - summary$rmse_tail / hm$rmse_tail[match(summary$fraction, hm$fraction)]
  pe <- summary[summary$config == "persistence", c("fraction", "rmse_tail")]
  summary$skill_vs_persistence <- 1 - summary$rmse_tail / pe$rmse_tail[match(summary$fraction, pe$fraction)]
  summary <- summary[order(summary$fraction, summary$rmse_tail), ]
  list(scheme = scheme, metrics = metrics, summary = summary, predictions = preds, folds = fold_info)
}

#' Paired comparison of two configurations on tail RMSE (per fold x fraction).
#'
#' Pairs rows of val$metrics by (heldout, fraction); d = rmse_tail(a) - rmse_tail(b), so negative
#' differences favour `a`.  A Wilcoxon signed-rank p-value is computed only with >= 6 pairs and
#' at least one non-zero difference.
#'
#' @param val  list returned by validate_model() (uses `metrics`).
#' @param a    character: configuration name A (default "nhsn_ili_current").
#' @param b    character: configuration name B (default "nhsn_only").
#' @return NULL if there are no matching pairs; otherwise a one-row data.frame with columns:
#'     - `config_a`, `config_b`  character: the compared configurations.
#'     - `n_pairs`        integer: number of (heldout, fraction) pairs.
#'     - `mean_diff`      numeric: mean of rmse_tail(a) - rmse_tail(b).
#'     - `frac_a_better`  numeric in [0, 1]: share of pairs where a has lower tail RMSE.
#'     - `wilcoxon_p`     numeric: Wilcoxon signed-rank p-value, or NA.
compare_configs <- function(val, a = "nhsn_ili_current", b = "nhsn_only") {
  m <- val$metrics
  x <- merge(m[m$config == a, c("heldout", "fraction", "rmse_tail")],
             m[m$config == b, c("heldout", "fraction", "rmse_tail")],
             by = c("heldout", "fraction"), suffixes = c("_a", "_b"))
  if (!nrow(x)) return(NULL)
  d <- x$rmse_tail_a - x$rmse_tail_b
  p <- if (nrow(x) >= 6 && any(d != 0)) suppressWarnings(stats::wilcox.test(d)$p.value) else NA
  data.frame(config_a = a, config_b = b, n_pairs = nrow(x), mean_diff = mean(d),
             frac_a_better = mean(d < 0), wilcoxon_p = p)
}
