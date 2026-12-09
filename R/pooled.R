# Pooled shape model: national NHSN forecasts with a shape learned from every curve.
#
# Every available curve -- national NHSN, state NHSN, national ILI+ and state
# ILI+ -- is treated as an exchangeable realisation of one shape process:
#   1. Each curve set (source x geography, e.g. "nhsn:nation", "ili:ca") is
#      validated and divided by its own training quantile Q_set (Q95 of that
#      set's pooled training observations), so all curves are on a common
#      relative scale.  No set gets a separate effect (no hierarchy).
#   2. All scaled curves are registered to one Karcher-mean template, and one
#      amplitude FPCA and one phase CLR-PCA are fitted to all of them.  The
#      score prior is the pooled one (mean 0, variance = pooled eigenvalues).
#   3. Penalties are tuned by leave-one-season-out: a season is removed from
#      every set, bases are refitted on the rest (registration fixed), and the
#      held-out curves of `tune_sets` (default: the target set) are forecast.
#   4. Prediction for the target (national NHSN) uses only its own prefix and
#      its own constant Q_target: the size comes from national NHSN only
#      (level via Q_target, season-specific size via the amplitude scores fitted
#      to the national prefix); everything about shape comes from the pool.
# The current-season ILI+ prefix is not used (ILI+ only trains the shape).

#' Download (or reuse cached) state-level weekly ILI+.
#'
#' ILI+ = fluview_ilinet `ili` x fluview_resp_lab_clinical `pct_positive` / 100 for ALL states
#' (geo_values = "*"), merged by state and date, cached in ili_plus_states.csv (+ timestamp
#' ili_states_downloaded_at.txt).  The API is queried when refresh = TRUE or the CSV is missing; on
#' failure the cache is used with a warning (error if no cache).  Clinical-lab data for New York are
#' only published as "ny_minus_nyc", so that code is used for New York.
#'
#' @param states     Character vector of Epidata state codes (lower-case, e.g. c("ca", "ny_minus_nyc")).
#'   Requested states that are not in the data are reported with a warning and omitted.
#' @param cache_dir  Character, cache directory (default "data"; created if missing).
#' @param refresh    Logical; TRUE (default) tries the API first, FALSE uses the cache when it exists.
#' @return Named list (names = requested state codes found in the data, in the order requested) of
#'   data.frames with columns `date` (Date) and `value` (ILI+), sorted by date.
fetch_state_ili_plus <- function(states, cache_dir = "data", refresh = TRUE) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cache_dir, "ili_plus_states.csv")
  out <- NULL
  if (refresh || !file.exists(f)) {
    out <- tryCatch({
      ili <- epidatr::epidata_snapshot(source = "fluview_ilinet", signals = "ili", geo_type = "state", geo_values = "*")
      pos <- epidatr::epidata_snapshot(source = "fluview_resp_lab_clinical", signals = "pct_positive",
                                       geo_type = "state", geo_values = "*")
      ili <- data.frame(geo = ili$geo_value, date = as.Date(ili$reference_time), ili = ili$value)
      pos <- data.frame(geo = pos$geo_value, date = as.Date(pos$reference_time), pct_positive = pos$value)
      x <- merge(ili, pos, by = c("geo", "date"))
      x$value <- x$ili * x$pct_positive / 100
      x <- x[, c("geo", "date", "value", "ili", "pct_positive")]
      utils::write.csv(x, f, row.names = FALSE)
      writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), file.path(cache_dir, "ili_states_downloaded_at.txt"))
      x
    }, error = function(e) {
      if (!file.exists(f)) stop("State ILI+ download failed and no cache exists: ", conditionMessage(e), call. = FALSE)
      warning("State ILI+ download failed (", conditionMessage(e), "); using cache.", call. = FALSE)
      NULL
    })
  }
  if (is.null(out)) { out <- utils::read.csv(f); out$date <- as.Date(out$date) }
  missing_states <- setdiff(states, unique(out$geo))
  if (length(missing_states)) {
    warning("Requested state(s) not found in the ILI+ data and omitted: ", paste(missing_states, collapse = ", "), call. = FALSE)
  }
  out <- out[out$geo %in% states, ]
  out <- out[order(out$geo, out$date), ]
  res <- split(out[, c("date", "value")], out$geo)
  res[intersect(states, names(res))]
}

# ---------------------------------------------------------------------------
#' Tune (lambda_phase, lambda_amp) by leave-one-season-out on the pooled curves.
#'
#' For each season that has a curve in `tune_sets`, every curve of that season (all sets) is held
#' out, the amplitude and phase bases are refitted on the remaining curves (registration fixed),
#' and each held-out curve of `tune_sets` is truncated at each fraction and its tail predicted for
#' every (lambda_phase, lambda_amp) pair with the pooled prior.  Tail RMSE is on the Q-scaled scale.
#'
#' @param X              numeric matrix (M x N): Q_set-scaled curves (all sets).
#' @param aligned        numeric matrix (M x N): registered curves, same column order.
#' @param warps          numeric matrix (M x N): warps on t01, same column order.
#' @param set            character vector (N): curve set of each column (e.g. "nhsn:nation").
#' @param season         character vector (N): season label of each column.
#' @param t01            numeric vector (M): unit-time grid.
#' @param n_amp, n_phase integer: max amplitude / phase components.
#' @param var_threshold  NULL or numeric in (0, 1]: optional variance-explained cap on K.
#' @param tune_sets      character vector: sets whose held-out curves are scored.
#' @param grid           numeric vector (length G): candidate penalties.
#' @param fractions      numeric vector in (0, 1): observed fractions (prefix max(2, floor(fr * M))).
#' @return A list with elements lambda_phase, lambda_amp (numeric), tuned (logical), note
#'   (character) and, when tuned, error_grid (G x G matrix, rows = lambda_phase, cols = lambda_amp)
#'   and n_curves (number of held-out curves scored).  With fewer than 3 tuning seasons nothing is
#'   tuned and both penalties are 1.
tune_pooled <- function(X, aligned, warps, set, season, t01, n_amp, n_phase, var_threshold,
                        tune_sets, grid, fractions) {
  seasons <- sort(unique(season[set %in% tune_sets]))
  if (length(seasons) < 3) {
    return(list(lambda_amp = 1, lambda_phase = 1, tuned = FALSE,
                note = sprintf("Only %d tuning seasons (< 3): penalties not tuned; lambda = 1.", length(seasons))))
  }
  M <- length(t01); G <- length(grid)
  err <- matrix(0, G, G, dimnames = list(lambda_phase = grid, lambda_amp = grid)); cnt <- 0; n_curves <- 0
  for (s in seasons) {
    tr <- season != s
    amp <- fit_amp_model(aligned[, tr, drop = FALSE], n_amp, var_threshold)
    ph <- fit_phase_model(warps[, tr, drop = FALSE], t01, n_phase, var_threshold)
    for (j in which(!tr & set %in% tune_sets)) {
      truth <- X[, j]; n_curves <- n_curves + 1
      for (fr in fractions) {
        n_obs <- max(2, floor(fr * M)); ti <- (n_obs + 1):M
        y <- truth[seq_len(n_obs)]; so <- t01[seq_len(n_obs)]
        for (a in seq_len(G)) {
          pe <- estimate_phase(y, so, amp, ph, t01, grid[a])
          for (b in seq_len(G)) {
            ae <- estimate_amp(y, so, pe$gam, amp, t01, grid[b])
            err[a, b] <- err[a, b] + rmse(reconstruct_curve(amp, ae$scores, pe$gam, t01)$normalized[ti], truth[ti])
          }
        }
        cnt <- cnt + 1
      }
    }
  }
  err <- err / cnt
  best <- arrayInd(which.min(err), dim(err))
  list(lambda_phase = grid[best[1]], lambda_amp = grid[best[2]], tuned = TRUE, error_grid = err, n_curves = n_curves,
       note = sprintf("Penalties tuned by leave-one-season-out over %d seasons, scoring %d held-out curves of %s.",
                      length(seasons), n_curves, paste(tune_sets, collapse = ", ")))
}

#' Fit the pooled shape model.
#'
#' Steps 1-3 of the file header: per-set validation and Q scaling, one Karcher template for all
#' scaled curves, pooled amplitude FPCA and phase PCA, and leave-one-season-out penalty tuning.
#' Arguments shared with fit_curve_model() have the same meaning and defaults.
#'
#' @param curve_sets      named list of (week x season) matrices on the original scale, one per
#'                        curve set; names are "source:geo" (e.g. "nhsn:nation", "ili:ca"), column
#'                        names are season labels.  All matrices have the same number of rows M.
#'                        Sets with no complete season, or whose Q is not positive, are dropped with
#'                        a warning.
#' @param target          character: the set to forecast (default "nhsn:nation"); must survive
#'                        validation with >= 1 season.
#' @param tune_sets       character: sets scored during tuning (default `target`).
#' @param template_sets   character or NULL: sets used to estimate the Karcher template (default NULL
#'                        = all sets).  Every curve is aligned to the template either way.
#' @param time, n_amp_components, n_phase_components, var_threshold, reg_lambda, quantile_prob,
#'   max_gap, tune, lambda_grid  as in fit_curve_model().
#' @param tune_fractions  numeric vector: prefix fractions used in tuning (default c(0.25, 0.5, 0.75)).
#' @return Object of class "flu_pooled_model": a list with elements
#'     - `time`, `t01`, `M`      time grid, unit grid, number of grid points.
#'     - `target`                character: the target set.
#'     - `sets`                  character: retained sets.
#'     - `set`, `season`         character (N): set and season of each pooled curve (column order).
#'     - `scaling`               list: `Q` (named numeric, one per set), `prob`.
#'     - `data`                  list: `original`, `scaled` (named lists of M x n_set matrices).
#'     - `template`              numeric (M): Karcher template (scaled scale).
#'     - `template_source`       character: description of the curves used for the template.
#'     - `registration`          list of M x N matrices (columns "set|season"): aligned, warps,
#'                               inverse_warps.
#'     - `amp`, `phase`          pooled fit_amp_model() / fit_phase_model() results.
#'     - `tuning`                tune_pooled() result (or lambda = 1 with tuned = FALSE).
#'     - `settings`              list of the settings used.
#'     - `sample_sizes`          data.frame: set, source, geo, n_seasons, Q.
#'     - `notes`                 character: validation, scaling and tuning notes.
fit_pooled_model <- function(curve_sets,
                             target = "nhsn:nation",
                             tune_sets = target,
                             template_sets = NULL,
                             time = NULL,
                             n_amp_components = 3,
                             n_phase_components = 3,
                             var_threshold = NULL,
                             reg_lambda = 0.05,
                             quantile_prob = 0.95,
                             max_gap = 2,
                             tune = TRUE,
                             lambda_grid = c(0.03, 0.1, 0.3, 1, 3, 10),
                             tune_fractions = c(0.25, 0.5, 0.75)) {
  if (!is.list(curve_sets) || is.null(names(curve_sets)) || anyDuplicated(names(curve_sets))) {
    stop("curve_sets must be a list with unique set names.")
  }
  M <- nrow(curve_sets[[1]])
  time <- time %||% seq(0, 1, length.out = M)
  t01 <- to_unit_time(time, time)

  # 1. Validate and scale each set separately (validation notes are recorded, not re-warned).
  val <- lapply(names(curve_sets), function(s)
    suppressWarnings(validate_curves(curve_sets[[s]], colnames(curve_sets[[s]]), s, max_gap, n_grid = M)))
  names(val) <- names(curve_sets)
  notes <- unlist(lapply(val, `[[`, "notes"), use.names = FALSE)
  Q <- vapply(names(val), function(s) {
    if (!length(val[[s]]$seasons)) return(NA_real_)
    tryCatch(compute_scale(val[[s]]$curves, quantile_prob, s), error = function(e) NA_real_)
  }, numeric(1))
  drop <- names(Q)[is.na(Q)]
  if (length(drop)) {
    w <- paste("Curve sets dropped (no complete season or non-positive Q):", paste(drop, collapse = ", "))
    warning(w, call. = FALSE); notes <- c(notes, w)
  }
  sets <- names(Q)[!is.na(Q)]
  if (!target %in% sets) stop("Target set '", target, "' has no usable training season.")
  Q <- Q[sets]; val <- val[sets]
  scaled <- lapply(sets, function(s) val[[s]]$curves / Q[[s]])
  names(scaled) <- sets
  X <- do.call(cbind, unname(scaled))
  set <- rep(sets, vapply(scaled, ncol, integer(1)))
  season <- unlist(lapply(scaled, colnames), use.names = FALSE)
  colnames(X) <- paste(set, season, sep = "|")
  if (ncol(X) < 3) stop("At least 3 complete curves are required.")

  # 2. Template, registration and pooled bases.
  tmpl_cols <- if (is.null(template_sets)) seq_len(ncol(X)) else which(set %in% template_sets)
  template <- karcher_template(X[, tmpl_cols, drop = FALSE], t01, reg_lambda)
  template_source <- sprintf("Karcher mean of %d pooled curves (%s)", length(tmpl_cols),
                             if (is.null(template_sets)) "all sets" else paste(template_sets, collapse = ", "))
  reg <- align_to_template(X, template, t01, reg_lambda)
  amp <- fit_amp_model(reg$aligned, n_amp_components, var_threshold)
  ph <- fit_phase_model(reg$warps, t01, n_phase_components, var_threshold)

  # 3. Tuning.
  tune_sets <- intersect(tune_sets, sets)
  tuning <- if (tune) {
    tune_pooled(X, reg$aligned, reg$warps, set, season, t01, n_amp_components, n_phase_components,
                var_threshold, tune_sets, lambda_grid, tune_fractions)
  } else list(lambda_amp = 1, lambda_phase = 1, tuned = FALSE, note = "Tuning disabled; lambda = 1.")
  notes <- c(notes, tuning$note)

  src_geo <- do.call(rbind, strsplit(sets, ":", fixed = TRUE))
  pm <- list(time = time, t01 = t01, M = M, target = target, sets = sets, set = set, season = season,
             scaling = list(Q = Q, prob = quantile_prob),
             data = list(original = lapply(val, `[[`, "curves"), scaled = scaled),
             template = template, template_source = template_source,
             registration = list(aligned = reg$aligned, warps = reg$warps,
                                 inverse_warps = apply(reg$warps, 2, invert_warp, t01 = t01)),
             amp = amp, phase = ph, tuning = tuning,
             settings = list(reg_lambda = reg_lambda, n_amp_components = n_amp_components,
                             n_phase_components = n_phase_components, var_threshold = var_threshold,
                             max_gap = max_gap, tune_sets = tune_sets, template_sets = template_sets),
             sample_sizes = data.frame(set = sets, source = src_geo[, 1], geo = src_geo[, 2],
                                       n_seasons = vapply(scaled, ncol, integer(1)), Q = unname(Q)),
             notes = notes)
  class(pm) <- "flu_pooled_model"
  pm
}

#' View a pooled model as a single-set "flu_curve_model" for predict_partial_curve().
#'
#' The view carries the pooled bases with their default (pooled) priors, the pooled penalties and
#' the set's own scaling constant Q_set; ILI+ transfer and the joint prior are absent.
#'
#' @param pm   a "flu_pooled_model".
#' @param set  character: the set to forecast (default pm$target).
#' @return A "flu_curve_model" list with the fields predict_partial_curve() and plot_forecast() use.
pooled_set_model <- function(pm, set = pm$target) {
  if (!set %in% pm$sets) stop("Set '", set, "' is not in the pooled model.")
  m <- list(time = pm$time, t01 = pm$t01, M = pm$M,
            scaling = list(Q_H = unname(pm$scaling$Q[set]), Q_L = NULL, prob = pm$scaling$prob),
            registration = list(template = pm$template),
            nhsn = list(amp = pm$amp, phase = pm$phase), ili = NULL, transfer = NULL,
            tuning = list(lambda_amp = pm$tuning$lambda_amp, lambda_phase = pm$tuning$lambda_phase),
            joint = NULL, settings = list(phase_amp = "separate"),
            historical_mean_nhsn = rowMeans(pm$data$original[[set]]),
            geography = set, pooled = TRUE)
  class(m) <- "flu_curve_model"
  m
}

#' Forecast a partially observed season of one set with the pooled model.
#'
#' @param pm        a "flu_pooled_model".
#' @param observed  numeric vector: observed prefix on the set's original scale.
#' @param set       character: the set (default pm$target).
#' @param ...       passed to predict_partial_curve() (e.g. observed_time, quiet).
#' @return A "flu_curve_forecast" (see predict_partial_curve()).
predict_pooled <- function(pm, observed, set = pm$target, ...) {
  predict_partial_curve(pooled_set_model(pm, set), observed, ...)
}

#' Print a summary of a pooled model.
#'
#' @param x    a "flu_pooled_model".
#' @param ...  ignored.
#' @return `x` invisibly.
print.flu_pooled_model <- function(x, ...) {
  ss <- x$sample_sizes
  cat("Pooled functional curve model (no hierarchy)\n")
  cat(sprintf("  target: %s (Q = %.4g) | %d curve sets | %d curves\n", x$target, x$scaling$Q[x$target],
              length(x$sets), length(x$set)))
  for (src in unique(ss$source)) {
    d <- ss[ss$source == src, ]
    cat(sprintf("  %-5s: %d sets, %d curves\n", src, nrow(d), sum(d$n_seasons)))
  }
  cat("  template:", x$template_source, "\n")
  cat(sprintf("  amplitude K = %d (%.1f%% var) | phase K = %d (%.1f%% var)\n",
              x$amp$K, 100 * tail(x$amp$var_explained, 1), x$phase$K, 100 * tail(x$phase$var_explained, 1)))
  cat(sprintf("  lambda_amp = %g | lambda_phase = %g (%s)\n", x$tuning$lambda_amp, x$tuning$lambda_phase,
              if (isTRUE(x$tuning$tuned)) "tuned" else "default"))
  invisible(x)
}

# ---------------------------------------------------------------------------
#' Retrospective validation of the pooled model on the target set.
#'
#' Folds are the target's seasons.  Each held-out season is removed from EVERY curve set (its
#' curves are never in training), the models are refitted, and the target's held-out curve is
#' forecast from prefixes.
#'   loso:    train on all other seasons
#'   rolling: train on strictly earlier seasons (target needs >= min_train_seasons of them)
#' Configurations:
#'   pooled_all     fit_pooled_model() on all sets
#'   pooled_<src>   fit_pooled_model() on the sets of one source only, for each entry of
#'                  `source_subsets` (default "nhsn": nation + states, no ILI+)
#'   target_only    base fit_curve_model() on the target alone (needs >= 3 training seasons)
#'   hist_mean      mean of the target's training curves
#'   persistence    last observed value carried forward
#'
#' @param curve_sets      named list of matrices, as in fit_pooled_model().
#' @param target          character: target set (default "nhsn:nation").
#' @param fractions       numeric vector of observed fractions (default c(0.25, 0.5, 0.75)).
#' @param scheme          "loso" (default) or "rolling".
#' @param min_train_seasons integer: minimum target training seasons per fold (default 2).
#' @param source_subsets  character: sources fitted as extra single-source pooled configs (default
#'                        "nhsn"; character(0) for none).
#' @param fit_args        list: extra arguments for fit_pooled_model(); the ones fit_curve_model()
#'                        also accepts are passed to the target_only fit too.
#' @param cores           integer: parallel workers (PSOCK; workers source R/*.R); 1 = serial.
#' @param verbose         logical: progress messages.
#' @return A list with elements
#'     - `scheme`       character.
#'     - `metrics`      data.frame, one row per (held-out season, fraction, config): scheme, heldout,
#'                      fraction, config, rmse_full, mae_full, rmse_tail, mae_tail, rel_rmse_tail
#'                      (rmse_tail / held-out peak), peak_error (forecast peak - true peak, tail
#'                      weeks only), peak_week_error (weeks).
#'     - `summary`      data.frame of means by config x fraction with skill_vs_hist_mean.
#'     - `predictions`  named list ("heldout@fraction"): heldout, fraction, n_obs, truth, forecasts.
#'     - `folds`        named list (by held-out season): Q_target, lambdas and curve counts per config.
validate_pooled <- function(curve_sets, target = "nhsn:nation", fractions = c(seq(0.05, 0.23, by = 0.02), 0.25, 0.5, 0.75),
                            scheme = c("loso", "rolling"), min_train_seasons = 2,
                            source_subsets = "nhsn", fit_args = list(), cores = 1, verbose = TRUE) {
  scheme <- match.arg(scheme)
  force(curve_sets); force(fit_args)
  tgt_seasons <- colnames(curve_sets[[target]])
  all_seasons <- sort(unique(unlist(lapply(curve_sets, colnames))))
  folds <- list()
  for (s in tgt_seasons) {
    tr <- if (scheme == "loso") setdiff(all_seasons, s) else all_seasons[all_seasons < s]
    if (sum(tgt_seasons %in% tr) >= min_train_seasons) folds[[s]] <- list(heldout = s, train = tr)
  }
  if (!length(folds)) stop("No folds with at least ", min_train_seasons, " target training seasons.")
  source_of <- sub(":.*$", "", names(curve_sets))
  quiet_fit <- function(f, args) withCallingHandlers(do.call(f, args), warning = function(w) invokeRestart("muffleWarning"))

  # run_fold: fold f = list(heldout, train) -> list(rows, preds, info).
  run_fold <- function(f) {
    train <- lapply(curve_sets, function(C) C[, intersect(colnames(C), f$train), drop = FALSE])
    train <- train[vapply(train, ncol, integer(1)) > 0]
    subsets <- c(list(pooled_all = names(train)),
                 stats::setNames(lapply(source_subsets, function(src) intersect(names(train), names(curve_sets)[source_of == src])),
                                 paste0("pooled_", source_subsets)))
    models <- lapply(subsets, function(ss) quiet_fit(fit_pooled_model, c(list(curve_sets = train[ss], target = target), fit_args)))
    shared <- fit_args[intersect(names(fit_args), names(formals(fit_curve_model)))]
    go <- if (ncol(train[[target]]) >= 3) quiet_fit(fit_curve_model, c(list(nhsn_curves = train[[target]]), shared))
    truth <- curve_sets[[target]][, f$heldout]
    M <- length(truth)
    hist_mean <- rowMeans(train[[target]])
    rows <- list(); preds <- list()
    for (fr in fractions) {
      n_obs <- max(2, floor(fr * M)); ti <- (n_obs + 1):M
      obs <- truth[seq_len(n_obs)]
      curves <- lapply(models, function(pm) predict_pooled(pm, obs, quiet = TRUE)$forecast_original)
      if (!is.null(go)) curves$target_only <- predict_partial_curve(go, obs, quiet = TRUE)$forecast_original
      curves$hist_mean <- hist_mean
      curves$persistence <- c(obs, rep(obs[n_obs], M - n_obs))
      for (cfg in names(curves)) {
        fc <- curves[[cfg]]
        rows[[length(rows) + 1]] <- data.frame(
          scheme = scheme, heldout = f$heldout, fraction = fr, config = cfg,
          rmse_full = rmse(fc, truth), mae_full = mae(fc, truth),
          rmse_tail = rmse(fc[ti], truth[ti]), mae_tail = mae(fc[ti], truth[ti]),
          rel_rmse_tail = rmse(fc[ti], truth[ti]) / max(truth),
          peak_error = max(fc[ti]) - max(truth[ti]),
          peak_week_error = ti[which.max(fc[ti])] - ti[which.max(truth[ti])])
      }
      preds[[paste(f$heldout, fr, sep = "@")]] <- list(heldout = f$heldout, fraction = fr, n_obs = n_obs,
                                                       truth = truth, forecasts = curves)
    }
    list(rows = rows, preds = preds,
         info = list(Q_target = models$pooled_all$scaling$Q[[target]],
                     lambdas = t(vapply(models, function(pm) c(amp = pm$tuning$lambda_amp, phase = pm$tuning$lambda_phase), numeric(2))),
                     n_curves = vapply(models, function(pm) length(pm$set), integer(1))))
  }

  if (cores > 1) {
    cl <- parallel::makeCluster(min(cores, length(folds)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    r_files <- normalizePath(list.files("R", pattern = "\\.R$", full.names = TRUE))
    parallel::clusterCall(cl, function(files) { for (ff in files) source(ff); NULL }, r_files)
    if (verbose) message(sprintf("[pooled %s] running %d folds on %d workers", scheme, length(folds), length(cl)))
    res <- parallel::parLapplyLB(cl, folds, run_fold)
  } else {
    res <- lapply(folds, function(f) {
      if (verbose) message(sprintf("[pooled %s] held-out %s", scheme, f$heldout))
      run_fold(f)
    })
  }
  metrics <- do.call(rbind, do.call(c, unname(lapply(res, `[[`, "rows"))))
  preds <- do.call(c, unname(lapply(res, `[[`, "preds")))
  summary <- stats::aggregate(cbind(rmse_full, mae_full, rmse_tail, mae_tail, rel_rmse_tail, peak_error, peak_week_error) ~ config + fraction,
                              data = metrics, FUN = mean)
  ref <- summary[summary$config == "hist_mean", c("fraction", "rmse_tail")]
  summary$skill_vs_hist_mean <- 1 - summary$rmse_tail / ref$rmse_tail[match(summary$fraction, ref$fraction)]
  summary <- summary[order(summary$fraction, summary$rmse_tail), ]
  list(scheme = scheme, metrics = metrics, summary = summary, predictions = preds,
       folds = stats::setNames(lapply(res, `[[`, "info"), names(folds)))
}

#' Paired comparison of two pooled-validation configurations on relative tail RMSE.
#'
#' @param val  result of validate_pooled().
#' @param a, b character: config names.
#' @return NULL if no matched pairs, else a one-row data.frame: scheme, config_a, config_b, n_pairs,
#'   mean_rel_diff (a - b; negative = a better), frac_a_better.
compare_pooled <- function(val, a, b) {
  m <- val$metrics
  x <- merge(m[m$config == a, c("heldout", "fraction", "rel_rmse_tail")],
             m[m$config == b, c("heldout", "fraction", "rel_rmse_tail")],
             by = c("heldout", "fraction"), suffixes = c("_a", "_b"))
  if (!nrow(x)) return(NULL)
  d <- x$rel_rmse_tail_a - x$rel_rmse_tail_b
  data.frame(scheme = val$scheme, config_a = a, config_b = b, n_pairs = nrow(x),
             mean_rel_diff = mean(d), frac_a_better = mean(d < 0))
}

# ---------------------------------------------------------------------------
# Plots (base graphics, PNG, via with_png() from R/plots.R).

pooled_cfg_cols <- c(pooled_all = "firebrick", pooled_nhsn = "darkorange", pooled_ili = "purple",
                     target_only = "forestgreen", hist_mean = "steelblue", persistence = "grey60")

#' Registration diagnostics for a pooled model.
#'
#' Panels: scaled curves by source, aligned curves + template, warps (target highlighted), and the
#' phase PC1 x amplitude PC1 scores coloured by source with the target's seasons labelled.
#'
#' @param pm    a "flu_pooled_model".
#' @param file  output PNG path.
#' @return invisible(file).
plot_pooled_registration <- function(pm, file) {
  src <- sub(":.*$", "", pm$set)
  is_t <- pm$set == pm$target
  col <- ifelse(is_t, "black", ifelse(src == "nhsn", grDevices::adjustcolor("darkorange", 0.35),
                                      grDevices::adjustcolor("purple", 0.25)))
  ord <- order(is_t)   # draw the target last
  X <- do.call(cbind, unname(pm$data$scaled))
  with_png(file, 1500, 900, {
    graphics::par(mfrow = c(2, 2), mar = c(4, 4.5, 2.5, 1))
    graphics::matplot(pm$t01, X[, ord], type = "l", lty = 1, col = col[ord], lwd = ifelse(is_t[ord], 2, 1),
                      xlab = "season time", ylab = "curve / Q_set", main = "Scaled curves (black = target)")
    graphics::legend("topright", c(pm$target, "NHSN (other)", "ILI+"), col = c("black", "darkorange", "purple"),
                     lty = 1, lwd = c(2, 1, 1), bty = "n", cex = 0.8)
    graphics::matplot(pm$t01, pm$registration$aligned[, ord], type = "l", lty = 1, col = col[ord],
                      lwd = ifelse(is_t[ord], 2, 1), xlab = "registered time", ylab = "scaled",
                      main = "Aligned curves + template")
    graphics::lines(pm$t01, pm$template, lwd = 3, col = "red")
    graphics::matplot(pm$t01, pm$registration$warps[, ord], type = "l", lty = 1, col = col[ord],
                      lwd = ifelse(is_t[ord], 2, 1), xlab = "t", ylab = "gamma(t)", main = "Warping functions")
    graphics::abline(0, 1, col = "grey60")
    graphics::plot(pm$phase$scores[ord, 1], pm$amp$scores[ord, 1], pch = 19, col = col[ord], cex = ifelse(is_t[ord], 1.4, 0.8),
                   xlab = "phase PC1 score", ylab = "amplitude PC1 score", main = "Pooled score space")
    graphics::text(pm$phase$scores[is_t, 1], pm$amp$scores[is_t, 1], pm$season[is_t], pos = 3, cex = 0.8)
  })
}

#' Validation summary plot: relative tail RMSE by observed fraction for each config.
#'
#' @param val   result of validate_pooled().
#' @param file  output PNG path.
#' @return invisible(file).
plot_pooled_validation <- function(val, file) {
  s <- val$summary
  cfgs <- setdiff(unique(s$config), "persistence")
  with_png(file, 1300, 520, {
    graphics::par(mfrow = c(1, 2), mar = c(4, 4.5, 3, 1))
    for (metric in c("rel_rmse_tail", "peak_error")) {
      d0 <- s[s$config %in% cfgs, ]
      graphics::plot(NA, xlim = range(d0$fraction), ylim = range(0, d0[[metric]]), xlab = "observed fraction of season",
                     ylab = metric, main = sprintf("%s validation: %s", val$scheme, metric))
      if (metric == "peak_error") graphics::abline(h = 0, col = "grey70")
      for (cf in cfgs) {
        d <- d0[d0$config == cf, ]; d <- d[order(d$fraction), ]
        graphics::lines(d$fraction, d[[metric]], type = "b", pch = 19, col = pooled_cfg_cols[cf], lwd = 2)
      }
      graphics::legend("topright", cfgs, col = pooled_cfg_cols[cfgs], lwd = 2, bty = "n", cex = 0.8)
    }
  })
}

#' Held-out forecasts at one observed fraction, one panel per held-out season.
#'
#' @param val       result of validate_pooled().
#' @param file      output PNG path.
#' @param fraction  numeric: which observed fraction to show.
#' @return invisible(file), or invisible(NULL) if there are no predictions at that fraction.
plot_pooled_validation_forecasts <- function(val, file, fraction = 0.5) {
  P <- Filter(function(p) p$fraction == fraction, val$predictions)
  if (!length(P)) return(invisible(NULL))
  nc <- min(4, length(P)); nr <- ceiling(length(P) / nc)
  with_png(file, 400 * nc, 340 * nr, {
    graphics::par(mfrow = c(nr, nc), mar = c(3, 4, 2.5, 0.5))
    for (p in P) {
      tt <- seq_along(p$truth)
      fc <- p$forecasts[setdiff(names(p$forecasts), "persistence")]
      graphics::plot(tt, p$truth, type = "l", lwd = 1.5, col = "grey30", ylim = range(0, p$truth, unlist(fc)),
                     xlab = "", ylab = "", main = sprintf("%s, %.0f%% observed", p$heldout, 100 * fraction))
      graphics::points(tt[seq_len(p$n_obs)], p$truth[seq_len(p$n_obs)], pch = 19, cex = 0.5)
      graphics::abline(v = p$n_obs + 0.5, lty = 3)
      for (nm in names(fc)) graphics::lines(tt, fc[[nm]], col = pooled_cfg_cols[nm], lwd = 1.5, lty = if (nm == "hist_mean") 3 else 1)
    }
    nm <- names(fc)
    graphics::legend("topright", c("truth", nm), col = c("grey30", pooled_cfg_cols[nm]),
                     lty = c(1, ifelse(nm == "hist_mean", 3, 1)), bty = "n", cex = 0.7)
  })
}
