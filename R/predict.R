# Prediction for a partially observed season.

#' Validate a prefix and return (y, s) on the normalised scale / unit time.
#'
#' Checks for infinite/negative values, strictly increasing times inside the model grid.
#' NA observations are dropped (never set to zero).
#'
#' @param values    numeric vector: observed prefix of the current season, original scale (NA allowed).
#' @param obs_time  numeric vector (same length as values) of times on the model's time scale, or
#'                  NULL: defaults to the first length(values) points of model$time.
#' @param model     a "flu_curve_model" (uses `time`, `M`).
#' @param Q         positive numeric scalar: source scaling constant (Q_H or Q_L).
#' @param source    character scalar used in error messages (e.g. "NHSN", "ILI+").
#' @return A list with elements:
#'     - `y`          numeric vector: non-missing values divided by Q (normalised scale).
#'     - `s`          numeric vector (same length as y): their times mapped to unit time [0, 1].
#'     - `raw`        numeric vector: the input values (original scale, NA kept).
#'     - `time`       numeric vector: the observation times (resolved default, NA rows kept).
#'     - `n_missing`  integer: number of NA values dropped.
#'     - `n`          integer: number of non-missing values.
prepare_prefix <- function(values, obs_time, model, Q, source) {
  values <- as.numeric(values)
  obs_time <- obs_time %||% model$time[seq_along(values)]
  if (length(obs_time) != length(values)) stop(source, ": observed values and observed_time differ in length.")
  if (any(is.infinite(values))) stop(source, ": observed values contain infinite values.")
  if (any(values < 0, na.rm = TRUE)) stop(source, ": observed values contain negative values.")
  if (any(diff(obs_time) <= 0)) stop(source, ": observed_time must be strictly increasing.")
  if (min(obs_time) < model$time[1] || max(obs_time) > model$time[model$M]) stop(source, ": observed_time lies outside the model time grid.")
  ok <- !is.na(values)
  list(y = values[ok] / Q, s = to_unit_time(obs_time[ok], model$time),
       raw = values, time = obs_time, n_missing = sum(!ok), n = sum(ok))
}

#' Forecast a partially observed NHSN season.
#'
#' Estimates phase scores (penalised template matching) and amplitude scores (penalised
#' conditional expectation given the warp) from the prefix -- or both jointly when
#' phase_amp = "joint" -- with priors optionally informed by current ILI+ through the transfer
#' regressions, then reconstructs the full-season curve.  Requires >= 2 non-missing NHSN values for
#' a phase fit (else prior mean warp) and >= 1 for an amplitude fit (else prior mean scores).
#'
#' @param model             a "flu_curve_model" from fit_curve_model().
#' @param observed_nhsn     NHSN prefix on the original scale
#'                          (numeric vector; NA values are ignored, not set to zero)
#' @param observed_ili_plus optional ILI+ prefix (same season) on original scale
#'                          (numeric vector or NULL, default NULL)
#' @param observed_time     times of the NHSN prefix on the model's time grid
#'                          (default: the first length(observed_nhsn) grid points)
#' @param observed_ili_time times of the ILI+ prefix (default: first grid points)
#' @param lambda_amp        amplitude penalty (default NULL: model$tuning$lambda_amp)
#' @param lambda_phase      phase penalty (default NULL: model$tuning$lambda_phase)
#' @param use_ili           "auto" uses ILI+ when supplied and the transfer passed
#'                          its LOO gate; "never" forces NHSN-only prediction
#' @param continuity        "none" (default) or "decay": add the join discrepancy
#'                          back with exponential decay over `decay_weeks`
#'                          (affects only `forecast_combined`)
#' @param decay_weeks       positive numeric, default 3: e-folding time in grid steps (weeks) of
#'                          the join offset when continuity = "decay"
#' @param phase_amp         "separate" or "joint" (default: the model's setting);
#'                          "joint" requires fit_curve_model(phase_amp = "joint")
#' @param lambda_joint      joint penalty (default: tuned value in model$joint)
#' @param quiet             logical, default FALSE: if TRUE, collected warnings are not raised
#'                          (they are still returned in `warnings`)
#' @return An object of class "flu_curve_forecast": a list with elements:
#'   - `forecast_normalized`  numeric vector (length M): full-season forecast, normalised scale
#'                            (divided by Q_H), original time.
#'   - `forecast_original`    numeric vector (length M): Q_H * forecast_normalized.
#'   - `forecast_combined`    numeric vector (length M): observed prefix (linearly interpolated onto
#'                            grid points up to the last observation) followed by the forecast
#'                            tail (decay-adjusted if continuity = "decay", floored at 0).
#'   - `registered_normalized` numeric vector (length M): reconstructed curve in registered time,
#'                            normalised scale, negatives truncated at 0.
#'   - `registered_original`  numeric vector (length M): Q_H * registered_normalized.
#'   - `amp_scores`           numeric vector (length K_amp): estimated amplitude scores.
#'   - `phase_scores`         numeric vector (length K_phase): estimated phase (CLR PCA) scores.
#'   - `warp`                 numeric vector (length M): estimated warp gamma on [0, 1].
#'   - `inverse_warp`         numeric vector (length M): its inverse on [0, 1].
#'   - `observed`             list: `nhsn` (raw prefix incl. NA), `nhsn_time` (its times),
#'                            `ili_plus` (the observed_ili_plus argument, or NULL),
#'                            `observed_fraction` (max unit time observed, 0 if none).
#'   - `time`                 numeric vector (length M): model$time.
#'   - `template`             numeric vector (length M): registration template (normalised scale).
#'   - `basis`                list: `amp_mean` (length M), `amp_basis` (M x K_amp), `amp_eigen`,
#'                            `phase_mean_warp` (length M), `phase_basis` ((M - 1) x K_phase,
#'                            CLR scale), `phase_eigen`.
#'   - `scaling`              list: `Q_H`, `Q_L` (NULL if the model has no ILI+).
#'   - `lambdas`              named numeric: `amp`, `phase`, plus `joint` only when the joint
#'                            estimate was used (amp/phase are then reported but not used).
#'   - `diagnostics`          list with elements:
#'       - `phase_method`       character: how the phase was estimated (incl. prior source,
#'                              "(prior-dominated)" flags, or the fallback).
#'       - `phase_amp`          "joint" or "separate": the mode actually used (joint falls back to
#'                              separate when fewer than 2 NHSN values are observed).
#'       - `phase_info_share`   numeric (length K_phase): data / (data + prior) curvature share.
#'       - `amp_info_share`     numeric (length K_amp): same for amplitude scores.
#'       - `amp_lambda_used`    numeric: amplitude penalty after the extrapolation guard.
#'       - `extrapolation`      named logical c(phase, amplitude): extrapolation guards triggered.
#'       - `ili`                list: `supplied`, `used_phase`, `used_amp` (logical), `reason`
#'                              (character); when ILI+ was scored also `phase_scores`, `amp_scores`
#'                              (ILI+ scores) and `gam` (ILI+ warp, length M).
#'       - `join`               NULL if no NHSN observed, else list: `time` (last observed time),
#'                              `observed`, `forecast` (forecast_original at that time),
#'                              `difference` (forecast - observed), `relative_difference`.
#'       - `continuity`         character: "none" or "decay".
#'       - `negative_truncated` integer: registered grid values truncated at 0.
#'   - `warnings`             character vector: all warnings collected (raised unless quiet).
predict_partial_curve <- function(model,
                                  observed_nhsn,
                                  observed_ili_plus = NULL,
                                  observed_time = NULL,
                                  observed_ili_time = NULL,
                                  lambda_amp = NULL,
                                  lambda_phase = NULL,
                                  use_ili = c("auto", "never"),
                                  continuity = c("none", "decay"),
                                  decay_weeks = 3,
                                  phase_amp = NULL,
                                  lambda_joint = NULL,
                                  quiet = FALSE) {
  stopifnot(inherits(model, "flu_curve_model"))
  use_ili <- match.arg(use_ili)
  continuity <- match.arg(continuity)
  phase_amp <- match.arg(phase_amp %||% model$settings$phase_amp %||% "separate", c("separate", "joint"))
  if (phase_amp == "joint" && is.null(model$joint)) stop("phase_amp = 'joint' requires a model fitted with fit_curve_model(phase_amp = 'joint').")
  warn <- character(0)
  t01 <- model$t01
  lambda_amp <- lambda_amp %||% model$tuning$lambda_amp
  lambda_phase <- lambda_phase %||% model$tuning$lambda_phase
  amp <- model$nhsn$amp
  ph <- model$nhsn$phase
  Q_H <- model$scaling$Q_H

  pn <- prepare_prefix(observed_nhsn, observed_time, model, Q_H, "NHSN")
  if (pn$n_missing > 0) warn <- c(warn, sprintf("%d missing NHSN prefix value(s) were ignored (not treated as zero).", pn$n_missing))
  if (pn$n >= model$M) warn <- c(warn, "The NHSN season is fully observed; nothing remains to forecast.")
  obs_frac <- if (pn$n > 0) max(pn$s) else 0

  # Default priors: historical NHSN score distribution (mean 0, eigenvalues).
  # A model may carry its own prior (prior_mean / prior_var on the amplitude
  # and phase components) -- used by the hierarchical model's per-geography
  # views (R/hierarchical.R).  Base models have none, so this is unchanged.
  ph_prior <- list(mean = ph$prior_mean %||% rep(0, ph$K), var = ph$prior_var %||% ph$eigen)
  amp_prior <- list(mean = amp$prior_mean %||% rep(0, amp$K), var = amp$prior_var %||% amp$eigen)

  # ---- ILI+ contribution (through overlap-trained transfer priors only) ----
  ili <- list(supplied = !is.null(observed_ili_plus), used_phase = FALSE, used_amp = FALSE, reason = NULL)
  if (!ili$supplied) {
    ili$reason <- "No current-season ILI+ supplied: NHSN-only prediction."
  } else if (use_ili == "never") {
    ili$reason <- "use_ili = 'never': NHSN-only prediction."
  } else if (is.null(model$ili)) {
    ili$reason <- "Model was fitted without ILI+ history: ILI+ ignored."
  } else if (is.null(model$transfer)) {
    ili$reason <- "Too few overlapping seasons for ILI+ -> NHSN transfer: NHSN-only prediction."
  } else {
    pl <- prepare_prefix(observed_ili_plus, observed_ili_time, model, model$scaling$Q_L, "ILI+")
    if (pl$n < 2) {
      ili$reason <- "Fewer than 2 non-missing ILI+ prefix values: NHSN-only prediction."
    } else {
      pe_L <- estimate_phase(pl$y, pl$s, model$ili$amp, model$ili$phase, t01)
      ae_L <- estimate_amp(pl$y, pl$s, pe_L$gam, model$ili$amp, t01)
      ili$phase_scores <- pe_L$scores
      ili$amp_scores <- ae_L$scores
      ili$gam <- pe_L$gam
      if (any(model$transfer$phase$use)) {
        ph_prior <- transfer_prior(model$transfer$phase, pe_L$scores, ph$eigen)
        ili$used_phase <- TRUE
      }
      if (any(model$transfer$amp$use)) {
        amp_prior <- transfer_prior(model$transfer$amp, ae_L$scores, amp$eigen)
        ili$used_amp <- TRUE
      }
      ili$reason <- if (ili$used_phase || ili$used_amp) {
        sprintf("ILI+ informed the NHSN prior for phase comps {%s} and amplitude comps {%s}.",
                paste(which(model$transfer$phase$use), collapse = ","),
                paste(which(model$transfer$amp$use), collapse = ","))
      } else "ILI+ supplied but the transfer failed its LOO gate for every component: NHSN-only prediction."
      if (pe_L$extrapolation || ae_L$extrapolation) warn <- c(warn, "Current ILI+ prefix is outside the historical ILI+ range (extrapolation guard active).")
    }
  }

  # ---- Optional joint phase-amplitude estimate (R/joint.R) ----
  use_joint <- phase_amp == "joint" && pn$n >= 2
  if (use_joint) {
    lambda_joint <- lambda_joint %||% model$joint$tuning$lambda
    je <- estimate_joint(pn$y, pn$s, amp, ph, model$joint$prior, t01, lambda_joint,
                         prior_mean = c(ph_prior$mean, amp_prior$mean),
                         prior_var = c(ph_prior$var, amp_prior$var))
    pe <- je$phase
    ae <- je$amp
    phase_method <- paste("joint phase-amplitude fit,", if (ili$used_phase || ili$used_amp) "ILI+-informed prior" else "historical joint prior")
    if (all(pe$info_share < 0.2)) {
      warn <- c(warn, sprintf("Phase is weakly identified by the prefix (data information share <= %.2f); the warp is essentially the prior.", max(pe$info_share)))
      phase_method <- paste(phase_method, "(phase prior-dominated)")
    }
    if (pe$extrapolation) warn <- c(warn, "Predicted phase scores reached the 3-SD extrapolation barrier: the season's timing is at or beyond the historical range.")
    if (ae$extrapolation) {
      warn <- c(warn, sprintf(paste0("Prefix is outside the historical amplitude range: amplitude penalty raised from %g to %g ",
                                     "to keep scores within 3 SD (extrapolation guard). The tail is likely unreliable."),
                              lambda_joint, ae$lambda_used))
    }
    if (all(ae$info_share < 0.2)) warn <- c(warn, "Amplitude scores are weakly identified by the prefix; forecast is close to the prior mean shape.")
  }

  # ---- Phase (separate model) ----
  if (use_joint) {
    # estimated jointly above
  } else if (pn$n >= 2) {
    pe <- estimate_phase(pn$y, pn$s, amp, ph, t01, lambda_phase, ph_prior$mean, ph_prior$var)
    phase_method <- if (ili$used_phase) "penalised template matching, ILI+-informed prior" else "penalised template matching, historical prior"
    if (all(pe$info_share < 0.2)) {
      warn <- c(warn, sprintf("Phase is weakly identified by the prefix (data information share <= %.2f); the warp is essentially the %s.",
                              max(pe$info_share), if (ili$used_phase) "ILI+-informed prior" else "historical mean warp"))
      phase_method <- paste(phase_method, "(prior-dominated)")
    }
    if (pe$extrapolation) warn <- c(warn, "Predicted phase scores reached the 3-SD extrapolation barrier: the season's timing is at or beyond the historical range.")
  } else {
    warn <- c(warn, "Fewer than 2 NHSN observations: phase set to the prior mean warp (fallback).")
    gam0 <- clr_to_warp(ph$mean + drop(ph$basis %*% ph_prior$mean), t01)
    pe <- list(scores = ph_prior$mean, gam = gam0, info_share = rep(0, ph$K), extrapolation = FALSE)
    phase_method <- "fallback: prior mean warp"
  }

  # ---- Amplitude (separate model, prefix mapped to registered time by gamma_hat) ----
  if (use_joint) {
    # estimated jointly above
  } else if (pn$n >= 1) {
    ae <- estimate_amp(pn$y, pn$s, pe$gam, amp, t01, lambda_amp, amp_prior$mean, amp_prior$var)
    if (ae$extrapolation) {
      warn <- c(warn, sprintf(paste0("Prefix is outside the historical amplitude range: lambda_amp raised from %g to %g ",
                                     "to keep scores within 3 SD (extrapolation guard). The tail is likely unreliable."),
                              lambda_amp, ae$lambda_used))
    }
    if (all(ae$info_share < 0.2)) warn <- c(warn, "Amplitude scores are weakly identified by the prefix; forecast is close to the prior mean shape.")
  } else {
    ae <- list(scores = amp_prior$mean, info_share = rep(0, amp$K), extrapolation = FALSE)
  }

  # ---- Reconstruction ----
  rc <- reconstruct_curve(amp, ae$scores, pe$gam, t01)
  if (rc$n_negative_truncated > 0) warn <- c(warn, sprintf("%d registered grid values were negative and truncated at 0.", rc$n_negative_truncated))
  forecast_norm <- rc$normalized
  forecast_orig <- Q_H * forecast_norm           # NHSN constant only

  # Join point: compare forecast with last observed NHSN value.
  join <- NULL
  combined <- forecast_orig
  if (pn$n >= 1) {
    last_t <- max(pn$s)
    last_obs <- pn$y[which.max(pn$s)] * Q_H
    fc_at_last <- stats::approx(t01, forecast_orig, xout = last_t)$y
    join <- list(time = pn$time[!is.na(pn$raw)][which.max(pn$s)], observed = last_obs, forecast = fc_at_last,
                 difference = fc_at_last - last_obs,
                 relative_difference = (fc_at_last - last_obs) / max(last_obs, 1e-12))
    obs_idx <- which(t01 <= last_t + 1e-12)
    tail_idx <- which(t01 > last_t + 1e-12)
    combined[obs_idx] <- stats::approx(pn$s, pn$y * Q_H, xout = t01[obs_idx], rule = 2)$y
    if (continuity == "decay" && length(tail_idx)) {
      # Documented adjustment: offset = observed - forecast at the join,
      # decaying as exp(-(weeks after join) / decay_weeks).
      wk <- (t01[tail_idx] - last_t) * (model$M - 1)
      combined[tail_idx] <- pmax(combined[tail_idx] - join$difference * exp(-wk / decay_weeks), 0)
    }
  }

  if (!quiet) for (w in warn) warning(w, call. = FALSE)

  structure(list(
    forecast_normalized = forecast_norm,
    forecast_original = forecast_orig,
    forecast_combined = combined,
    registered_normalized = rc$registered,
    registered_original = Q_H * rc$registered,
    amp_scores = ae$scores,
    phase_scores = pe$scores,
    warp = pe$gam,
    inverse_warp = rc$gam_inv,
    observed = list(nhsn = pn$raw, nhsn_time = pn$time, ili_plus = observed_ili_plus,
                    observed_fraction = obs_frac),
    time = model$time,
    template = model$registration$template,
    basis = list(amp_mean = amp$mu, amp_basis = amp$basis, amp_eigen = amp$eigen,
                 phase_mean_warp = ph$mean_warp, phase_basis = ph$basis, phase_eigen = ph$eigen),
    scaling = list(Q_H = Q_H, Q_L = model$scaling$Q_L),
    lambdas = c(amp = lambda_amp, phase = lambda_phase, joint = if (use_joint) lambda_joint),
    diagnostics = list(phase_method = phase_method,
                       phase_amp = if (use_joint) "joint" else "separate",
                       phase_info_share = pe$info_share,
                       amp_info_share = ae$info_share,
                       amp_lambda_used = ae$lambda_used %||% lambda_amp,
                       extrapolation = c(phase = isTRUE(pe$extrapolation), amplitude = isTRUE(ae$extrapolation)),
                       ili = ili, join = join,
                       continuity = continuity,
                       negative_truncated = rc$n_negative_truncated),
    warnings = warn), class = "flu_curve_forecast")
}
