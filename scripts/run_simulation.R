# End-to-end simulation study (no external data required).
#   Rscript scripts/run_simulation.R            (from anywhere)
#   Rscript scripts/run_simulation.R scaled     (original simulator; see below)
# Outputs: output/fixed_simulation/*.png, *.csv (default) or output/simulation/ ("scaled"),
# and a console log of checks.
#
# Simulator baseline: "independent" (default, the fix) draws the off-season floor
# independently of season intensity; "scaled" is the original simulator, whose
# floor scales with intensity so the early weeks leak the peak size (README:
# "Simulation caveat: early-season intensity leakage").  All output of the fixed
# run goes to directories prefixed "fixed_", so the original results are kept.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
baseline <- "scaled"
if (is.na(baseline)) baseline <- "independent"
baseline <- match.arg(baseline, c("independent", "scaled"))
prefix <- if (baseline == "independent") "fixed_" else ""
cat("Simulator baseline:", baseline, "\n")
out_dir <- file.path("output", paste0(prefix, "simulation"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

#' Print a PASS/FAIL line for a named check.
#'
#' Console helper for the scripted checks; never stops on failure.
#'
#' @param ok  Logical condition; only isTRUE(ok) counts as PASS (NA, NULL or length > 1 -> FAIL).
#' @param what  Character, description of the check printed after the [PASS]/[FAIL] tag.
#' @return Invisibly, `ok` unchanged.  Side effect: prints "[PASS] what" or "[FAIL] what".
check <- function(ok, what) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", what))
  invisible(ok)
}
results <- list()

# ---------------------------------------------------------------------------
cat("\n== 1. Simulate data ==\n")
sim <- simulate_flu_data(n_ili = 16, n_nhsn = 8, M = 52, seed = 2026, baseline = baseline)
cat(sprintf("NHSN seasons: %s\nILI+ seasons: %s\n", paste(sim$nhsn_seasons, collapse = " "),
            paste(sim$ili_seasons, collapse = " ")))

# 53-week season + missing data handling through build_season_matrix().
ili_list <- lapply(seq_len(ncol(sim$ili)), function(j) sim$ili[, j])
names(ili_list) <- sim$ili_seasons
ili_list[["2014-15"]] <- stats::approx(seq(0, 1, length.out = 52), ili_list[["2014-15"]],
                                       xout = seq(0, 1, length.out = 53))$y   # a 53-week season
ili_list[["2011-12"]][20] <- NA                                               # short interior gap
dates <- lapply(names(ili_list), function(s) as.Date(sprintf("%s-10-01", substr(s, 1, 4))) + 7 * (seq_along(ili_list[[s]]) - 1))
names(dates) <- names(ili_list)
bsm <- build_season_matrix(ili_list, dates, n_grid = 52)
check(nrow(bsm$curves) == 52 && bsm$n_weeks[["2014-15"]] == 53, "53-week season resampled to the 52-point grid")
check(is.na(bsm$curves[20, "2011-12"]), "missing week is kept as NA by resampling (not zero)")
check(abs(as.numeric(tail(bsm$date_map[["2014-15"]]$date, 1) - tail(dates[["2014-15"]], 1))) < 1e-8,
      "grid-to-date map preserves first/last original week")
ili_mat <- bsm$curves
v_test <- withCallingHandlers(validate_curves(ili_mat, source = "ILI+"),
                              warning = function(w) { cat("  warning:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
check(!anyNA(v_test$curves) && "2011-12" %in% v_test$seasons, "interior gap interpolated explicitly with a warning")
bad <- sim$nhsn; bad[1:3, 2] <- NA
v_bad <- suppressWarnings(validate_curves(bad, source = "NHSN"))
check(identical(v_bad$dropped, colnames(bad)[2]),"incomplete season (missing start) is excluded, not zero-filled")
check(inherits(try(validate_curves(cbind(sim$nhsn, sim$nhsn[, 1]), c(sim$nhsn_seasons, sim$nhsn_seasons[1])), silent = TRUE), "try-error"),
      "duplicate season labels rejected")

# ---------------------------------------------------------------------------
cat("\n== 2. Fit on all simulated seasons except the last NHSN season ==\n")
heldout <- tail(sim$nhsn_seasons, 1)
trainH <- sim$nhsn[, setdiff(sim$nhsn_seasons, heldout)]
trainL <- ili_mat[, setdiff(colnames(ili_mat), heldout)]
model <- fit_curve_model(trainH, trainL, time = sim$time, date_maps = bsm$date_map)
print(model)
print(model$sample_sizes)

# Scaling checks.
check(isTRUE(all.equal(model$scaling$Q_H, unname(quantile(trainH, 0.95)))), "Q_H = pooled 95th percentile of NHSN training data")
check(isTRUE(all.equal(model$scaling$Q_L, unname(quantile(model$data$ili_original, 0.95)))), "Q_L = pooled 95th percentile of ILI+ training data")
check(abs(quantile(model$data$nhsn_scaled, 0.95) - 1) < 1e-12, "scaled NHSN has 95th percentile 1")
check(model$scaling$Q_H != model$scaling$Q_L, "sources scaled by different constants")

# Registration checks.
pars <- sim$truth$params
scH <- model$nhsn$phase$scores
r_phase <- cor(scH[, 1], pars$d1_H[match(rownames(scH), pars$season)])
scL <- model$ili$phase$scores
r_phase_L <- cor(scL[, 1], pars$d1_L[match(rownames(scL), pars$season)])
cat(sprintf("  cor(NHSN phase PC1, true timing) = %.3f | cor(ILI+ phase PC1, true timing) = %.3f\n", r_phase, r_phase_L))
check(abs(r_phase) > 0.8 && abs(r_phase_L) > 0.8, "phase PC1 recovers the simulated timing parameter (|r| > 0.8)")
mwH <- model$nhsn$phase$mean_warp; mwL <- model$ili$phase$mean_warp
tp <- model$t01[which.max(model$registration$template)]
cat(sprintf("  template peak at t = %.3f; NHSN mean warp maps it to %.3f, ILI+ mean warp to %.3f (ILI+ simulated earlier)\n",
            tp, approx(model$t01, mwH, xout = tp)$y, approx(model$t01, mwL, xout = tp)$y))
check(approx(model$t01, mwL, xout = tp)$y < approx(model$t01, mwH, xout = tp)$y, "source-specific mean warps preserve ILI+ leading NHSN")
r_amp <- cor(model$nhsn$amp$scores[, 1], pars$A_H[match(rownames(model$nhsn$amp$scores), pars$season)])
cat(sprintf("  cor(NHSN amplitude PC1, true log-intensity) = %.3f\n", r_amp))
check(abs(r_amp) > 0.8, "amplitude PC1 recovers simulated intensity (|r| > 0.8)")
check(model$nhsn$phase$diagnostics$all_monotone, "all K-component phase reconstructions are monotone")
check(model$nhsn$phase$diagnostics$max_roundtrip_error < 1e-8, "CLR warp transform round-trips exactly")

# Reconstruction round trip on a training season using its fitted scores/warp.
i <- 1
rc <- reconstruct_curve(model$nhsn$amp, model$nhsn$amp$scores[i, ], model$registration$nhsn$warps[, i], model$t01)
rt_err <- rmse(rc$normalized * model$scaling$Q_H, trainH[, i]) / max(trainH[, i])
cat(sprintf("  training-season round trip (amplitude scores + warp -> original scale): relative RMSE = %.3f\n", rt_err))
check(rt_err < 0.05, "registered curve + inverse warp + Q_H reproduces a training season")

plot_registration(model, file.path(out_dir, "registration_diagnostics.png"))
plot_components(model, file.path(out_dir, "components_nhsn.png"), "nhsn")
plot_components(model, file.path(out_dir, "components_ili.png"), "ili")

# ---------------------------------------------------------------------------
cat("\n== 3. Forecast the held-out season from partial observations ==\n")
truth <- sim$nhsn[, heldout]
ili_truth <- sim$ili[, heldout]
j <- match(heldout, sim$nhsn_seasons)
true_warp <- sim$truth$gamma_nhsn[, j]
time_fracts <- c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75)
for (fr in time_fracts) {
  n_obs <- floor(fr * 52)
  p0 <- predict_partial_curve(model, truth[1:n_obs], quiet = TRUE)
  p1 <- predict_partial_curve(model, truth[1:n_obs], observed_ili_plus = ili_truth[1:n_obs], quiet = TRUE)
  tail_idx <- (n_obs + 1):52
  cat(sprintf("  %.0f%%: tail RMSE NHSN-only %.0f | +ILI+ %.0f | hist mean %.0f | join diff %.0f (%.1f%%)\n",
              100 * fr, rmse(p0$forecast_original[tail_idx], truth[tail_idx]),
              rmse(p1$forecast_original[tail_idx], truth[tail_idx]),
              rmse(model$historical_mean_nhsn[tail_idx], truth[tail_idx]),
              p0$diagnostics$join$difference, 100 * p0$diagnostics$join$relative_difference))
  cat("     ILI+:", p1$diagnostics$ili$reason, "\n")
  if (length(p0$warnings)) cat(paste0("     warning: ", p0$warnings, "\n"), sep = "")
  # The simulated true warp is relative to the latent shape, the estimated one
  # to the fitted template, so only their shapes (not values) are comparable.
  plot_forecast(p1, file.path(out_dir, sprintf("forecast_%s_%02.0f.png", heldout, 100 * fr)), truth = truth,
                true_warp = true_warp, extra = list(`NHSN-only` = p0$forecast_original),
                main = sprintf("Held-out %s, %.0f%% observed (+ILI+)", heldout, 100 * fr))
  check(isTRUE(all.equal(p0$forecast_original, model$scaling$Q_H * p0$forecast_normalized)),
        sprintf("%.0f%%: original-scale forecast = Q_H x normalised forecast (Q_L not used)", 100 * fr))
}

# Hidden-future check: change the held-out season's future and its ILI+ future.
n_obs <- 26
p_a <- predict_partial_curve(model, truth[1:n_obs], observed_ili_plus = ili_truth[1:n_obs], quiet = TRUE)
truth_mod <- truth; truth_mod[(n_obs + 1):52] <- truth_mod[(n_obs + 1):52] * 10
ili_mod <- ili_truth; ili_mod[(n_obs + 1):52] <- 0
p_b <- predict_partial_curve(model, truth_mod[1:n_obs], observed_ili_plus = ili_mod[1:n_obs], quiet = TRUE)
check(identical(p_a$forecast_original, p_b$forecast_original), "forecast unchanged when the hidden future is altered")
# Stronger: refit the training model with the held-out season's data altered.
sim_mod <- ili_mat; sim_mod[, heldout] <- sim_mod[, heldout] * 5
model_mod <- suppressWarnings(fit_curve_model(trainH, sim_mod[, setdiff(colnames(sim_mod), heldout)], time = sim$time))
check(identical(model_mod$scaling, model$scaling) && identical(model_mod$registration$template, model$registration$template),
      "training fit does not depend on the held-out season (scaling and template identical)")

# Fallbacks.
p_noili <- predict_partial_curve(model, truth[1:n_obs], quiet = TRUE)
check(!p_noili$diagnostics$ili$used_amp && !p_noili$diagnostics$ili$used_phase, "no current ILI+: NHSN-only prediction")
p_naili <- predict_partial_curve(model, truth[1:n_obs], observed_ili_plus = rep(NA_real_, n_obs), quiet = TRUE)
check(!p_naili$diagnostics$ili$used_amp && grepl("Fewer than 2", p_naili$diagnostics$ili$reason), "all-missing ILI+ prefix: graceful NHSN-only fallback")
model_small <- suppressWarnings(fit_curve_model(trainH, trainL[, c("2009-10", "2010-11", "2016-17", "2017-18")], time = sim$time, tune = FALSE))
check(is.null(model_small$transfer) && grepl("NHSN seasons", model_small$registration$template_source) &&
        any(grepl("falling back", model_small$notes)),"too little overlap: template fallback + transfer disabled with notes")
cat("  notes for small-overlap model:\n", paste0("   - ", model_small$notes, "\n"), sep = "")
p_early <- predict_partial_curve(model, truth[1:4], quiet = TRUE)
cat("  4-week prefix: phase method =", p_early$diagnostics$phase_method, "\n")
p_cont <- predict_partial_curve(model, truth[1:n_obs], continuity = "decay", quiet = TRUE)
check(abs(p_cont$forecast_combined[n_obs] - truth[n_obs]) < 1e-8, "combined forecast keeps observed prefix; 'decay' continuity option runs")

# ---------------------------------------------------------------------------
cat("\n== 4. Retrospective validation (all fitting inside folds) ==\n")
t0 <- Sys.time()
val_loso <- validate_model(sim$nhsn, sim$nhsn_seasons, sim$ili, sim$ili_seasons, scheme = "loso", fractions = time_fracts)
val_roll <- validate_model(sim$nhsn, sim$nhsn_seasons, sim$ili, sim$ili_seasons, scheme = "rolling", min_train = 4, fractions = time_fracts)
cat(sprintf("  validation time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
qh <- vapply(val_loso$folds, function(f) f$Q_H, numeric(1))
check(length(unique(round(qh, 6))) > 1, "Q_H recomputed per fold")
#' Round a validation summary for printing.
#'
#' Rounds every column except the first two (config and fraction in validate_model() summaries) to
#' 3 decimals.
#'
#' @param s  data.frame whose columns 3..ncol are numeric (e.g. val$summary from validate_model()).
#' @return The same data.frame with columns 3..ncol rounded to 3 decimals.
fmt <- function(s) { s[, -(1:2)] <- round(s[, -(1:2)], 3); s }
cat("\nLOSO summary (original NHSN scale; skill = 1 - RMSE_tail / baseline RMSE_tail):\n"); print(fmt(val_loso$summary), row.names = FALSE)
cat("\nRolling-origin summary:\n"); print(fmt(val_roll$summary), row.names = FALSE)
cmp <- rbind(compare_configs(val_loso, "nhsn_ili_current", "nhsn_only"),
             compare_configs(val_loso, "nhsn_ili_history", "nhsn_only"),
             compare_configs(val_loso, "nhsn_only", "hist_mean"),
             compare_configs(val_roll, "nhsn_ili_current", "nhsn_only"))
cmp$scheme <- c("loso", "loso", "loso", "rolling")
cat("\nPaired tail-RMSE comparisons (negative mean_diff = config_a better; p-values descriptive only, pairs not independent):\n")
print(cmp, row.names = FALSE)
write.csv(val_loso$metrics, file.path(out_dir, "validation_loso_metrics.csv"), row.names = FALSE)
write.csv(val_loso$summary, file.path(out_dir, "validation_loso_summary.csv"), row.names = FALSE)
write.csv(val_roll$summary, file.path(out_dir, "validation_rolling_summary.csv"), row.names = FALSE)
write.csv(cmp, file.path(out_dir, "validation_comparisons.csv"), row.names = FALSE)
plot_validation(val_loso, file.path(out_dir, "validation_loso.png"))
plot_validation(val_roll, file.path(out_dir, "validation_rolling.png"))
for (fr in time_fracts) plot_validation_forecasts(val_loso, file.path(out_dir, sprintf("validation_loso_forecasts_%02.0f.png", 100 * fr)), fr)

saveRDS(list(sim = sim, model = model, val_loso = val_loso[c("metrics", "summary")],
             val_roll = val_roll[c("metrics", "summary")], comparisons = cmp),
        file.path(out_dir, "simulation_results.rds"))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
