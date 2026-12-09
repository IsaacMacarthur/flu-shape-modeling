# Joint vs separate phase-amplitude prediction on simulated data.
#   Rscript scripts/run_joint_simulation.R          (from anywhere)
#   Rscript scripts/run_joint_simulation.R scaled   (original simulator; see run_simulation.R)
# Outputs: output/fixed_joint_simulation/<scenario>/ (default, independent off-season
# floor) or output/joint_simulation/<scenario>/ ("scaled": original simulator, whose
# early weeks leak the season intensity), *.png, *.csv and a console log.
#
# Two scenarios:
#   independent  - exactly the data of run_simulation.R (seed 2026): latent
#                  timing and intensity are independent.
#   correlated   - same generator with rho_phase_amp = 0.6 (later seasons are
#                  larger), where a joint prior has something to learn.
# The same checks as run_simulation.R are applied to the joint option, then
# LOSO and rolling-origin validation compare every configuration under both
# phase_amp modes, with all fitting inside folds.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
cores <- max(1, min(6, parallel::detectCores() - 1))
baseline <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(baseline)) baseline <- "independent"
baseline <- match.arg(baseline, c("independent", "scaled"))
prefix <- if (baseline == "independent") "fixed_" else ""
cat("Simulator baseline:", baseline, "\n")
root <- file.path("output", paste0(prefix, "joint_simulation"))
dir.create(root, recursive = TRUE, showWarnings = FALSE)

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
#' Round a validation summary for printing.
#'
#' Rounds every column except the first two (config and fraction in validate_model() summaries) to
#' 3 decimals.
#'
#' @param s  data.frame whose columns 3..ncol are numeric (e.g. val$summary from validate_model()).
#' @return The same data.frame with columns 3..ncol rounded to 3 decimals.
fmt <- function(s) { s[, -(1:2)] <- round(s[, -(1:2)], 3); s }

scenarios <- list(independent = list(rho = 0), correlated = list(rho = 0.6))
overall <- list()

for (sc in names(scenarios)) {
  cat(sprintf("\n################ Scenario: %s (rho_phase_amp = %g) ################\n", sc, scenarios[[sc]]$rho))
  out_dir <- file.path(root, sc)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sim <- simulate_flu_data(n_ili = 16, n_nhsn = 8, M = 52, seed = 2026, rho_phase_amp = scenarios[[sc]]$rho, baseline = baseline)
  pars <- sim$truth$params
  cat(sprintf("true cor(timing d1_H, intensity A_H) over NHSN seasons = %.2f\n",
              cor(pars$d1_H, pars$A_H, use = "complete.obs")))

  # ---------------------------------------------------------------------------
  cat("\n== 1. Fit (joint option) on all but the last NHSN season ==\n")
  heldout <- tail(sim$nhsn_seasons, 1)
  trainH <- sim$nhsn[, setdiff(sim$nhsn_seasons, heldout)]
  trainL <- sim$ili[, setdiff(sim$ili_seasons, heldout)]
  model_j <- suppressWarnings(fit_curve_model(trainH, trainL, time = sim$time, phase_amp = "joint"))
  model_s <- suppressWarnings(fit_curve_model(trainH, trainL, time = sim$time))
  print(model_j)
  cat("Raw phase-amplitude score correlations (before shrinkage):\n")
  print(round(model_j$joint$prior$R_raw[model_j$joint$prior$idx_c, model_j$joint$prior$idx_xi, drop = FALSE], 2))
  cat(sprintf("Schafer-Strimmer shrinkage alpha = %.2f; joint lambda = %g\n",
              model_j$joint$prior$alpha, model_j$joint$tuning$lambda))
  check(min(eigen(model_j$joint$prior$R, only.values = TRUE)$values) > 0, "shrunk joint correlation matrix is positive definite")

  # ---------------------------------------------------------------------------
  cat("\n== 2. Checks on the joint option ==\n")
  truth <- sim$nhsn[, heldout]
  ili_truth <- sim$ili[, heldout]
  n_obs <- 26
  p_def <- predict_partial_curve(model_s, truth[1:n_obs], observed_ili_plus = ili_truth[1:n_obs], quiet = TRUE)
  p_sep <- predict_partial_curve(model_j, truth[1:n_obs], observed_ili_plus = ili_truth[1:n_obs], phase_amp = "separate", quiet = TRUE)
  check(identical(p_def$forecast_original, p_sep$forecast_original),
        "separate predictions are unchanged by fitting the joint option (original model not overwritten)")
  p_j <- predict_partial_curve(model_j, truth[1:n_obs], observed_ili_plus = ili_truth[1:n_obs], quiet = TRUE)
  check(p_j$diagnostics$phase_amp == "joint", "joint-fitted model predicts jointly by default")
  check(isTRUE(all.equal(p_j$forecast_original, model_j$scaling$Q_H * p_j$forecast_normalized)),
        "joint: original-scale forecast = Q_H x normalised forecast")
  check(all(diff(p_j$warp) > 0) && p_j$warp[1] == 0 && abs(p_j$warp[52] - 1) < 1e-12, "joint: predicted warp is monotone with exact endpoints")
  tm <- truth; tm[(n_obs + 1):52] <- tm[(n_obs + 1):52] * 10
  im <- ili_truth; im[(n_obs + 1):52] <- 0
  p_j2 <- predict_partial_curve(model_j, tm[1:n_obs], observed_ili_plus = im[1:n_obs], quiet = TRUE)
  check(identical(p_j$forecast_original, p_j2$forecast_original), "joint: forecast unchanged when the hidden future is altered")
  p_noili <- predict_partial_curve(model_j, truth[1:n_obs], quiet = TRUE)
  check(!p_noili$diagnostics$ili$used_amp && !p_noili$diagnostics$ili$used_phase, "joint: no current ILI+ -> NHSN-only prior")
  p_na <- predict_partial_curve(model_j, truth[1:n_obs], observed_ili_plus = rep(NA_real_, n_obs), quiet = TRUE)
  check(grepl("Fewer than 2", p_na$diagnostics$ili$reason), "joint: all-missing ILI+ prefix falls back gracefully")
  p_early <- predict_partial_curve(model_j, truth[1:4], quiet = TRUE)
  check(all(is.finite(p_early$forecast_original)), sprintf("joint: 4-week prefix runs (%s)", p_early$diagnostics$phase_method))
  check(inherits(try(predict_partial_curve(model_s, truth[1:10], phase_amp = "joint", quiet = TRUE), silent = TRUE), "try-error"),
        "joint prediction from a separate-only model is refused with an error")

  # ---------------------------------------------------------------------------
  cat("\n== 3. Held-out season, separate vs joint (tail RMSE) ==\n")
  ex <- list()
  for (fr in c(0.25, 0.5, 0.75)) {
    n <- floor(fr * 52); ti <- (n + 1):52
    for (mode in c("separate", "joint")) for (ili in c(FALSE, TRUE)) {
      p <- predict_partial_curve(model_j, truth[1:n], observed_ili_plus = if (ili) ili_truth[1:n], phase_amp = mode, quiet = TRUE)
      ex[[length(ex) + 1]] <- data.frame(fraction = fr, mode = mode, ili_current = ili,
                                         rmse_tail = rmse(p$forecast_original[ti], truth[ti]))
      if (ili) assign(paste0("p_", mode), p)
    }
    plot_forecast(p_joint, file.path(out_dir, sprintf("forecast_%s_%02.0f_joint.png", heldout, 100 * fr)), truth = truth,
                  extra = list(separate = p_separate$forecast_original),
                  main = sprintf("%s: held-out %s, %.0f%% observed (joint, +ILI+)", sc, heldout, 100 * fr))
  }
  ex <- do.call(rbind, ex)
  print(stats::reshape(ex, idvar = c("fraction", "ili_current"), timevar = "mode", direction = "wide"), row.names = FALSE)

  # ---------------------------------------------------------------------------
  cat("\n== 4. Retrospective validation, both modes (all fitting inside folds) ==\n")
  t0 <- Sys.time()
  val_loso <- validate_model(sim$nhsn, sim$nhsn_seasons, sim$ili, sim$ili_seasons, scheme = "loso",
                             phase_amp_modes = c("separate", "joint"), cores = cores)
  val_roll <- validate_model(sim$nhsn, sim$nhsn_seasons, sim$ili, sim$ili_seasons, scheme = "rolling", min_train = 4,
                             phase_amp_modes = c("separate", "joint"), cores = cores)
  cat(sprintf("validation time: %.1f min on %d workers\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), cores))
  cat("joint shrinkage alpha per LOSO fold:", round(vapply(val_loso$folds, function(f) f$joint_alpha, numeric(1)), 2), "\n")
  cat("\nLOSO summary:\n"); print(fmt(val_loso$summary), row.names = FALSE)
  cat("\nRolling-origin summary:\n"); print(fmt(val_roll$summary), row.names = FALSE)
  cmp <- do.call(rbind, lapply(list(val_loso, val_roll), function(v) {
    r <- rbind(compare_configs(v, "nhsn_only_joint", "nhsn_only"),
               compare_configs(v, "nhsn_ili_history_joint", "nhsn_ili_history"),
               compare_configs(v, "nhsn_ili_current_joint", "nhsn_ili_current"),
               compare_configs(v, "nhsn_only_joint", "hist_mean"))
    r$scheme <- v$scheme
    r
  }))
  cat("\nPaired tail-RMSE comparisons, joint vs separate (negative mean_diff = joint better; p descriptive only):\n")
  print(cmp, row.names = FALSE)
  write.csv(val_loso$metrics, file.path(out_dir, "validation_loso_metrics.csv"), row.names = FALSE)
  write.csv(val_loso$summary, file.path(out_dir, "validation_loso_summary.csv"), row.names = FALSE)
  write.csv(val_roll$metrics, file.path(out_dir, "validation_rolling_metrics.csv"), row.names = FALSE)
  write.csv(val_roll$summary, file.path(out_dir, "validation_rolling_summary.csv"), row.names = FALSE)
  write.csv(cmp, file.path(out_dir, "joint_vs_separate_comparisons.csv"), row.names = FALSE)
  write.csv(ex, file.path(out_dir, "heldout_example.csv"), row.names = FALSE)
  plot_validation(val_loso, file.path(out_dir, "validation_loso.png"))
  plot_validation(val_roll, file.path(out_dir, "validation_rolling.png"))
  for (fr in c(0.25, 0.5, 0.75)) plot_validation_forecasts(val_loso, file.path(out_dir, sprintf("validation_loso_forecasts_%02.0f.png", 100 * fr)), fr)
  overall[[sc]] <- cbind(scenario = sc, cmp)
  saveRDS(list(model_joint = model_j, val_loso = val_loso[c("metrics", "summary")],
               val_roll = val_roll[c("metrics", "summary")], comparisons = cmp, example = ex),
          file.path(out_dir, "joint_simulation_results.rds"))
}

cat("\n################ Overall: joint vs separate ################\n")
overall <- do.call(rbind, overall)
print(overall, row.names = FALSE)
write.csv(overall, file.path(root, "joint_vs_separate_all.csv"), row.names = FALSE)
cat("\nDone. Outputs in", normalizePath(root), "\n")
