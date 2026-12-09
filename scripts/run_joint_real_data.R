# Joint vs separate phase-amplitude prediction on national NHSN + ILI+.
#   Rscript scripts/run_joint_real_data.R
# Uses the cached Delphi Epidata snapshot in data/ (refreshed when the API is
# reachable).  Outputs: output/joint_real_data/.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
out_dir <- file.path("output", "joint_real_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cores <- max(1, min(4, parallel::detectCores() - 1))

dat <- fetch_flu_data("data", refresh = TRUE)
cat("Data snapshot:", dat$downloaded_at, "\n")
rd <- prepare_real_data(dat, exclude_seasons = "2020-21")
bH <- rd$nhsn; bL <- rd$ili
cat("NHSN training seasons:", paste(bH$seasons, collapse = " "), "\n")
cat("ILI+ training seasons:", paste(bL$seasons, collapse = " "), "\n")

model <- fit_curve_model(bH$curves, bL$curves, phase_amp = "joint")
print(model)
cat("Raw phase-amplitude score correlations (n = 4 seasons):\n")
print(round(model$joint$prior$R_raw[model$joint$prior$idx_c, model$joint$prior$idx_xi, drop = FALSE], 2))

val <- validate_model(bH$curves, bH$seasons, bL$curves, bL$seasons, scheme = "loso",
                      phase_amp_modes = c("separate", "joint"), cores = cores)
#' Round a validation summary for printing.
#'
#' Rounds every column except the first two (config and fraction in validate_model() summaries) to
#' 3 decimals.
#'
#' @param s  data.frame whose columns 3..ncol are numeric (e.g. val$summary from validate_model()).
#' @return The same data.frame with columns 3..ncol rounded to 3 decimals.
fmt <- function(s) { s[, -(1:2)] <- round(s[, -(1:2)], 3); s }
cat("\nLOSO summary (3 NHSN training seasons per fold):\n"); print(fmt(val$summary), row.names = FALSE)
cmp <- rbind(compare_configs(val, "nhsn_only_joint", "nhsn_only"),
             compare_configs(val, "nhsn_ili_history_joint", "nhsn_ili_history"),
             compare_configs(val, "nhsn_ili_current_joint", "nhsn_ili_current"),
             compare_configs(val, "nhsn_only_joint", "hist_mean"))
cat("\nPaired tail-RMSE comparisons (negative mean_diff = config_a better):\n"); print(cmp, row.names = FALSE)
write.csv(val$summary, file.path(out_dir, "validation_loso_summary.csv"), row.names = FALSE)
write.csv(val$metrics, file.path(out_dir, "validation_loso_metrics.csv"), row.names = FALSE)
write.csv(cmp, file.path(out_dir, "joint_vs_separate_comparisons.csv"), row.names = FALSE)
plot_validation(val, file.path(out_dir, "validation_loso.png"))
for (fr in c(0.25, 0.5, 0.75)) plot_validation_forecasts(val, file.path(out_dir, sprintf("validation_loso_forecasts_%02.0f.png", 100 * fr)), fr)

# Current season, both modes.
current <- rd$current
if (!is.null(current)) {
  cur <- rd$nhsn_seasons_all[[current]]
  n_obs <- nrow(cur)
  grid_time <- (seq_len(n_obs) - 1) / 51
  cur_ili <- rd$ili_seasons_all[[current]]
  ili_obs <- if (!is.null(cur_ili)) cur_ili$value[seq_len(min(nrow(cur_ili), n_obs))]
  preds <- lapply(c(separate = "separate", joint = "joint"), function(mode)
    predict_partial_curve(model, cur$value, observed_ili_plus = ili_obs, observed_time = grid_time,
                          observed_ili_time = if (!is.null(ili_obs)) grid_time[seq_along(ili_obs)],
                          phase_amp = mode, quiet = TRUE))
  for (mode in names(preds)) {
    p <- preds[[mode]]
    cat(sprintf("\n%s forecast for %s (%d weeks observed): peak %.0f at week %d\n", mode, current, n_obs,
                max(p$forecast_original), which.max(p$forecast_original)))
    cat("  method:", p$diagnostics$phase_method, "\n")
    if (length(p$warnings)) cat(paste0("  warning: ", p$warnings, "\n"), sep = "")
  }
  fc <- data.frame(week = 1:52, date = cur$date[1] + 7 * (0:51), observed = c(cur$value, rep(NA, 52 - n_obs)),
                   separate = preds$separate$forecast_original, joint = preds$joint$forecast_original)
  write.csv(fc, file.path(out_dir, sprintf("forecast_%s_joint_vs_separate.csv", current)), row.names = FALSE)
  plot_forecast(preds$joint, file.path(out_dir, sprintf("forecast_%s_joint.png", current)),
                extra = list(separate = preds$separate$forecast_original),
                main = sprintf("NHSN %s, joint vs separate (%d weeks observed)", current, n_obs))
}
saveRDS(list(model = model, validation = val[c("metrics", "summary")], comparisons = cmp),
        file.path(out_dir, "joint_real_data_results.rds"))
