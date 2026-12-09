# Pooled variant of run_real_data.R: national NHSN forecasts whose SHAPE is
# learned from every available curve, treated identically (no hierarchy):
#   NHSN : nation + all 50 states + DC   (seasons from 2022-23)
#   ILI+ : nation + all 50 states + DC   (all complete seasons; clinical-lab
#          data start in 2016-10, so 2017-18 onward)
# Each source x geography set is divided by its own Q95, and all scaled curves
# share one template, one amplitude FPCA and one phase PCA (R/pooled.R).  The
# SIZE of the national epidemic comes only from national NHSN: its own Q95 and
# the amplitude scores fitted to the national prefix.  Current-season ILI+ is
# not used for prediction.
#   Rscript scripts/run_real_data_pooled.R
# Outputs: output/real_data_pooled/.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
out_dir <- file.path("output", "real_data_pooled")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cores <- max(1, min(4, parallel::detectCores() - 1))

exclude_seasons <- c("2020-21")   # COVID-disrupted season (edit as needed)
target <- "nhsn:nation"
states <- c(tolower(state.abb), "dc")
# Clinical-lab (pct_positive) data for New York exist only as ny_minus_nyc.
ili_states <- sub("^ny$", "ny_minus_nyc", states)

nat <- fetch_flu_data("data", refresh = TRUE)
st_h <- fetch_state_nhsn(states, "data", refresh = TRUE)
st_l <- fetch_state_ili_plus(ili_states, "data", refresh = TRUE)
cat("Data snapshot:", nat$downloaded_at, "\n")
# NHSN reporting before the 2022-23 season was voluntary/partial; ILI+ is not restricted.
gH <- build_geo_matrices(c(list(nation = nat$nhsn[, c("date", "value")]), st_h), first_season = "2022-23",
                         exclude_seasons = exclude_seasons)
gL <- build_geo_matrices(c(list(nation = nat$ili_plus[, c("date", "value")]), st_l), first_season = "0000",
                         exclude_seasons = exclude_seasons)
curve_sets <- c(stats::setNames(gH$curves, paste0("nhsn:", names(gH$curves))),
                stats::setNames(gL$curves, paste0("ili:", names(gL$curves))))
cat(sprintf("Curve sets: %d NHSN (%d curves), %d ILI+ (%d curves)\n",
            length(gH$curves), sum(vapply(gH$curves, ncol, integer(1))),
            length(gL$curves), sum(vapply(gL$curves, ncol, integer(1)))))
cat("National NHSN training seasons:", paste(colnames(curve_sets[[target]]), collapse = " "), "\n")
cat("National ILI+ training seasons:", paste(colnames(curve_sets[["ili:nation"]]), collapse = " "), "\n")

# ---- Fit on all complete seasons ----
pm <- fit_pooled_model(curve_sets, target = target)
print(pm)
write.csv(pm$sample_sizes, file.path(out_dir, "curve_sets.csv"), row.names = FALSE)
plot_pooled_registration(pm, file.path(out_dir, "registration_diagnostics.png"))
plot_components(list(t01 = pm$t01, nhsn = list(amp = pm$amp, phase = pm$phase)), file.path(out_dir, "components_pooled.png"), "nhsn")

# ---- Validation (held-out season removed from every curve set) ----
#   pooled_all   all NHSN + ILI+ curves      pooled_nhsn  NHSN nation + states only
#   target_only  base model, national NHSN only (as run_real_data.R without ILI+)
fmt <- function(d) { num <- vapply(d, is.numeric, logical(1)); d[num] <- lapply(d[num], round, 3); d }
vals <- list(loso = validate_pooled(curve_sets, target, scheme = "loso", cores = cores),
             rolling = validate_pooled(curve_sets, target, scheme = "rolling", min_train_seasons = 2, cores = cores))
for (v in vals) {
  cmp <- rbind(compare_pooled(v, "pooled_all", "target_only"), compare_pooled(v, "pooled_nhsn", "target_only"),
               compare_pooled(v, "pooled_all", "pooled_nhsn"), compare_pooled(v, "pooled_all", "hist_mean"))
  cat(sprintf("\n--- %s: mean errors by config (original NHSN scale; rel = / season peak) ---\n", v$scheme))
  print(fmt(v$summary), row.names = FALSE)
  cat(sprintf("\n--- %s: paired comparisons on relative tail RMSE (negative = config_a better) ---\n", v$scheme))
  print(fmt(cmp), row.names = FALSE)
  cat(sprintf("\n--- %s: tuned penalties per fold ---\n", v$scheme))
  for (s in names(v$folds)) { cat(" held out", s, "\n"); print(v$folds[[s]]$lambdas) }
  write.csv(v$metrics, file.path(out_dir, sprintf("validation_%s_metrics.csv", v$scheme)), row.names = FALSE)
  write.csv(v$summary, file.path(out_dir, sprintf("validation_%s_summary.csv", v$scheme)), row.names = FALSE)
  write.csv(cmp, file.path(out_dir, sprintf("validation_%s_comparisons.csv", v$scheme)), row.names = FALSE)
  plot_pooled_validation(v, file.path(out_dir, sprintf("validation_%s.png", v$scheme)))
  for (fr in c(seq(0.05, 0.23, by = 0.02), 0.25, 0.5, 0.75)) {
    plot_pooled_validation_forecasts(v, file.path(out_dir, sprintf("validation_%s_forecasts_%02.0f.png", v$scheme, 100 * fr)), fr)
  }
}

# ---- Current (in-progress) national season ----
cur <- gH$current$nation
if (!is.null(cur)) {
  current <- cur$season[1]
  n_obs <- nrow(cur)
  grid_time <- (seq_len(n_obs) - 1) / 51          # weeks 1..n_obs on the 52-point season grid
  pred <- predict_pooled(pm, cur$value, observed_time = grid_time)
  base <- fit_curve_model(curve_sets[[target]])
  pred_base <- predict_partial_curve(base, cur$value, observed_time = grid_time, quiet = TRUE)
  cat(sprintf("\nForecast for %s from %d observed weeks:\n", current, n_obs))
  cat("  phase:", pred$diagnostics$phase_method, "\n")
  if (length(pred$warnings)) cat("  warnings:", paste(pred$warnings, collapse = " | "), "\n")
  cat(sprintf("  pooled peak %.0f (week %d) | national-only peak %.0f (week %d)\n",
              max(pred$forecast_original), which.max(pred$forecast_original),
              max(pred_base$forecast_original), which.max(pred_base$forecast_original)))
  fc <- data.frame(week = 1:52, date = cur$date[1] + 7 * (0:51), observed = c(cur$value, rep(NA, 52 - n_obs)),
                   forecast_pooled = pred$forecast_original, forecast_pooled_combined = pred$forecast_combined,
                   forecast_national_only = pred_base$forecast_original)
  write.csv(fc, file.path(out_dir, sprintf("forecast_%s.csv", current)), row.names = FALSE)
  plot_forecast(pred, file.path(out_dir, sprintf("forecast_%s.png", current)),
                extra = list(`national-only model` = pred_base$forecast_original),
                main = sprintf("NHSN %s pooled-shape forecast (%d weeks observed)", current, n_obs))
}
saveRDS(list(model = pm, validation = lapply(vals, `[`, c("metrics", "summary", "folds"))),
        file.path(out_dir, "real_data_pooled_results.rds"))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
