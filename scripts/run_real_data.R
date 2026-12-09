# Apply the model to national NHSN and ILI+ data from the Delphi Epidata API.
#   Rscript scripts/run_real_data.R
# Run run_simulation.R first; this script assumes the workflow has been
# verified on simulated data.
#
# Data (same sources as shape_testing_for_flu.Rmd):
#   NHSN : nhsn / confirmed_admissions_flu_ew (nation)
#   ILI+ : fluview_ilinet ili  x  fluview_resp_lab_clinical pct_positive / 100
# Seasons run from the first week dated on/after 1 September through August,
# giving 52 or 53 weekly values; build_season_matrix() resamples them to a
# 52-point grid and keeps the week/date map.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
out_dir <- file.path("output", "real_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

exclude_seasons <- c("2020-21")   # COVID-disrupted season (edit as needed)
min_weeks_complete <- 52

# Downloads via epidatr and caches to data/*.csv; falls back to the cache
# offline (set refresh = FALSE to always use the cached snapshot).
dat <- fetch_flu_data("data", refresh = TRUE)
cat("Data snapshot:", dat$downloaded_at, "\n")
nhsn_s <- split_seasons(dat$nhsn)
ili_s <- split_seasons(dat$ili_plus)

#' Keep only complete seasons.
#'
#' Complete seasons -> training; the latest NHSN season, if incomplete, is the forecast target.
#' A season is complete if it has at least min_weeks_complete rows (global, 52) and no NA value.
#'
#' @param s  Named list of season data.frames (from split_seasons()) with a `value` column.
#' @return Named sub-list of s containing only the complete seasons.
complete <- function(s) Filter(function(d) nrow(d) >= min_weeks_complete && !anyNA(d$value), s)
nhsn_hist <- complete(nhsn_s)
ili_hist <- complete(ili_s)
nhsn_hist <- nhsn_hist[setdiff(names(nhsn_hist), exclude_seasons)]
ili_hist <- ili_hist[setdiff(names(ili_hist), exclude_seasons)]
# NHSN reporting before the 2022-23 season was voluntary/partial.
nhsn_hist <- nhsn_hist[names(nhsn_hist) >= "2022-23"]

bH <- build_season_matrix(lapply(nhsn_hist, `[[`, "value"), lapply(nhsn_hist, `[[`, "date"))
bL <- build_season_matrix(lapply(ili_hist, `[[`, "value"), lapply(ili_hist, `[[`, "date"))
cat("NHSN training seasons:", paste(bH$seasons, collapse = " "), "\n")
cat("ILI+ training seasons:", paste(bL$seasons, collapse = " "), "\n")
cat("Overlap:", paste(intersect(bH$seasons, bL$seasons), collapse = " "), "\n")

model <- fit_curve_model(bH$curves, bL$curves, date_maps = list(nhsn = bH$date_map, ili = bL$date_map))
print(model)
print(model$sample_sizes)
plot_registration(model, file.path(out_dir, "registration_diagnostics.png"))
plot_components(model, file.path(out_dir, "components_nhsn.png"), "nhsn")
plot_components(model, file.path(out_dir, "components_ili.png"), "ili")
time_fracts <- seq(0.05, 0.25, by = 0.02)
# Retrospective validation.  With few NHSN seasons LOSO folds are small, and
# the ILI+ transfer (needs >= 4 overlapping training seasons) cannot be
# learned inside folds; results are reported as-is.
val <- validate_model(bH$curves, bH$seasons, bL$curves, bL$seasons, scheme = "loso", fractions = time_fracts)
print(val$summary, row.names = FALSE)
write.csv(val$summary, file.path(out_dir, "validation_loso_summary.csv"), row.names = FALSE)
write.csv(val$metrics, file.path(out_dir, "validation_loso_metrics.csv"), row.names = FALSE)
plot_validation(val, file.path(out_dir, "validation_loso.png"))
for (fr in time_fracts) plot_validation_forecasts(val, file.path(out_dir, sprintf("validation_loso_forecasts_%02.0f.png", 100 * fr)), fr)

# Forecast the current (in-progress) season: the latest season only if it has
# fewer than 52 weeks, is not excluded, and has >= 2 observed weeks.
current <- current_season_label(nhsn_s, min_weeks_complete, exclude_seasons)
if (!is.null(current)) {
  cur <- nhsn_s[[current]]
  n_obs <- nrow(cur)
  grid_time <- (seq_len(n_obs) - 1) / 51          # weeks 1..n_obs on the 52-point season grid
  cur_ili <- ili_s[[current]]
  ili_obs <- if (!is.null(cur_ili)) cur_ili$value[seq_len(min(nrow(cur_ili), n_obs))]
  pred <- predict_partial_curve(model, cur$value, observed_ili_plus = ili_obs,
                                observed_time = grid_time,
                                observed_ili_time = if (!is.null(ili_obs)) grid_time[seq_along(ili_obs)])
  cat(sprintf("\nForecast for %s from %d observed weeks:\n", current, n_obs))
  cat("  phase:", pred$diagnostics$phase_method, "\n  ILI+:", pred$diagnostics$ili$reason, "\n")
  week_dates <- cur$date[1] + 7 * (0:51)
  fc <- data.frame(week = 1:52, date = week_dates, observed = c(cur$value, rep(NA, 52 - n_obs)),
                   forecast = pred$forecast_original, forecast_combined = pred$forecast_combined)
  write.csv(fc, file.path(out_dir, sprintf("forecast_%s.csv", current)), row.names = FALSE)
  plot_forecast(pred, file.path(out_dir, sprintf("forecast_%s.png", current)),
                main = sprintf("NHSN %s forecast (%d weeks observed)", current, n_obs))
}
saveRDS(list(model = model, validation = val[c("metrics", "summary")]), file.path(out_dir, "real_data_results.rds"))
