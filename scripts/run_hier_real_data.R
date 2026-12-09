# Extension 2: hierarchical national + state NHSN model on real data.
#   Rscript scripts/run_hier_real_data.R
# States were chosen for NHSN data quality (no missing or zero weeks since
# 2022-09, low week-to-week noise, high volume; see README).  Edit `states`
# to change them.  Data are cached in data/ (offline re-runs use the cache).
# Outputs: output/hier_real_data/.
# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
out_dir <- file.path("output", "hier_real_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cores <- max(1, min(4, parallel::detectCores() - 1))
states <- tolower(state.abb)

nat <- fetch_flu_data("data", refresh = TRUE)
st <- fetch_state_nhsn(states, "data", refresh = TRUE)
cat("Data snapshot:", nat$downloaded_at, "\n")
series <- c(list(nation = nat$nhsn[, c("date", "value")]), st[states])
gm <- build_geo_matrices(series, first_season = "2022-23", allow_missing = T)
for (g in names(gm$curves)) cat(sprintf("%-7s complete seasons: %s\n", g, paste(colnames(gm$curves[[g]]), collapse = " ")))

# Data-quality table for the chosen geographies.
dq <- do.call(rbind, lapply(names(series), function(g) {
  d <- series[[g]][series[[g]]$date >= as.Date("2022-09-01"), ]
  data.frame(geo = g, weeks = nrow(d), missing = sum(is.na(d$value)), zeros = sum(d$value == 0, na.rm = TRUE),
             median_season_peak = median(apply(gm$curves[[g]], 2, max)))
}))
print(dq, row.names = FALSE)
write.csv(dq, file.path(out_dir, "data_quality.csv"), row.names = FALSE)

# ---- Fit on all complete seasons ----
hm <- fit_hierarchical_model(gm$curves, phase_amp = "joint")
print(hm)
plot_hier_registration(hm, file.path(out_dir, "hier_registration.png"))
plot_components(list(t01 = hm$t01, nhsn = list(amp = hm$amp, phase = hm$phase)), file.path(out_dir, "hier_components.png"), "nhsn")

# ---- Validation ----
val_loso <- validate_hierarchical(gm$curves, scheme = "loso", cores = cores, fractions = c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75))
val_roll <- validate_hierarchical(gm$curves, scheme = "rolling", min_train_seasons = 2, cores = cores, fractions = c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75))
#' Round all numeric columns of a data.frame for printing.
#'
#' Used for hierarchical validation tables (group summaries, wide per-geography tables, comparisons).
#'
#' @param d  data.frame (any mix of column types).
#' @return The same data.frame with every numeric column rounded to 3 decimals; others unchanged.
fmt <- function(d) { num <- vapply(d, is.numeric, logical(1)); d[num] <- lapply(d[num], round, 3); d }
st_g <- intersect(states, names(gm$curves))
for (v in list(val_loso, val_roll)) {
  grp <- rbind(summarise_hier_group(v, "nation", "nation"), summarise_hier_group(v, st_g, "states (pooled)"))
  cmp <- rbind(
    compare_hier(v, "hier_sep", "geo_only_sep", "nation", "nation"),
    compare_hier(v, "hier_joint", "geo_only_joint", "nation", "nation"),
    compare_hier(v, "hier_joint", "hier_sep", "nation", "nation"),
    compare_hier(v, "hier_sep", "hist_mean", "nation", "nation"),
    compare_hier(v, "hier_joint", "hist_mean", "nation", "nation"),
    compare_hier(v, "hier_sep", "geo_only_sep", st_g, "states"),
    compare_hier(v, "hier_joint", "geo_only_joint", st_g, "states"),
    compare_hier(v, "hier_joint", "hier_sep", st_g, "states"),
    compare_hier(v, "hier_sep", "hist_mean", st_g, "states"),
    compare_hier(v, "hier_joint", "hist_mean", st_g, "states"))
  cat(sprintf("\n--- %s: mean relative tail RMSE (tail RMSE / season peak) ---\n", v$scheme)); print(fmt(grp), row.names = FALSE)
  w <- stats::reshape(v$summary[, c("geo", "config", "fraction", "rmse_tail")], idvar = c("geo", "config"),
                      timevar = "fraction", direction = "wide")
  cat(sprintf("\n--- %s: per-geography mean tail RMSE ---\n", v$scheme)); print(fmt(w[order(w$geo, w$config), ]), row.names = FALSE)
  cat(sprintf("\n--- %s: paired comparisons (negative = config_a better) ---\n", v$scheme)); print(fmt(cmp), row.names = FALSE)
  write.csv(v$metrics, file.path(out_dir, sprintf("validation_%s_metrics.csv", v$scheme)), row.names = FALSE)
  write.csv(v$summary, file.path(out_dir, sprintf("validation_%s_summary.csv", v$scheme)), row.names = FALSE)
  write.csv(grp, file.path(out_dir, sprintf("validation_%s_groups.csv", v$scheme)), row.names = FALSE)
  write.csv(cmp, file.path(out_dir, sprintf("validation_%s_comparisons.csv", v$scheme)), row.names = FALSE)
  plot_hier_validation(v, file.path(out_dir, sprintf("validation_%s.png", v$scheme)))
}
for (fr in c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75)) plot_hier_validation_forecasts(val_loso, file.path(out_dir, sprintf("validation_loso_2024-25_%02.0f.png", 100 * fr)), "2024-25", fr)

# ---- Current season, every geography ----
fcs <- list(); tab <- list()
for (g in names(gm$current)) {
  if (!g %in% hm$geos) next
  cur <- gm$current[[g]]
  n_obs <- nrow(cur); gt <- (seq_len(n_obs) - 1) / 51
  ps <- predict_hierarchical(hm, g, cur$value, observed_time = gt, phase_amp = "separate", quiet = TRUE)
  pj <- predict_hierarchical(hm, g, cur$value, observed_time = gt, phase_amp = "joint", quiet = TRUE)
  fcs[[g]] <- list(sep = ps, joint = pj, observed = cur$value, hist_mean = rowMeans(hm$data$original[[g]]))
  tab[[g]] <- data.frame(geo = g, weeks_observed = n_obs, last_observed = tail(cur$value, 1),
                         sep_peak = round(max(ps$forecast_original)), sep_peak_week = which.max(ps$forecast_original),
                         joint_peak = round(max(pj$forecast_original)), joint_peak_week = which.max(pj$forecast_original),
                         n_warnings_sep = length(ps$warnings), n_warnings_joint = length(pj$warnings))
  write.csv(data.frame(week = 1:52, date = cur$date[1] + 7 * (0:51), observed = c(cur$value, rep(NA, 52 - n_obs)),
                       hier_separate = ps$forecast_original, hier_joint = pj$forecast_original),
            file.path(out_dir, sprintf("forecast_current_%s.csv", g)), row.names = FALSE)
}
if (length(fcs)) {
  tab <- do.call(rbind, tab)
  cat("\n--- Current-season forecasts ---\n"); print(tab, row.names = FALSE)
  write.csv(tab, file.path(out_dir, "forecast_current_summary.csv"), row.names = FALSE)
  plot_hier_current(fcs, file.path(out_dir, "forecast_current.png"), "current season")
  for (g in names(fcs)) if (length(fcs[[g]]$joint$warnings)) cat(sprintf("  %s joint warnings: %s\n", g, paste(fcs[[g]]$joint$warnings, collapse = " | ")))
}
saveRDS(list(model = hm, val_loso = val_loso[c("metrics", "summary", "folds")], val_roll = val_roll[c("metrics", "summary", "folds")],
             current = tab), file.path(out_dir, "hier_real_data_results.rds"))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
