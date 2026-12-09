# Export LOSO forecast trajectories for the interactive trajectory explorer.
#   Rscript scripts/export_trajectory_explorer.R [run_dir[@config_regex] ...]
# Defaults: output/bayes_pooled_ka4, output/bayes_pooled_ar1 and the ar_lds_pool configs of the
# adaptive-sampler runs output/bayes_pooled_ar_lds_pool_{nhsn,all}_adaptive (each run needs a
# validation_raw.rds with theta draws and full models); forecasts from all runs are merged (config names
# must not clash).  An argument "run_dir@regex" keeps only the configs matching regex.
#
# Trajectories are rebuilt from the stored theta draws with bayes_trajectories() (shape curves exact;
# observation noise redrawn with each forecast's stored seed; AR(1) trajectories are conditioned on the
# observed prefix).  Output in output/trajectory_explorer/:
#   traj_<season>.json             season meta: truth, week dates, config list
#   traj_<season>__<config>.json   per forecast (keyed by weeks observed): the first n_traj full
#                                  trajectories for weeks n_obs+1..52 ("noise"), the same draws' fitted
#                                  season shapes for all 52 weeks ("shape"), MCMC min ESS, and WIS vs the
#                                  flat baseline.
# Files are split per model so the page loads only what it shows.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
run_specs <- if (length(args)) args else c(file.path("output", c("bayes_pooled_ka4", "bayes_pooled_ar1")),
                                           "output/bayes_pooled_ar_lds_pool_nhsn_adaptive@ar_lds_pool$",
                                           "output/bayes_pooled_ar_lds_pool_all_adaptive@ar_lds_pool$")
run_dirs <- sub("@.*$", "", run_specs)
run_pats <- ifelse(grepl("@", run_specs), sub("^[^@]*@", "", run_specs), ".")
out_dir <- file.path("output", "trajectory_explorer")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(out_dir, pattern = "^traj_.*\\.json$", full.names = TRUE))   # drop stale files
n_traj <- 100

runs <- lapply(run_dirs, function(d) {
  v <- readRDS(file.path(d, "validation_raw.rds"))$loso
  if (is.null(v$forecasts[[1]]$theta)) stop(d, "/validation_raw.rds has no theta draws; rerun scripts/run_bayes_pooled.R.")
  v
})

# Week-ending dates of each season's 52-week grid (cached data; no download).
nat <- fetch_flu_data("data", refresh = FALSE)
gH <- suppressWarnings(build_geo_matrices(list(nation = nat$nhsn[, c("date", "value")]),
                                          first_season = "2022-23", exclude_seasons = "2020-21"))
dm <- gH$date_maps$nation

total <- 0
for (s in names(runs[[1]]$truth)) {
  truth <- runs[[1]]$truth[[s]]
  d <- dm[[s]]
  dates <- if (!is.null(d)) format(as.Date(d$date[order(d$grid_index)])[seq_along(truth)]) else NULL
  by_cfg <- list()
  for (ri in seq_along(runs)) {
    v <- runs[[ri]]
    sc <- v$scores; dg <- v$diagnostics
    wis_of <- function(n, cfg) mean(sc$wis[sc$heldout == s & sc$n_obs == n & sc$config == cfg])
    keys <- grep(paste0("^", s, "@"), names(v$forecasts), value = TRUE)
    for (k in keys[grepl(run_pats[ri], sub("^.*@", "", keys))]) {
      fc <- v$forecasts[[k]]
      cfg <- sub("^.*@", "", k)
      if (!is.null(by_cfg[[cfg]][[as.character(fc$n_obs)]])) stop("Config ", cfg, " appears in more than one run.")
      bm <- v$models[[s]][[fc$pool]]
      tr <- bayes_trajectories(bm, fc$theta[seq_len(n_traj), , drop = FALSE], fc$likelihood, seed = fc$seed,
                               observed = truth[seq_len(fc$n_obs)])
      wk <- (fc$n_obs + 1):length(truth)
      ess <- dg$min_ess[dg$heldout == s & dg$n_obs == fc$n_obs & dg$config == cfg]
      by_cfg[[cfg]][[as.character(fc$n_obs)]] <- list(
        n_obs = fc$n_obs,
        noise = round(tr$trajectories[, wk, drop = FALSE]),
        shape = round(tr$mean_curves),
        min_ess = round(ess, 1),
        wis = round(wis_of(fc$n_obs, cfg)),
        wis_base = round(wis_of(fc$n_obs, "flusight_baseline")))
    }
  }
  meta <- list(season = s, truth = round(truth), dates = dates, configs = names(by_cfg))
  jsonlite::write_json(meta, file.path(out_dir, sprintf("traj_%s.json", s)), auto_unbox = TRUE, digits = NA)
  for (cfg in names(by_cfg)) {
    f <- file.path(out_dir, sprintf("traj_%s__%s.json", s, cfg))
    jsonlite::write_json(list(season = s, config = cfg, forecasts = by_cfg[[cfg]]), f, auto_unbox = TRUE, digits = NA)
    total <- total + file.size(f)
  }
  cat(sprintf("%s: %d configs\n", s, length(by_cfg)))
}
fs <- list.files(out_dir, pattern = "^traj_.*\\.json$", full.names = TRUE)
cat(sprintf("%d files, %.1f MB total, largest %.1f MB\n", length(fs), sum(file.size(fs)) / 1e6, max(file.size(fs)) / 1e6))
