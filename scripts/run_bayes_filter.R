# Closeness-filtered forecasts for the empirical-Bayes pooled model (run_bayes_pooled.R).
#   Rscript scripts/run_bayes_filter.R          (add `reuse` to reload the saved validation)
# For prefixes of 14-34 weeks, three ways of building the 1-4 week-ahead forecast distribution
# are compared (R/bayes_filter.R), for each pool {all, nhsn} x likelihood {gaussian, negbin}:
#   post      all 20,000 unthinned posterior trajectories (unfiltered reference)
#   postfilt  the 1,000 of those 20,000 closest to the last 6 observed weeks (MAE)
#   abc       the 1,000 of 20,000 prior trajectories closest to the last 6 observed weeks (ABC)
# Scored with WIS and 50%/95% coverage against the FluSight-style baseline.
# Outputs: output/bayes_filter/.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
out_dir <- file.path("output", "bayes_filter")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cores <- max(1, min(2, parallel::detectCores() - 1))   # 4 workers exhausted memory on this machine

exclude_seasons <- c("2020-21")
target <- "nhsn:nation"
states <- c(tolower(state.abb), "dc")
ili_states <- sub("^ny$", "ny_minus_nyc", states)
pools <- list(all = c("nhsn", "ili"), nhsn = "nhsn")
likelihoods <- c("gaussian", "negbin")
n_obs_grid <- 14:34                                  # mid and late season
horizons <- 1:4
n_pool <- 20000; n_keep <- 1000; window <- 6

# Cached data from run_bayes_pooled.R (refresh = TRUE re-downloads).
nat <- fetch_flu_data("data", refresh = FALSE)
st_h <- fetch_state_nhsn(states, "data", refresh = FALSE)
st_l <- fetch_state_ili_plus(ili_states, "data", refresh = FALSE)
cat("Data snapshot:", nat$downloaded_at, "\n")
gH <- suppressWarnings(build_geo_matrices(c(list(nation = nat$nhsn[, c("date", "value")]), st_h),
                                          first_season = "2022-23", exclude_seasons = exclude_seasons))
gL <- suppressWarnings(build_geo_matrices(c(list(nation = nat$ili_plus[, c("date", "value")]), st_l),
                                          first_season = "0000", exclude_seasons = exclude_seasons))
curve_sets <- c(stats::setNames(gH$curves, paste0("nhsn:", names(gH$curves))),
                stats::setNames(gL$curves, paste0("ili:", names(gL$curves))))
cat(sprintf("Curve sets: %d; filter: keep %d of %d trajectories closest (MAE) over the last %d observed weeks\n",
            length(curve_sets), n_keep, n_pool, window))
fmt <- function(d) { num <- vapply(d, is.numeric, logical(1)); d[num] <- lapply(d[num], round, 3); d }

# ---- Validation ----
val_file <- file.path(out_dir, "validation_raw.rds")
if ("reuse" %in% commandArgs(trailingOnly = TRUE) && file.exists(val_file)) {
  vals <- readRDS(val_file)
} else {
  vals <- lapply(c(loso = "loso", rolling = "rolling"), function(sch)
    validate_bayes_filter(curve_sets, target, pools, likelihoods, n_obs_grid, horizons, scheme = sch,
                          n_pool = n_pool, n_keep = n_keep, window = window, cores = cores))
  saveRDS(vals, val_file)
}
for (v in vals) {
  sc <- v$scores
  sc$phase <- cut(sc$n_obs, c(13, 23, 34), labels = c("mid (14-23 wk)", "late (24-34 wk)"))
  sc$method <- sub("_.*$", "", sc$config)
  overall <- summarise_bayes_scores(sc, character(0))
  by_h <- summarise_bayes_scores(sc, "horizon")
  by_p <- summarise_bayes_scores(sc, "phase")
  by_s <- summarise_bayes_scores(sc, "heldout")
  cat(sprintf("\n--- %s: overall, prefixes 14-34 wk (rel_wis = WIS / FluSight baseline WIS) ---\n", v$scheme)); print(fmt(overall), row.names = FALSE)
  cat(sprintf("\n--- %s: by horizon ---\n", v$scheme)); print(fmt(by_h), row.names = FALSE)
  cat(sprintf("\n--- %s: by season phase ---\n", v$scheme)); print(fmt(by_p), row.names = FALSE)
  cat(sprintf("\n--- %s: by held-out season ---\n", v$scheme)); print(fmt(by_s), row.names = FALSE)
  # Average over pools and likelihoods, per method.
  by_m <- do.call(rbind, lapply(split(overall[overall$config != "flusight_baseline", ], sub("_.*$", "", overall$config[overall$config != "flusight_baseline"])),
                                function(d) data.frame(method = sub("_.*$", "", d$config[1]), rel_wis = mean(d$rel_wis),
                                                       cov50 = mean(d$cov50), cov95 = mean(d$cov95))))
  cat(sprintf("\n--- %s: per method, averaged over pools x likelihoods ---\n", v$scheme)); print(fmt(by_m), row.names = FALSE)
  dg <- v$diagnostics
  dg$tol_postfilt_rel <- dg$tol_postfilt / dg$recent_mean; dg$tol_abc_rel <- dg$tol_abc / dg$recent_mean
  dga <- stats::aggregate(cbind(accept, min_ess, tol_postfilt_rel, tol_abc_rel) ~ pool + likelihood, data = dg, FUN = stats::median)
  cat(sprintf("\n--- %s: medians of MCMC diagnostics (20,000 unthinned draws) and filter tolerance (largest kept MAE / recent mean) ---\n", v$scheme))
  print(fmt(dga), row.names = FALSE)
  for (nm in c("overall", "by_h", "by_p", "by_s", "by_m")) {
    write.csv(get(nm), file.path(out_dir, sprintf("validation_%s_%s.csv", v$scheme, nm)), row.names = FALSE)
  }
  write.csv(sc, file.path(out_dir, sprintf("validation_%s_scores.csv", v$scheme)), row.names = FALSE)
  write.csv(dg, file.path(out_dir, sprintf("validation_%s_diagnostics.csv", v$scheme)), row.names = FALSE)
  plot_filter_validation(v, file.path(out_dir, sprintf("validation_%s.png", v$scheme)))
}

# ---- Held-out fan charts at 18 and 26 weeks (LOSO): post | postfilt | abc ----
v <- vals$loso
keys <- unique(sub("@[a-z]+_([a-z]+_[a-z]+)$", "@\\1", names(v$forecasts)))   # heldout@n_obs@pool_lik
for (k in keys) {
  p <- strsplit(k, "@")[[1]]
  fcs <- lapply(c(post = "post", postfilt = "postfilt", abc = "abc"),
                function(m) v$forecasts[[sprintf("%s@%s@%s_%s", p[1], p[2], m, p[3])]])
  plot_filter_fans(fcs, v$truth[[p[1]]], file.path(out_dir, sprintf("heldout_%s_%02dwk_%s.png", p[1], as.integer(p[2]), p[3])),
                   main = sprintf("%s, %s wk, %s", p[1], p[2], p[3]))
}
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
