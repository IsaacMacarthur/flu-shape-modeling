# Bayesian (empirical-Bayes) version of run_real_data_pooled.R.
#   Rscript scripts/run_bayes_pooled.R
# Same curve sets as the pooled model (NHSN + ILI+, nation + all states + DC).
# Phase and amplitude scores get a joint Gaussian prior whose mean/covariance
# are estimated from the pooled training curves; noise parameters are also
# estimated from the training curves (R/bayes_pooled.R).  The posterior given
# the national NHSN prefix is sampled by MCMC and 1000 trajectories are drawn.
# Forecasts are evaluated as 1-4 week-ahead quantile forecasts (FluSight's 23
# levels) from prefixes of 5-34 weeks (~10%-65% of the season), with WIS and
# 50%/95% interval coverage, against the FluSight-style flat baseline.
# Configurations: pool {all, nhsn} x likelihood {gaussian, negbin}.
# Outputs: output/bayes_pooled/.

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
# `Rscript scripts/run_bayes_pooled.R ka4` uses 4 amplitude components in the `all` pool (nhsn pool unchanged)
# and writes to output/bayes_pooled_ka4/ instead.
# `Rscript scripts/run_bayes_pooled.R ar1` runs pooled_bayes_AR1 (R/bayes_ar1.R) instead of the Gaussian / NegBin
# likelihoods: configs bayes_<pool>_ar1 (pooled AR(1) noise) and bayes_<pool>_ar1_target (national-only
# AR(1) noise), Ka = 3 in both pools, written to output/bayes_pooled_ar1/.
# `Rscript scripts/run_bayes_pooled.R ar_lds` runs pooled_ar_lds (level-dependent AR(1) deviation size): configs
# bayes_<pool>_ar_lds (hybrid noise), bayes_<pool>_ar_lds_pool (pooled-only noise) and
# bayes_<pool>_ar_lds_target (national-only noise), written to output/bayes_pooled_ar_lds/.
args <- commandArgs(trailingOnly = TRUE)
fit_args <- if ("ka4" %in% args) list(all = list(n_amp_components = 4)) else list()
out_dir <- file.path("output", paste0("bayes_pooled", if ("ka4" %in% args) "_ka4", if ("ar1" %in% args) "_ar1", if ("ar_lds" %in% args) "_ar_lds"))
fit_bm <- function(cs, pn) do.call(fit_bayes_pooled, c(list(cs, target = target), fit_args[[pn]]))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cores <- max(1, min(2, parallel::detectCores() - 1))   # 4 workers exhausted memory on this machine

exclude_seasons <- c("2020-21")
target <- "nhsn:nation"
states <- c(tolower(state.abb), "dc")
ili_states <- sub("^ny$", "ny_minus_nyc", states)   # clinical-lab data for NY exist only as ny_minus_nyc
pools <- list(all = c("nhsn", "ili"), nhsn = "nhsn")
likelihoods <- if ("ar1" %in% args) c("ar1", "ar1_target") else if ("ar_lds" %in% args) c("ar_lds", "ar_lds_pool", "ar_lds_target") else c("gaussian", "negbin")
n_obs_grid <- 5:34                                   # prefixes ~10%-65% of the 52-week season
horizons <- 1:4
# Generic options (key=value): pool=<all|nhsn|all,nhsn> and lik=<likelihood,...> restrict the configs run;
# sampler=rwm|adaptive overrides the default sampler (adaptive for AR(1) likelihoods, rwm otherwise; see
# bayes_posterior()); out=<folder> sets the output folder under output/.
# e.g. `Rscript scripts/run_bayes_pooled.R ar_lds pool=all lik=ar_lds_pool sampler=adaptive out=bayes_pooled_ar_lds_pool_all_adaptive`
kv <- function(key) { a <- grep(paste0("^", key, "="), args, value = TRUE); if (length(a)) sub("^[^=]*=", "", a[1]) else NULL }
sampler <- kv("sampler")   # NULL = default (adaptive for AR(1) likelihoods, rwm otherwise)
if (!is.null(kv("pool"))) pools <- pools[strsplit(kv("pool"), ",")[[1]]]
if (!is.null(kv("lik"))) likelihoods <- strsplit(kv("lik"), ",")[[1]]
if (!is.null(kv("out"))) out_dir <- file.path("output", kv("out"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat("Pools:", paste(names(pools), collapse = ", "), "| likelihoods:", paste(likelihoods, collapse = ", "), "| sampler:", sampler %||% "default (adaptive for AR, rwm otherwise)", "| output:", out_dir, "
")

nat <- fetch_flu_data("data", refresh = TRUE)
st_h <- fetch_state_nhsn(states, "data", refresh = TRUE)
st_l <- fetch_state_ili_plus(ili_states, "data", refresh = TRUE)
cat("Data snapshot:", nat$downloaded_at, "\n")
gH <- suppressWarnings(build_geo_matrices(c(list(nation = nat$nhsn[, c("date", "value")]), st_h),
                                          first_season = "2022-23", exclude_seasons = exclude_seasons))
gL <- suppressWarnings(build_geo_matrices(c(list(nation = nat$ili_plus[, c("date", "value")]), st_l),
                                          first_season = "0000", exclude_seasons = exclude_seasons))
curve_sets <- c(stats::setNames(gH$curves, paste0("nhsn:", names(gH$curves))),
                stats::setNames(gL$curves, paste0("ili:", names(gL$curves))))
src <- sub(":.*$", "", names(curve_sets))
cat(sprintf("Curve sets: %d NHSN (%d curves), %d ILI+ (%d curves)\n",
            sum(src == "nhsn"), sum(vapply(curve_sets[src == "nhsn"], ncol, integer(1))),
            sum(src == "ili"), sum(vapply(curve_sets[src == "ili"], ncol, integer(1)))))
fmt <- function(d) { num <- vapply(d, is.numeric, logical(1)); d[num] <- lapply(d[num], round, 3); d }

# ---- Fit on all complete seasons ----
cat("Fit settings by pool:", if (length(fit_args)) deparse(fit_args) else "defaults", "\n")
bms <- lapply(names(pools), function(pn) suppressWarnings(fit_bm(curve_sets[src %in% pools[[pn]]], pn)))
names(bms) <- names(pools)
for (pn in names(bms)) {
  cat(sprintf("\n=== pool: %s ===\n", pn)); print(bms[[pn]])
  write.csv(round(bms[[pn]]$prior$cor, 3), file.path(out_dir, sprintf("prior_correlation_%s.csv", pn)))
}

# ---- Validation ----
# `Rscript scripts/run_bayes_pooled.R reuse` reloads the saved validation instead of recomputing it (~25 min).
val_file <- file.path(out_dir, "validation_raw.rds")
if ("reuse" %in% args && file.exists(val_file)) {
  vals <- readRDS(val_file)
  if (is.null(vals$loso$forecasts[[1]]$theta))
    warning("validation_raw.rds predates saved theta draws; rerun without 'reuse' to store them.")
} else {
  vals <- list(loso = validate_bayes_pooled(curve_sets, target, pools, likelihoods, n_obs_grid, horizons,
                                            scheme = "loso", cores = cores, fit_args = fit_args, sampler = sampler),
               rolling = validate_bayes_pooled(curve_sets, target, pools, likelihoods, n_obs_grid, horizons,
                                               scheme = "rolling", cores = cores, fit_args = fit_args, sampler = sampler))
  saveRDS(vals, val_file)
}
for (v in vals) {
  sc <- v$scores
  sc$phase <- cut(sc$fraction, c(0, 0.25, 0.45, 0.7), labels = c("early (5-13 wk)", "mid (14-23 wk)", "late (24-34 wk)"))
  overall <- summarise_bayes_scores(sc, character(0))
  by_h <- summarise_bayes_scores(sc, "horizon")
  by_p <- summarise_bayes_scores(sc, "phase")
  by_s <- summarise_bayes_scores(sc, "heldout")
  cat(sprintf("\n--- %s: overall (WIS in admissions; rel_wis = WIS / FluSight baseline WIS) ---\n", v$scheme)); print(fmt(overall), row.names = FALSE)
  cat(sprintf("\n--- %s: by horizon ---\n", v$scheme)); print(fmt(by_h), row.names = FALSE)
  cat(sprintf("\n--- %s: by season phase ---\n", v$scheme)); print(fmt(by_p), row.names = FALSE)
  cat(sprintf("\n--- %s: by held-out season ---\n", v$scheme)); print(fmt(by_s), row.names = FALSE)
  dg <- stats::aggregate(cbind(accept, min_ess) ~ config, data = v$diagnostics,
                         FUN = function(x) c(median = stats::median(x), min = min(x)))
  cat(sprintf("\n--- %s: MCMC diagnostics (1000 draws per run) ---\n", v$scheme)); print(dg)
  for (nm in c("overall", "by_h", "by_p", "by_s")) {
    write.csv(get(nm), file.path(out_dir, sprintf("validation_%s_%s.csv", v$scheme, nm)), row.names = FALSE)
  }
  write.csv(sc, file.path(out_dir, sprintf("validation_%s_scores.csv", v$scheme)), row.names = FALSE)
  write.csv(v$diagnostics, file.path(out_dir, sprintf("validation_%s_mcmc.csv", v$scheme)), row.names = FALSE)
  plot_bayes_validation(v, file.path(out_dir, sprintf("validation_%s.png", v$scheme)))
}

# ---- Held-out fan charts (every Bayesian configuration) ----
ov <- summarise_bayes_scores(vals$loso$scores, character(0))
cat("\nBest LOSO configuration by overall WIS:", ov$config[startsWith(ov$config, "bayes_")][1], "\n")
for (s in colnames(curve_sets[[target]])) {
  truth <- curve_sets[[target]][, s]
  for (pn in names(pools)) {
    train <- lapply(curve_sets[src %in% pools[[pn]]], function(C) C[, colnames(C) != s, drop = FALSE])
    train <- train[vapply(train, ncol, integer(1)) > 0]
    bm <- suppressWarnings(fit_bm(train, pn))
    for (lk in likelihoods) for (n_obs in c(5,10,15, 18,22, 26)) {
      cfg <- sprintf("bayes_%s_%s", pn, lk)
      pr <- bayes_predict(bm, truth[seq_len(n_obs)], lk, seed = n_obs, sampler = sampler)
      plot_bayes_forecast(pr, file.path(out_dir, sprintf("heldout_%s_%02dwk_%s.png", s, n_obs, cfg)), truth = truth,
                          main = sprintf("%s held out, %d weeks observed (%s)", s, n_obs, cfg))
    }
  }
}

# ---- Current (in-progress) national season ----
cur <- gH$current$nation
if (!is.null(cur)) {
  current <- cur$season[1]; n_obs <- nrow(cur)
  last_date <- max(cur$date)
  cat(sprintf("\nCurrent season %s: %d weeks observed (last %s = %s)\n", current, n_obs, format(last_date), cur$value[n_obs]))
  hub <- list(); smp <- list()
  for (pn in names(pools)) for (lk in likelihoods) {
    cfg <- sprintf("bayes_%s_%s", pn, lk)
    # Four chains for convergence diagnostics; chain 1 provides the forecast.
    chains <- lapply(1:4, function(k) bayes_posterior(bms[[pn]], cur$value, likelihood = lk, seed = 100 + k, sampler = sampler)$theta)
    rhat <- apply(simplify2array(chains), 2, function(x) posterior::rhat(x))
    pr <- bayes_predict(bms[[pn]], cur$value, lk, seed = 101, sampler = sampler)
    wk <- n_obs + horizons
    cat(sprintf("  %-20s max Rhat %.3f | median 1-4 wk ahead: %s | 95%% PI wk+4: [%.0f, %.0f]\n", cfg, max(rhat),
                paste(round(pr$median[wk]), collapse = ", "), pr$quantiles[2, wk[4]], pr$quantiles[22, wk[4]]))
    # FluSight hub format: reference_date = Saturday after the last observed week, horizon 0 = that week.
    hub[[cfg]] <- data.frame(model = cfg, reference_date = last_date + 7, target = "wk inc flu hosp",
                             horizon = rep(horizons - 1, each = length(flusight_levels)),
                             target_end_date = rep(last_date + 7 * horizons, each = length(flusight_levels)),
                             location = "US", output_type = "quantile", output_type_id = rep(flusight_levels, length(horizons)),
                             value = round(as.vector(pr$quantiles[, wk])))
    smp[[cfg]] <- data.frame(model = cfg, reference_date = last_date + 7, location = "US",
                             output_type = "sample", output_type_id = rep(1:100, length(horizons)),
                             horizon = rep(horizons - 1, each = 100),
                             target_end_date = rep(last_date + 7 * horizons, each = 100),
                             value = round(as.vector(pr$trajectories[1:100, wk])))
    plot_bayes_forecast(pr, file.path(out_dir, sprintf("forecast_%s_%s.png", current, cfg)), observed = cur$value,
                        main =sprintf("NHSN %s, %d weeks observed (%s)", current, n_obs, cfg))
  }
  write.csv(do.call(rbind, hub), file.path(out_dir, sprintf("forecast_%s_quantiles_hub_format.csv", current)), row.names = FALSE)
  write.csv(do.call(rbind, smp), file.path(out_dir, sprintf("forecast_%s_samples_hub_format.csv", current)), row.names = FALSE)
}
# Full models and every forecast's theta draws, so trajectories can be rebuilt with bayes_trajectories():
#   r <- readRDS(".../bayes_pooled_results.rds"); fc <- r$validation$loso$forecasts[["2024-25@18@bayes_nhsn_negbin"]]
#   bayes_trajectories(r$validation$loso$models[["2024-25"]][[fc$pool]], fc$theta, fc$likelihood)
saveRDS(list(models = bms,
             validation = lapply(vals, `[`, c("scores", "diagnostics", "models", "forecasts", "truth"))),
        file.path(out_dir, "bayes_pooled_results.rds"))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
