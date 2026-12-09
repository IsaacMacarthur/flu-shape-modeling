# Extension 2: hierarchical national + state model on simulated data.
#   Rscript scripts/run_hier_simulation.R           (from anywhere)
#   Rscript scripts/run_hier_simulation.R scaled    (original simulator; see run_simulation.R)
# Outputs: output/fixed_hier_simulation/ (default, independent off-season floor) or
# output/hier_simulation/ ("scaled": original simulator, whose early weeks leak the
# season intensity), *.png, *.csv and a console log of checks.
#
# Simulates a nation and 5 states sharing season-level timing/intensity with
# persistent state offsets (R/simulate_hier.R), then runs the same kinds of
# checks and retrospective validation as before, for the national curve and
# for every state, comparing
#   hierarchical (separate / joint)  vs  geography-only base model (separate / joint)
#   vs historical mean and persistence.
rm(list = ls())
# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
baseline <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(baseline)) baseline <- "independent"
baseline <- match.arg(baseline, c("independent", "scaled"))
prefix <- if (baseline == "independent") "fixed_" else ""
cat("Simulator baseline:", baseline, "\n")
out_dir <- file.path("output", paste0(prefix, "hier_simulation"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cores <- max(1, min(6, parallel::detectCores() - 1))
#' Print a PASS/FAIL line for a named check.
#'
#' Console helper for the scripted checks; never stops on failure.
#'
#' @param ok  Logical condition; only isTRUE(ok) counts as PASS (NA, NULL or length > 1 -> FAIL).
#' @param what  Character, description of the check printed after the [PASS]/[FAIL] tag.
#' @return Invisibly, `ok` unchanged.  Side effect: prints "[PASS] what" or "[FAIL] what".
check <- function(ok, what) { cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", what)); invisible(ok) }

# ---------------------------------------------------------------------------
cat("\n== 1. Simulate nation + 5 states, 6 seasons ==\n")
sim <- simulate_hierarchical_data(n_seasons = 6, seed = 2027, baseline = baseline)
print(sim$truth$geo_effects, row.names = FALSE, digits = 3)
geos <- sim$geos; states <- setdiff(geos, "nation")
heldout <- tail(sim$seasons, 1)
train <- lapply(sim$curves, function(C) C[, setdiff(colnames(C), heldout), drop = FALSE])

# ---------------------------------------------------------------------------
cat("\n== 2. Fit the hierarchical model (joint option) on seasons 1-5 ==\n")
t0 <- Sys.time()
hm <- fit_hierarchical_model(train, time = sim$time, phase_amp = "joint")
cat(sprintf("fit time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(hm)
plot_hier_registration(hm, file.path(out_dir, "hier_registration.png"))
plot_components(list(t01 = hm$t01, nhsn = list(amp = hm$amp, phase = hm$phase)), file.path(out_dir, "hier_components.png"), "nhsn")

# Scaling.
check(all(vapply(geos, function(g) isTRUE(all.equal(unname(hm$scaling$Q[g]), unname(quantile(train[[g]], 0.95)))), logical(1))),
      "Q_g = pooled 95th percentile of each geography's own training data")
check(all(vapply(geos, function(g) abs(quantile(hm$data$scaled[[g]], 0.95) - 1) < 1e-12, logical(1))), "every geography's scaled 95th percentile is 1")
check(length(unique(round(hm$scaling$Q))) == length(geos), "geographies scaled by different constants")

# Registration / representation recovery.
pars <- sim$truth$params
key <- paste(pars$geo, pars$season, sep = "|")
d1 <- pars$d1[match(colnames(hm$registration$warps), key)]
A <- pars$A[match(colnames(hm$registration$warps), key)]
A_c <- A - stats::ave(A, hm$geo)                 # Q_g scaling removes persistent geography intensity
r_ph <- cor(hm$phase$scores[, 1], d1); r_amp <- cor(hm$amp$scores[, 1], A_c)
cat(sprintf("  cor(phase PC1, true timing) = %.3f | cor(amplitude PC1, true within-geography intensity) = %.3f\n", r_ph, r_amp))
check(abs(r_ph) > 0.8, "pooled phase PC1 recovers simulated timing (|r| > 0.8)")
check(abs(r_amp) > 0.7, "pooled amplitude PC1 recovers simulated intensity (|r| > 0.7)")
ge <- sim$truth$geo_effects
r_geo <- cor(ge$timing_offset, hm$priors$phase$geo_effects[match(ge$geo, hm$priors$phase$geos), 1])
cat(sprintf("  cor(true geography timing offset, estimated phase-PC1 geography effect) = %.3f\n", r_geo))
check(abs(r_geo) > 0.8, "crossed random-effects prior recovers persistent geography timing offsets (|r| > 0.8)")
check(hm$phase$diagnostics$all_monotone && hm$phase$diagnostics$max_roundtrip_error < 1e-8, "pooled phase reconstructions monotone; CLR round trip exact")
rt <- vapply(geos, function(g) {
  j <- which(hm$geo == g)[1]
  rc <- reconstruct_curve(hm$amp, hm$amp$scores[j, ], hm$registration$warps[, j], hm$t01)
  rmse(rc$normalized * hm$scaling$Q[g], hm$data$original[[g]][, 1]) / max(hm$data$original[[g]][, 1])
}, numeric(1))
cat("  training-season round-trip relative RMSE by geography:", paste(sprintf("%s %.3f", geos, rt), collapse = ", "), "\n")
check(all(rt < 0.08), "registered curve + inverse warp + Q_g reproduces a training season in every geography")

# ---------------------------------------------------------------------------
cat("\n== 3. Prediction checks ==\n")
n_obs <- 26
ok_q <- ok_leak <- TRUE
for (g in geos) {
  truth <- sim$curves[[g]][, heldout]
  for (mode in c("separate", "joint")) {
    p <- predict_hierarchical(hm, g, truth[1:n_obs], phase_amp = mode, quiet = TRUE)
    ok_q <- ok_q && isTRUE(all.equal(p$forecast_original, unname(hm$scaling$Q[g]) * p$forecast_normalized))
    tm <- truth; tm[(n_obs + 1):52] <- tm[(n_obs + 1):52] * 10
    p2 <- predict_hierarchical(hm, g, tm[1:n_obs], phase_amp = mode, quiet = TRUE)
    ok_leak <- ok_leak && identical(p$forecast_original, p2$forecast_original)
  }
}
check(ok_q, "every geography's forecast is back-transformed with its own Q_g (separate and joint)")
check(ok_leak, "forecasts unchanged when the hidden future is altered (all geographies, both modes)")
hm_fold <- suppressWarnings(fit_hierarchical_model(lapply(train, function(C) { C }), time = sim$time, tune = FALSE))
alt <- sim$curves; alt <- lapply(alt, function(C) { C[, heldout] <- C[, heldout] * 5; C })
hm_alt <- suppressWarnings(fit_hierarchical_model(lapply(alt, function(C) C[, setdiff(colnames(C), heldout)]), time = sim$time, tune = FALSE))
check(identical(hm_fold$template, hm_alt$template) && identical(hm_fold$scaling, hm_alt$scaling),
      "training fit does not depend on the held-out season")
# Sparse geography: state5 with a single training season.
sparse <- train; sparse$state5 <- sparse$state5[, 1, drop = FALSE]
hm_sp <- suppressWarnings(fit_hierarchical_model(sparse, time = sim$time, tune = FALSE))
p_sp <- predict_hierarchical(hm_sp, "state5", sim$curves$state5[1:n_obs, heldout], quiet = TRUE)
w_sp <- hm_sp$priors$phase$weights[, 1]
cat("  phase-PC1 shrinkage weights with state5 sparse:", paste(sprintf("%s %.2f", names(w_sp), w_sp), collapse = ", "), "\n")
check(all(is.finite(p_sp$forecast_original)) && w_sp["state5"] <= min(w_sp[names(w_sp) != "state5"]) + 1e-12,
      "a geography with 1 training season still forecasts and is shrunk most toward the pooled prior")
check(inherits(try(predict_hierarchical(hm, "unseen_state", 1:10, quiet = TRUE), silent = TRUE), "try-error"),
      "an unseen geography (no scaling constant) is refused with an informative error")
base <- suppressWarnings(fit_curve_model(train$nation, time = sim$time, tune = FALSE))
pb1 <- predict_partial_curve(base, sim$curves$nation[1:n_obs, heldout], quiet = TRUE)
base2 <- base; base2$nhsn$amp$prior_mean <- rep(0, base$nhsn$amp$K); base2$nhsn$amp$prior_var <- base$nhsn$amp$eigen
base2$nhsn$phase$prior_mean <- rep(0, base$nhsn$phase$K); base2$nhsn$phase$prior_var <- base$nhsn$phase$eigen
pb2 <- predict_partial_curve(base2, sim$curves$nation[1:n_obs, heldout], quiet = TRUE)
check(is.null(base$nhsn$amp$prior_mean) && identical(pb1$forecast_original, pb2$forecast_original),
      "base model unchanged: no prior fields, and its default prior equals the explicit historical prior")

# ---------------------------------------------------------------------------
cat("\n== 4. Held-out season", heldout, "(tail RMSE, original scale) ==\n")
ex <- list()
time_fracts <- c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75)
for (g in geos) {
  truth <- sim$curves[[g]][, heldout]
  go <- suppressWarnings(fit_curve_model(train[[g]], time = sim$time, phase_amp = "joint"))
  for (fr in time_fracts) {
    n <- floor(fr * 52); ti <- (n + 1):52
    r <- c(hier_sep = rmse(predict_hierarchical(hm, g, truth[1:n], phase_amp = "separate", quiet = TRUE)$forecast_original[ti], truth[ti]),
           hier_joint = rmse(predict_hierarchical(hm, g, truth[1:n], phase_amp = "joint", quiet = TRUE)$forecast_original[ti], truth[ti]),
           geo_only_sep = rmse(predict_partial_curve(go, truth[1:n], phase_amp = "separate", quiet = TRUE)$forecast_original[ti], truth[ti]),
           geo_only_joint = rmse(predict_partial_curve(go, truth[1:n], phase_amp = "joint", quiet = TRUE)$forecast_original[ti], truth[ti]),
           hist_mean = rmse(rowMeans(train[[g]])[ti], truth[ti]))
    ex[[length(ex) + 1]] <- data.frame(geo = g, fraction = fr, t(round(r)))
  }
}
ex <- do.call(rbind, ex)
print(ex, row.names = FALSE)
write.csv(ex, file.path(out_dir, "heldout_example.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
cat("\n== 5. Retrospective validation (whole season held out for all geographies; all fitting inside folds) ==\n")
t0 <- Sys.time()
val_loso <- validate_hierarchical(sim$curves, scheme = "loso", fit_args = list(time = sim$time), cores = cores, fractions = c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75))
val_roll <- validate_hierarchical(sim$curves, scheme = "rolling", min_train_seasons = 2, fit_args = list(time = sim$time), cores = cores, fractions = c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75))
cat(sprintf("validation time: %.1f min on %d workers\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), cores))
qn <- vapply(val_loso$folds, function(f) f$Q["nation"], numeric(1))
check(length(unique(round(qn, 6))) > 1, "Q_g recomputed per fold")

#' Summarise a hierarchical validation run for the nation and the pooled states.
#'
#' Pools relative tail RMSE via summarise_hier_group() and runs paired comparisons via compare_hier()
#' (hier vs geo-only, joint vs separate, hier_sep vs hist_mean) for "nation" and the global `states`.
#'
#' @param val  Result of validate_hierarchical() (list with scheme, metrics, summary, predictions, folds).
#' @return A list with elements:
#'     - `groups`  data.frame, rbind of summarise_hier_group() for the nation and "states (pooled)".
#'     - `comparisons`  data.frame, rbind of 8 compare_hier() rows (4 for the nation, 4 for the states).
report <- function(val) {
  grp <- rbind(summarise_hier_group(val, "nation", "nation"), summarise_hier_group(val, states, "states (pooled)"))
  cmp <- rbind(
    compare_hier(val, "hier_sep", "geo_only_sep", "nation", "nation"),
    compare_hier(val, "hier_joint", "geo_only_joint", "nation", "nation"),
    compare_hier(val, "hier_joint", "hier_sep", "nation", "nation"),
    compare_hier(val, "hier_sep", "hist_mean", "nation", "nation"),
    compare_hier(val, "hier_sep", "geo_only_sep", states, "states"),
    compare_hier(val, "hier_joint", "geo_only_joint", states, "states"),
    compare_hier(val, "hier_joint", "hier_sep", states, "states"),
    compare_hier(val, "hier_sep", "hist_mean", states, "states"))
  list(groups = grp, comparisons = cmp)
}
#' Round all numeric columns of a data.frame for printing.
#'
#' Used for hierarchical validation tables (group summaries, wide per-geography tables, comparisons).
#'
#' @param d  data.frame (any mix of column types).
#' @return The same data.frame with every numeric column rounded to 3 decimals; others unchanged.
fmt <- function(d) { num <- vapply(d, is.numeric, logical(1)); d[num] <- lapply(d[num], round, 3); d }
for (v in list(val_loso, val_roll)) {
  r <- report(v)
  cat(sprintf("\n--- %s: mean relative tail RMSE (tail RMSE / season peak) and absolute tail RMSE ---\n", v$scheme))
  print(fmt(r$groups), row.names = FALSE)
  cat(sprintf("\n--- %s: per-geography mean tail RMSE ---\n", v$scheme))
  w <- stats::reshape(v$summary[, c("geo", "config", "fraction", "rmse_tail")], idvar = c("geo", "config"),
                      timevar = "fraction", direction = "wide")
  print(fmt(w[order(w$geo, w$config), ]), row.names = FALSE)
  cat(sprintf("\n--- %s: paired comparisons on relative tail RMSE (negative = config_a better; p descriptive) ---\n", v$scheme))
  print(fmt(r$comparisons), row.names = FALSE)
  write.csv(v$metrics, file.path(out_dir, sprintf("validation_%s_metrics.csv", v$scheme)), row.names = FALSE)
  write.csv(v$summary, file.path(out_dir, sprintf("validation_%s_summary.csv", v$scheme)), row.names = FALSE)
  write.csv(r$groups, file.path(out_dir, sprintf("validation_%s_groups.csv", v$scheme)), row.names = FALSE)
  write.csv(r$comparisons, file.path(out_dir, sprintf("validation_%s_comparisons.csv", v$scheme)), row.names = FALSE)
  plot_hier_validation(v, file.path(out_dir, sprintf("validation_%s.png", v$scheme)))
}
for (fr in c(seq(0.05, 0.25, by = 0.02), 0.5, 0.75)) plot_hier_validation_forecasts(val_loso, file.path(out_dir, sprintf("validation_loso_%s_%02.0f.png", heldout, 100 * fr)), heldout, fr)
saveRDS(list(sim = sim, model = hm, val_loso = val_loso[c("metrics", "summary", "folds")],
             val_roll = val_roll[c("metrics", "summary", "folds")], example = ex),
        file.path(out_dir, "hier_simulation_results.rds"))
cat("\nDone. Outputs in", normalizePath(out_dir), "\n")
