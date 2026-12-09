# Warping-function (registration) plots for the empirical-Bayes pooled model, from a saved validation run.
#   Rscript scripts/run_bayes_registration_plot.R [run_dir [config [season ...]]]
# Defaults: run_dir = output/bayes_pooled_ar_lds_pool_nhsn_adaptive, config = bayes_nhsn_ar_lds_pool,
# every held-out season in the run.
#
# For each held-out (LOSO) season it takes the fold's fitted model (training registration, template and
# prior, all fitted WITHOUT that season) and the stored posterior theta draws at 8, 14, 18 and 24 weeks
# observed: no refit and no MCMC.  The held-out season's own warp (its full curve registered to the
# fold's template) is drawn as the reference.  See R/plots_bayes_registration.R for the four panels.
# Outputs: output/bayes_registration/warps_<config>_<season>.png and warps_<config>_summary.csv
# (posterior band width, and how often the held-out warp lies inside the band, per prefix length).

# Run from any directory: move to the project root (the parent of scripts/) so that
# R/, data/ and output/ resolve as before.
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else if (basename(getwd()) == "scripts") getwd() else file.path(getwd(), "scripts")
  setwd(dirname(d))
})
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
run_dir <- if (length(args) >= 1) args[1] else file.path("output", "bayes_pooled_ar_lds_pool_nhsn_adaptive")
config <- if (length(args) >= 2) args[2] else "bayes_nhsn_ar_lds_pool"
prefixes <- c(8, 14, 18, 24)
out_dir <- file.path("output", "bayes_registration")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

v <- readRDS(file.path(run_dir, "validation_raw.rds"))$loso
if (is.null(v$forecasts[[1]]$theta)) stop(run_dir, "/validation_raw.rds has no theta draws; rerun run_bayes_pooled.R.")
seasons <- if (length(args) >= 3) args[-(1:2)] else names(v$truth)

summ <- list()
for (s in seasons) {
  keys <- paste(s, prefixes, config, sep = "@")
  if (!all(keys %in% names(v$forecasts))) stop("Config '", config, "' with prefixes ", paste(prefixes, collapse = ", "), " not found for ", s, " in ", run_dir)
  fcs <- v$forecasts[keys]
  bm <- v$models[[s]][[fcs[[1]]$pool]]
  draws <- stats::setNames(lapply(fcs, `[[`, "theta"), as.character(prefixes))
  f <- file.path(out_dir, sprintf("warps_%s_%s.png", config, s))
  r <- plot_bayes_registration(bm, f, draws = draws, truth = v$truth[[s]],
                               main = sprintf("%s, %s held out (%s pool, %d training curves)", config, s, fcs[[1]]$pool, ncol(bm$pm$registration$warps)))
  summ[[s]] <- cbind(season = s, config = config, r)
  cat("wrote", f, "\n")
}
summ <- do.call(rbind, summ)
summ[sapply(summ, is.numeric)] <- lapply(summ[sapply(summ, is.numeric)], round, 3)
write.csv(summ, file.path(out_dir, sprintf("warps_%s_summary.csv", config)), row.names = FALSE)
print(summ, row.names = FALSE)
