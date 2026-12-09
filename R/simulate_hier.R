# Synthetic national + state NHSN-like curves for the hierarchical extension.
#
# Seasons share latent characteristics across geographies (flu seasons are
# national events): timing d1_s, d2_s, log intensity A_s, width w_s and
# secondary-wave weight b_s.  Each geography g adds persistent effects
# (timing offset o_g, intensity offset a_g, width factor f_g; zero/one for the
# nation) plus geography-season noise.  Observed counts are Poisson with 4%
# extra multiplicative noise, so small states are relatively noisier.
# Same shape and timing-map family as simulate_flu_data(); the true warp in
# fdasrvf convention is gamma = w^{-1}.
# Off-season floor: as in simulate_flu_data(), baseline = "scaled" (original)
# multiplies the 0.03 floor by peak_scale_g exp(A), so the early weeks reveal the
# season intensity; baseline = "independent" (default) uses
# peak_scale_g exp(A) (g - 0.03) + peak_scale_g * 0.03 * exp(e_gs),
# e_gs ~ N(0, floor_sd^2) drawn from a separate RNG stream (seed + 1).  The
# season effects (d1, d2, A, width, b) and geography effects are identical to
# the "scaled" simulation; the per-curve geography-season noise is not, because
# rpois() consumes a mean-dependent number of random numbers.
#
#' Simulate national + state NHSN-like curves with shared season and persistent geography effects.
#'
#' Generates Poisson counts for every geography x season on an M-point grid from the shape/timing family
#' of simulate_flu_data(), with season effects shared across geographies and persistent geography offsets
#' (the first geography is the reference with zero offsets / unit width factor).  Calls set.seed(seed),
#' so the global RNG state is changed.
#'
#' @param geos  Character vector of geography names; the FIRST is the reference (no persistent effects).
#'   Default c("nation", "state1", ..., "state5").
#' @param peak_scale  Numeric vector, same length as geos (checked by stopifnot): baseline peak level
#'   (expected counts at the main peak before exp(A) and offsets) for each geography.
#'   Default c(15000, 2500, 1500, 1200, 1000, 800).
#' @param n_seasons  Integer, number of seasons (default 6).
#' @param M  Integer, number of weekly grid points per season (default 52).
#' @param seed  Integer random seed passed to set.seed() (default 2027).
#' @param start_year  Integer, first year of the first season; labels "YYYY-YY" (default 2019 -> "2019-20").
#' @param rho_phase_amp  Numeric in (-1, 1): season-level correlation cor(d1, A) = -rho (positive rho:
#'   later seasons are larger); 0 (default) = independent.
#' @param baseline  "independent" (default): off-season floor drawn per geography x season
#'   independently of the season intensity; "scaled": floor multiplied by exp(A) as in the original
#'   simulator (reproduces earlier results exactly, but the early weeks then reveal the intensity).
#' @param floor_sd  Numeric >= 0, default 0.25: SD of the log floor multiplier; used only when
#'   baseline = "independent".
#' @return A list with elements:
#'     - `curves`  named list (one per geography, names = geos) of matrices (M x n_seasons) of
#'       simulated counts; colnames = season labels.
#'     - `seasons`  character (n_seasons), season labels.
#'     - `geos`  character, the geography names (as given).
#'     - `time`  numeric (M), unit time grid seq(0, 1, length.out = M).
#'     - `truth`  list:
#'         - `gamma`  named list (per geography) of matrices (M x n_seasons), true warps
#'           gamma = w^{-1} on the grid; colnames = seasons.
#'         - `params`  data.frame (G * n_seasons rows) with columns `geo`, `season`, `d1` (realised
#'           timing coefficient incl. geography offset and noise, after clamping), `A` (realised log
#'           intensity incl. geography offset and noise), `floor` (expected off-season floor level).
#'         - `geo_effects`  data.frame (G rows) with columns `geo`, `timing_offset` (o_g, added to d1),
#'           `intensity_offset` (a_g, added to A), `width_factor` (f_g, multiplies the peak width).
#'     - `baseline`  character, the baseline option used.
simulate_hierarchical_data <- function(geos = c("nation", "state1", "state2", "state3", "state4", "state5"),
                                       peak_scale = c(15000, 2500, 1500, 1200, 1000, 800),
                                       n_seasons = 6, M = 52, seed = 2027, start_year = 2019,
                                       rho_phase_amp = 0, baseline = c("independent", "scaled"), floor_sd = 0.25) {
  baseline <- match.arg(baseline)
  set.seed(seed)
  stopifnot(length(geos) == length(peak_scale))
  t01 <- seq(0, 1, length.out = M)
  yrs <- start_year + 0:(n_seasons - 1)
  seasons <- sprintf("%d-%02d", yrs, (yrs + 1) %% 100)
  fine <- seq(0, 1, length.out = 2001)
  # shape(t, width, b): registered times t, peak width, wave weight -> latent shape g(t) (vector).
  shape <- function(t, width, b) exp(-0.5 * ((t - 0.45) / width)^2) + b * 0.35 * exp(-0.5 * ((t - 0.72) / 0.07)^2) + 0.03
  # timing_map(s, d): observed times s, d = c(d1, d2) -> registered times w(s) (vector).
  timing_map <- function(s, d) s + d[1] * sin(pi * s) / pi + d[2] * sin(2 * pi * s) / (2 * pi)
  # clamp_d(d): c(d1, d2) -> same, rescaled so |d1| + |d2| <= 0.85 (keeps w monotone).
  clamp_d <- function(d) if (sum(abs(d)) > 0.85) d * 0.85 / sum(abs(d)) else d
  # true_gamma(d): c(d1, d2) -> numeric (M), inverse timing map w^{-1} on t01.
  true_gamma <- function(d) stats::approx(timing_map(fine, d), fine, xout = t01)$y

  # Season (shared) effects.
  d1 <- stats::rnorm(n_seasons, 0, 0.3); d2 <- stats::rnorm(n_seasons, 0, 0.12)
  A <- stats::rnorm(n_seasons, 0, 0.3)
  if (rho_phase_amp != 0) A <- -rho_phase_amp * d1 + sqrt(1 - rho_phase_amp^2) * A
  width <- 0.085 * exp(stats::rnorm(n_seasons, 0, 0.15)); b <- stats::runif(n_seasons)
  # Geography (persistent) effects; the nation is the reference.
  G <- length(geos)
  o <- c(0, stats::rnorm(G - 1, 0, 0.12)); a <- c(0, stats::rnorm(G - 1, 0, 0.2)); fw <- c(1, exp(stats::rnorm(G - 1, 0, 0.1)))
  # Floor multipliers (G x n_seasons) from a separate RNG stream (main stream position unchanged).
  fmult <- matrix(1, G, n_seasons)
  if (baseline == "independent") {
    old_seed <- get(".Random.seed", envir = globalenv())
    set.seed(seed + 1L)
    fmult[] <- exp(stats::rnorm(G * n_seasons, 0, floor_sd))
    assign(".Random.seed", old_seed, envir = globalenv())
  }
  # level(C, A, g, fm): scale C, log intensity A, shape values g, floor multiplier fm -> expected
  # curve ("scaled": C exp(A) g; "independent": C exp(A) (g - 0.03) + C * 0.03 * fm).
  level <- function(C, A, g, fm) if (baseline == "scaled") C * exp(A) * g else C * exp(A) * (g - 0.03) + C * 0.03 * fm

  curves <- gam <- vector("list", G); names(curves) <- names(gam) <- geos
  pars <- list()
  for (g in seq_len(G)) {
    C <- Gm <- matrix(NA_real_, M, n_seasons, dimnames = list(NULL, seasons))
    for (s in seq_len(n_seasons)) {
      d <- clamp_d(c(d1[s] + o[g] + stats::rnorm(1, 0, 0.06), d2[s]))
      Ag <- A[s] + a[g] + stats::rnorm(1, 0, 0.1)
      mu <- level(peak_scale[g], Ag, shape(timing_map(t01, d), width[s] * fw[g], b[s]), fmult[g, s])
      C[, s] <- stats::rpois(M, mu * exp(stats::rnorm(M, 0, 0.04)))
      Gm[, s] <- true_gamma(d)
      pars[[length(pars) + 1]] <- data.frame(geo = geos[g], season = seasons[s], d1 = d[1], A = Ag,
                                             floor = level(peak_scale[g], Ag, 0.03, fmult[g, s]))
    }
    curves[[g]] <- C; gam[[g]] <- Gm
  }
  list(curves = curves, seasons = seasons, geos = geos, time = t01,
       truth = list(gamma = gam, params = do.call(rbind, pars),
                    geo_effects = data.frame(geo = geos, timing_offset = o, intensity_offset = a, width_factor = fw)),
       baseline = baseline)
}
