# Synthetic NHSN-like and ILI+-like seasons with known phase and amplitude.
#
# Each season i has a latent epidemic described by
#   timing  d_i  (warp coefficients), log intensity A_i, peak width w_i,
#   and a late secondary-wave weight b_i.
# Registered (amplitude-only) shape:
#   g(t) = exp(-((t - 0.45) / w)^2 / 2) + b * 0.35 exp(-((t - 0.72) / 0.07)^2 / 2) + 0.03
# Observed curve: f(s) = C exp(A) g(w_i(s)), with the monotone timing map
#   w_i(s) = s + d1 sin(pi s)/pi + d2 sin(2 pi s)/(2 pi),  |d1| + |d2| < 1,
# so in fdasrvf's convention the true warp is gamma_i = w_i^{-1}
# (f(gamma_i(t)) = C exp(A) g(t)).
# NHSN and ILI+ share the latent timing/intensity but differ: ILI+ peaks
# earlier, is broader, has its own noise, and its intensity is only partly
# correlated with NHSN's.  ILI+ has a longer record than NHSN.
#
# Off-season floor (the "+ 0.03" in g).  baseline = "scaled" (the original
# simulator) multiplies it by exp(A), so the flat early weeks reveal the
# season's intensity (peak ~ 31-39 x the September level; see the README
# section "Simulation caveat: early-season intensity leakage").
# baseline = "independent" (default) keeps the epidemic part C exp(A) (g - 0.03)
# but adds a floor C * 0.03 * exp(e_i), e_i ~ N(0, floor_sd^2), drawn per
# season and source independently of A.  The floor draws come from a separate
# RNG stream (seed + 1), so all other draws match the "scaled" simulation.
#
#' Simulate paired NHSN-like and ILI+-like seasons with known phase and amplitude.
#'
#' Draws shared latent season characteristics (timing d1/d2, log intensity A, width, secondary-wave
#' weight b) and generates noisy NHSN counts (last n_nhsn seasons) and ILI+ curves (all n_ili seasons)
#' on an M-point grid, together with the true warps and parameters (see the file header for the model).
#' rho_phase_amp (default 0) induces correlation between latent timing d1 and log intensity A
#' (positive rho: later seasons are larger).  With rho = 0 the random draws are identical to the
#' original simulation.  Calls set.seed(seed), so the global RNG state is changed.
#'
#' @param n_ili  Integer, number of ILI+ seasons simulated (the full record); default 16.
#' @param n_nhsn  Integer <= n_ili, number of NHSN seasons; they are the LAST n_nhsn of the ILI+ seasons
#'   (default 8).
#' @param M  Integer, number of weekly grid points per season (default 52); time grid is seq(0, 1, M).
#' @param seed  Integer random seed passed to set.seed() (default 2026).
#' @param start_year  Integer, first calendar year of the first season; seasons are labelled
#'   "YYYY-YY" starting at start_year (default 2009 -> "2009-10", ...).
#' @param rho_phase_amp  Numeric in (-1, 1), target correlation between later timing (-d1) and log
#'   intensity A, i.e. cor(d1, A) = -rho; 0 (default) = independent timing and intensity.
#' @param baseline  "independent" (default): off-season floor drawn independently of the season
#'   intensity; "scaled": floor multiplied by exp(A) as in the original simulator (reproduces earlier
#'   results exactly, but the early weeks then reveal the intensity).
#' @param floor_sd  Numeric >= 0, default 0.25: SD of the log floor multiplier exp(e_i) per season and
#'   source; used only when baseline = "independent".
#' @return A list with elements:
#'     - `nhsn`  matrix (M x n_nhsn), simulated NHSN admissions (non-negative, rounded counts);
#'       colnames = NHSN season labels.
#'     - `ili`  matrix (M x n_ili), simulated ILI+ values (non-negative, continuous); colnames = all
#'       season labels.
#'     - `nhsn_seasons`  character (n_nhsn), NHSN season labels (colnames of nhsn).
#'     - `ili_seasons`  character (n_ili), ILI+ season labels (colnames of ili).
#'     - `time`  numeric (M), the unit time grid seq(0, 1, length.out = M).
#'     - `truth`  list of the generating quantities:
#'         - `gamma_nhsn`  matrix (M x n_nhsn), true NHSN warps gamma_i = w_i^{-1} on the grid
#'           (fdasrvf convention); colnames = NHSN seasons.
#'         - `gamma_ili`  matrix (M x n_ili), true ILI+ warps; colnames = all seasons.
#'         - `registered_nhsn`  matrix (M x n_nhsn), noise-free NHSN curve on registered time,
#'           15000 exp(A_H) g(t) ("scaled") or 15000 exp(A_H) (g(t) - 0.03) + floor_H ("independent").
#'         - `params`  data.frame (n_ili rows), one row per season with columns: `season` (label),
#'           `d1`, `d2` (shared latent timing coefficients), `A` (shared log intensity), `width`
#'           (peak width), `b` (secondary-wave weight in [0, 1]), `d1_H`, `A_H` (NHSN timing d1
#'           after noise/clamping and NHSN log intensity; NA for seasons without NHSN), `d1_L`,
#'           `A_L` (ILI+ timing d1 and log intensity), `floor_H`, `floor_L` (noise-free off-season
#'           floor level of each source; floor_H NA for seasons without NHSN).
#'     - `baseline`  character, the baseline option used.
simulate_flu_data <- function(n_ili = 16, n_nhsn = 8, M = 52, seed = 2026, start_year = 2009,
                              rho_phase_amp = 0, baseline = c("independent", "scaled"), floor_sd = 0.25) {
  baseline <- match.arg(baseline)
  set.seed(seed)
  t01 <- seq(0, 1, length.out = M)
  yrs <- start_year + 0:(n_ili - 1)
  seasons <- sprintf("%d-%02d", yrs, (yrs + 1) %% 100)
  fine <- seq(0, 1, length.out = 2001)

  # shape(t, width, b): registered times t (numeric vector), peak width, wave weight -> g(t) vector.
  shape <- function(t, width, b) exp(-0.5 * ((t - 0.45) / width)^2) + b * 0.35 * exp(-0.5 * ((t - 0.72) / 0.07)^2) + 0.03
  # timing_map(s, d): observed times s, coefficients d = c(d1, d2) -> registered times w(s) (vector).
  timing_map <- function(s, d) s + d[1] * sin(pi * s) / pi + d[2] * sin(2 * pi * s) / (2 * pi)
  # clamp_d(d): c(d1, d2) -> same, rescaled so |d1| + |d2| <= 0.85 (keeps w monotone).
  clamp_d <- function(d) if (sum(abs(d)) > 0.85) d * 0.85 / sum(abs(d)) else d
  # true_gamma(d): c(d1, d2) -> numeric (M), inverse timing map w^{-1} evaluated on t01.
  true_gamma <- function(d) stats::approx(timing_map(fine, d), fine, xout = t01)$y

  # Shared latent season characteristics.
  d1 <- stats::rnorm(n_ili, 0, 0.35); d2 <- stats::rnorm(n_ili, 0, 0.15)
  A <- stats::rnorm(n_ili, 0, 0.35)
  # d1 > 0 means an earlier season, so later-and-larger is a negative d1-A link.
  # (d1 and A both have SD 0.35, so this keeps SD(A) = 0.35 and cor = -rho.)
  if (rho_phase_amp != 0) A <- -rho_phase_amp * d1 + sqrt(1 - rho_phase_amp^2) * A
  width <- 0.085 * exp(stats::rnorm(n_ili, 0, 0.15))
  b <- stats::runif(n_ili)
  # Floor multipliers from a separate RNG stream (main stream left untouched).
  fmult <- matrix(1, n_ili, 2, dimnames = list(NULL, c("H", "L")))
  if (baseline == "independent") {
    old_seed <- get(".Random.seed", envir = globalenv())
    set.seed(seed + 1L)
    fmult[] <- exp(stats::rnorm(2 * n_ili, 0, floor_sd))
    assign(".Random.seed", old_seed, envir = globalenv())
  }
  # level(C, A, g, fm): scale C, log intensity A, shape values g, floor multiplier fm -> expected
  # curve.  "scaled": C exp(A) g (floor 0.03 scaled by exp(A)); "independent": epidemic part
  # C exp(A) (g - 0.03) plus a floor C * 0.03 * fm that does not depend on A.
  level <- function(C, A, g, fm) if (baseline == "scaled") C * exp(A) * g else C * exp(A) * (g - 0.03) + C * 0.03 * fm

  nhsn_idx <- (n_ili - n_nhsn + 1):n_ili
  H <- matrix(NA_real_, M, n_nhsn, dimnames = list(NULL, seasons[nhsn_idx]))
  L <- matrix(NA_real_, M, n_ili, dimnames = list(NULL, seasons))
  gamH <- regH <- H
  gamL <- L
  pars <- data.frame(season = seasons, d1 = d1, d2 = d2, A = A, width = width, b = b,
                     d1_H = NA, A_H = NA, d1_L = NA, A_L = NA, floor_H = NA, floor_L = NA)

  for (i in seq_len(n_ili)) {
    # ILI+: earlier (d1 shifted up), broader, partially correlated intensity.
    dL <- clamp_d(c(d1[i] + 0.15 + stats::rnorm(1, 0, 0.05), d2[i]))
    AL <- 0.85 * A[i] + stats::rnorm(1, 0, 0.12)
    gL <- level(2.0, AL, shape(timing_map(t01, dL), 1.3 * width[i], min(1, b[i] + stats::rnorm(1, 0, 0.1))), fmult[i, "L"])
    L[, i] <- pmax(gL * exp(stats::rnorm(M, 0, 0.05)) + stats::rnorm(M, 0, 0.02), 0)
    gamL[, i] <- true_gamma(dL)
    pars$d1_L[i] <- dL[1]; pars$A_L[i] <- AL
    pars$floor_L[i] <- level(2.0, AL, 0.03, fmult[i, "L"])
    if (i %in% nhsn_idx) {
      j <- match(i, nhsn_idx)
      dH <- clamp_d(c(d1[i] + stats::rnorm(1, 0, 0.05), d2[i]))
      AH <- A[i] + stats::rnorm(1, 0, 0.12)
      reg <- level(15000, AH, shape(t01, width[i], b[i]), fmult[i, "H"])
      gH <- level(15000, AH, shape(timing_map(t01, dH), width[i], b[i]), fmult[i, "H"])
      H[, j] <- round(pmax(gH * exp(stats::rnorm(M, 0, 0.05)) + stats::rnorm(M, 0, 40), 0))
      gamH[, j] <- true_gamma(dH)
      regH[, j] <- reg
      pars$d1_H[i] <- dH[1]; pars$A_H[i] <- AH
      pars$floor_H[i] <- level(15000, AH, 0.03, fmult[i, "H"])
    }
  }
  list(nhsn = H, ili = L, nhsn_seasons = colnames(H), ili_seasons = colnames(L), time = t01,
       truth = list(gamma_nhsn = gamH, gamma_ili = gamL, registered_nhsn = regH, params = pars),
       baseline = baseline)
}
