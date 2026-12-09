# R/: model code

All reusable functions live here. There are no stand-alone scripts in this folder; the
`run_*.R` scripts in `scripts/` load every file with
`for (f in list.files("R", full.names = TRUE)) source(f)` and call these functions.

## Shared building blocks (used by every model)

| File | What it does |
|---|---|
| `utils.R` | Small helpers: `%||%`, mapping times to [0, 1], interpolation, warp inversion, RMSE / MAE |
| `preprocess.R` | Input validation, resampling 52/53-week seasons onto a common grid, source-specific Q95 scaling |
| `registration.R` | Elastic (SRVF) registration with `fdasrvf`: Karcher-mean template, per-curve warps, and the warping convention used to invert them |
| `representations.R` | Amplitude FPCA of aligned curves (in function space, so prefix fitting stays linear) and phase PCA of the CLR-transformed warps; maps scores back to curves |
| `data_fetch.R` | Downloads or reuses cached NHSN and ILI+ data (national, state, historical), splits into seasons, builds (week x season) matrices per geography |
| `plots.R`, `plots_hier.R` | Diagnostic plots (base graphics, PNG output) for the base and hierarchical models |
| `plots_bayes_registration.R` | Warping-function plots for the empirical-Bayes pooled model: `bayes_warp()` (the warp a score vector implies), `plot_bayes_registration()` (training warps, prior over warps, posterior warps by weeks observed, held-out season's own warp via `held_out_warp()`) |

## Models

### 1. Base frequentist model: `fit.R`, `predict.R`, `validate.R`

- **`fit_curve_model()`** registers NHSN (and optionally ILI+) seasons, builds amplitude
  and phase bases, and fits a **ridge transfer** from ILI+ scores to NHSN scores on
  overlapping seasons. The transfer is used for a component only if it cuts
  leave-one-season-out error by at least 5%.
- **`predict_partial_curve()`** estimates the warp from the observed prefix (scale-only
  template match), then the amplitude scores given that warp, each with its own prior.
  Returns the full-season forecast, a combined observed + forecast curve, diagnostics, and
  warnings.
- **`validate.R`** is the retrospective validation (LOSO and rolling origin) with all
  scaling, registration, bases and penalties refitted in each fold.

### 2. Joint phase-amplitude: `joint.R`

Optional (`phase_amp = "joint"`). Treats `theta = (c, xi)` as one vector with a Gaussian
prior whose cross-covariance comes from the training seasons, and fits both to the prefix
at once. For fixed phase the amplitude problem is quadratic, so it is profiled out in
closed form. This uses phase-amplitude correlation (e.g. earlier seasons being larger).

### 3. Hierarchical model: `hierarchical.R`, `plots_hier.R`

Pools national and state NHSN curves. Each geography is scaled by its own Q95, then all
share one template, one amplitude basis and one phase basis. Scores follow crossed random
effects (an overall mean, a geography effect and a season effect shared across
geographies), so a geography with few seasons borrows strength from the others.

### 4. Pooled model: `pooled.R`

Every curve set (source x geography, e.g. NHSN nation, ILI+ California) is Q95-scaled and
treated as an exchangeable realisation of one shape process: one template, one amplitude
FPCA, one phase PCA, no geography effects. Penalties are tuned by leave-one-season-out.
The size of the national epidemic comes only from national NHSN. Two pools are used:
`nhsn` (nation + states) and `all` (NHSN + ILI+).

### 5. Empirical-Bayes pooled model: `bayes_pooled.R` (the main model)

Built on the pooled shape model. The prior on `theta` is a Gaussian with the empirical
mean and full covariance of the pooled training scores. The observed prefix enters through
a likelihood, and the posterior is sampled by Metropolis MCMC (3000 burn-in iterations, 1000
draws kept, thinning 10). Key functions: `fit_bayes_pooled()`, `bayes_posterior()`,
`bayes_predict()`, `bayes_trajectories()` (rebuilds trajectories from stored draws),
`validate_bayes_pooled()`.

Likelihood options (argument `likelihood`):

| Name | Observation model |
|---|---|
| `gaussian` | Gaussian on the scaled curve, variance `a + b f + c f^2` |
| `negbin` | Negative binomial on counts, squared CV `k0 + k1 / f` |
| `ar1` | AR(1) log-scale deviations of constant size; noise parameters fitted to every curve in the pool (see below) |
| `ar1_target` | Same, with noise parameters fitted to the national NHSN training seasons only |
| `ar_lds_pool` | AR(1) with a level-dependent deviation size, parameters fitted to every curve in the pool (the best LOSO score so far, in the `nhsn` pool) |
| `ar_lds` | Same, hybrid: the shape of the size-versus-level curve comes from the pool, the overall size, persistence and reporting noise from national NHSN |
| `ar_lds_target` | Same, all parameters fitted to national NHSN only |

Sampler (argument `sampler` of `bayes_posterior()`, `bayes_predict()` and
`validate_bayes_pooled()`): `"rwm"` is a random walk with a proposal shaped by the Hessian
at the posterior mode and an adaptive step size. `"adaptive"` also re-estimates the
proposal covariance from the chain during burn-in (adaptive Metropolis, Haario, Saksman &
Tamminen 2001), then freezes it. The default is `"adaptive"` for the AR(1) likelihoods and
`"rwm"` for `gaussian` and `negbin`. Runs made before 2026-12-02 used `"rwm"` throughout, so
pass `sampler = "rwm"` to reproduce their saved draws.

Settings worth knowing: `n_amp_components` (Ka) and `n_phase_components` (Kp), passed
through `fit_bayes_pooled()` (default 3 each; Ka = 4 was tried in the `all` pool), and the
pool (`nhsn` or `all`), chosen through the `pools` argument of `validate_bayes_pooled()`.

### 6. AR(1) noise models: `bayes_ar1.R`

Replaces independent weekly noise with a smooth, persistent deviation on the log scale
(`log(x + c0) = log(f + c0) + d_t + e_t`, where `d_t` is AR(1) and `e_t` is small reporting
noise). The shape layer is unchanged; only the observation model differs. Forecast
trajectories start at the last observation and the offset decays at rate `rho`. This was
written to fix unrealistic trajectories. The `_target`
variants fit the noise parameters to national NHSN training seasons only; the others use
every curve in the pool. The `ar_lds*` variants let the deviation size depend on the level
of the curve: `s(x)^2 = s_inf^2 + s_0^2 c1 / (x + c1)`, large off-season and `s_inf` near the
peak (the floor `c0` is fixed at 0.005, which stops the fit from collapsing). Parameters are
fitted by maximum likelihood with a Kalman filter.

### 7. Closeness-filtered forecasts: `bayes_filter.R`

Keeps only the sample trajectories closest to the last few observed weeks (mean absolute
error over a window). Three variants: `post` (all posterior trajectories, reference),
`postfilt` (closest subset of the posterior), `abc` (closest subset of prior draws, no
likelihood or MCMC). Finding: filtering the posterior makes essentially no difference
overall, and it only helps one week ahead.

## Simulation

| File | What it does |
|---|---|
| `simulate.R` | Synthetic NHSN-like and ILI+-like seasons with known timing, intensity, width and a secondary wave. `baseline = "independent"` (default) uses an off-season floor that does not depend on season intensity; `"scaled"` is the original, which leaked intensity into early weeks |
| `simulate_hier.R` | Synthetic national + state seasons that share latent characteristics, with Poisson counts so small states are noisier |

## Dependencies

R >= 4.5, `fdasrvf` (registration, warping, smoothing), and `epidatr` + `dplyr` for
`data_fetch.R` only. `bayes_pooled.R` uses `coda` (effective sample size), and the run
scripts use `posterior` (R-hat, `run_bayes_pooled.R`) and `jsonlite`
(`export_trajectory_explorer.R`). Everything else is base R (`stats`, `graphics`,
`grDevices`, `utils`, `parallel`).
