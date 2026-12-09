# Shape modeling for partially observed influenza seasons

Forecasting the rest of a flu season from its beginning, using the *shape* of past seasons.

> This file is a short overview. The older, much longer methods write-up for the frequentist
> model and its extensions is now `README_full.md`. Per-folder details are in `R/README.md`
> (code and models), `data/README.md` (data files) and `scripts/README.md` (run scripts and
> their arguments).
>
> **Interactive trajectory explorer:** <https://claude.ai/artifact/JfVNijYSLWoB79FNvK5W7Q>
> shows held-out forecasts as individual sample trajectories fanning off the observed data
> (see [Trajectory explorer](#trajectory-explorer) below). The link is private: it opens only
> for its owner until it is shared from the page's Share menu.

## The problem

Each winter, weekly flu hospital admissions (NHSN) rise to a peak and fall. At any point in
the season we want a forecast of the weeks still to come, with honest uncertainty. The
history is short: usable NHSN admissions start with the 2022-23 season (the data file goes
back to 2020-08, but 2020-21 and 2021-22 peak at only 765 and 3,446 admissions, and the
pipeline starts at 2022-23), so there are 4 complete national seasons to learn from. Two
ideas make this workable:

1. **Seasons share a shape.** Seasons differ in *when* they happen and *how big* they are,
   but share a common outline (rise, peak, decline).
2. **Other curves also carry shape.** State NHSN curves and ILI+ curves (a flu-like-illness
   signal adjusted by test positivity: Delphi data from 2016-10, extended back to 1997 for
   the nation with the Reich Lab `iddata` history) have the same kind of shape. Borrowing
   them gives many more curves to learn the shape from, even though they are on different
   scales. A full fit uses 203 NHSN curves (nation plus 50 states and DC) and, with the
   historical file merged, 20 national ILI+ seasons.

## The modeling idea

**1. Separate timing from size (registration).** Every curve is scaled by its own
95th percentile (Q95), then elastically time-warped (SRVF, via `fdasrvf`) onto a common
template, the Karcher mean. Each curve then splits into two parts:

- **Phase**: a warp `gamma` saying *when* things happen (early or late, fast or slow).
- **Amplitude**: the aligned curve `f(gamma(t))`, saying *how large and what outline*.

**2. Compress each part with PCA.**
- Amplitude: functional PCA of the aligned curves, `mu(u) + sum_k xi_k phi_k(u)`
  (Ka components).
- Phase: PCA of the centred log-derivative (CLR) of each warp, so any score vector maps
  back to a valid increasing warp (Kp components).

A season is then described by a short vector of scores, `theta = (c, xi)` (phase scores,
amplitude scores). Typical sizes are Kp = 3 and Ka = 3 or 4.

**3. Fit the scores to the observed part of the season.** Given the first `n` weeks, find
the `theta` whose full-season curve best matches them. Then the forecast is the rest of
that curve, converted back to counts by multiplying by the national NHSN Q95. Prior
information on `theta` keeps the fit sensible when few weeks are available.

**4. Make it Bayesian (the main line of work).** The prior is a Gaussian
`theta ~ N(m, Sigma)` whose mean and full covariance are taken from the training scores
(empirical Bayes). The phase-amplitude cross-covariance is kept, so earlier seasons being
larger, for example, is used. The observed prefix enters through a likelihood and the
posterior is sampled by Metropolis MCMC: a random walk with a Hessian-based proposal for the
Gaussian and negative binomial models, and adaptive Metropolis (the default since
2026-12-02) for the AR(1) models. Each posterior draw gives a forecast trajectory with
observation noise added. We have tried several observation-noise models: Gaussian, negative
binomial, AR(1) deviations on the log scale (so trajectories start at the last observation
and look like real seasons), and AR(1) with a deviation size that depends on the level of
the curve (large off-season, smaller near the peak).

## How the model grew

| Stage | What it adds |
|---|---|
| Base model | Phase and amplitude predicted separately; optional ILI+ prefix via ridge-regression transfer. Frequentist. |
| Joint | Phase and amplitude fit together with a prior that includes their correlation |
| Hierarchical | Pools national and state NHSN curves, with per-geography effects |
| Pooled | Every curve (NHSN and ILI+, nation and states) treated as one exchangeable shape process, no hierarchy |
| Empirical-Bayes pooled | Bayesian version of the pooled model with posterior sampling and calibrated intervals |
| AR(1) noise | Smooth, persistent log-scale deviations so trajectories start at the last observation and look realistic |
| Level-dependent AR(1) | The deviation size shrinks near the peak, which removes the inflated upper tail there |
| Adaptive sampler | Adaptive Metropolis proposal, which gives far better MCMC mixing for the AR(1) models |

Details for each are in `R/README.md`.

## How it is evaluated

- **Simulation first.** The simulators create seasons with known phase and amplitude so the
  machinery can be checked before touching real data. (A flaw in the first simulator,
  early-season intensity leakage, is described in the old README.)
- **Real data validation**, with everything refitted inside each fold:
  - **LOSO**: hold out each NHSN season, train on the rest.
  - **Rolling origin**: train only on earlier seasons.
- **Forecasts** are 1 to 4 weeks ahead, issued from every prefix of 5 to 34 weeks.
- **Scoring**: weighted interval score (WIS) over the 23 FluSight quantiles, and 50% / 95%
  coverage, compared with the FluSight-style flat baseline (relative WIS < 1 beats it).

## Headline results so far

Relative WIS = WIS divided by the FluSight flat-baseline WIS (lower is better; below 1 beats
the baseline). Full tables are in `pooled_bayes_ar1_summary.md` (AR(1) models, sections
9-11), `bayes_pooled_results_2026-11-17.md` and `bayes_pooled_ka4_takeaways.md`.

| Model | LOSO | Rolling |
|---|---|---|
| NHSN pool, level-dependent AR(1), adaptive sampler (`bayes_nhsn_ar_lds_pool`) | **0.636** | 0.655 |
| NHSN + ILI+ pool, level-dependent AR(1), adaptive sampler (`bayes_all_ar_lds_pool`) | 0.704 | **0.538** |
| NHSN pool, negative binomial (best before the AR(1) models) | 0.720 | 0.759 |
| NHSN + ILI+ pool, negative binomial | 0.871 | 0.714 |

- All Bayesian configurations beat the flat baseline overall in both LOSO and rolling
  validation. The Bayesian model is much better than the earlier penalized pooled model,
  which is not competitive with the baseline on its own point forecasts.
- The AR(1) models fix the 1-week-ahead forecast: LOSO relative WIS is about 0.63-0.80 for
  the main AR(1) models, against about 1.0 for the Gaussian and negative binomial models,
  because trajectories start at the last observation.
- The level-dependent deviation removes the inflated upper tail around the peak: the 97.5%
  quantile 4 weeks ahead is about the true season peak, against 1.2-2.1 times the peak for
  the constant-size AR(1).
- ILI+ helps most when NHSN history is short (the `all` pool is best in rolling origin, the
  `nhsn` pool in LOSO).
- The adaptive sampler cuts the share of poorly mixed runs (minimum ESS below 50) from
  32-67% to 0-7%. 95% coverage is about nominal overall.
- Open problems: around the peak (LOSO), relative WIS is still only about 0.84-0.87 with
  95% coverage 0.88-0.90; some early-season trajectories still grow faster than any observed
  national week; and 2024-25's double peak is not captured (see `shape_components_notes.md`).

Caveat: there are only 4 LOSO folds and 2 rolling folds, so small differences between
configurations are suggestive at best, and rolling rankings in particular are fragile.

## Trajectory explorer

<https://claude.ai/artifact/JfVNijYSLWoB79FNvK5W7Q> (private link; see the note at the top)

An interactive page for judging whether forecast trajectories look like real seasons. It
shows the leave-one-season-out forecasts of 10 model configurations (Gaussian, negative
binomial, AR(1) and level-dependent AR(1)) as up to 100 sampled trajectories per forecast,
for each held-out season (2022-23 to 2025-26) and each prefix length (5-34 weeks observed).
Controls: season, model (one or all), weeks observed (with a play button), full trajectories
or the underlying shape curves, number of lines, an overlay of the mean of the trajectories,
an option to draw each draw's fitted shape across the already-observed weeks, a
4-weeks-ahead zoom, and showing or hiding what actually happened. Hovering a line picks it
out.

The Gaussian and negative binomial configurations come from the Ka = 4 run
(`output/bayes_pooled_ka4`, so the `all` pool uses four amplitude components); the AR(1)
ones use Ka = 3. To rebuild the data: `Rscript scripts/export_trajectory_explorer.R`
(needs `jsonlite`). It writes `traj_<season>.json` and one `traj_<season>__<config>.json`
per season and model to `output/trajectory_explorer/`, next to the page itself
(`trajectory_explorer.html`); republishing the page together with those files updates the
shared link.

## Repository layout

```
R/                      model code: all functions (no scripts that run on their own)
data/                   cached NHSN and ILI+ downloads (CSV) + snapshot timestamps
output/                 results, plots, and .rds files, one subfolder per run (not described
                        further); output/trajectory_explorer/ holds the explorer page and its data
scripts/                entry-point scripts (run_*.R and export_trajectory_explorer.R); each runs one
                        study and writes to output/<name>/
output_*_log.txt        console logs saved from the runs
*_takeaways.md, *_notes.md, *_findings.md, shape_plan.md, pooled_bayes_ar1_summary.md
                        write-ups: plan, results, and analysis notes (see list below)
README.md               this overview
README_full.md          original long methods README (frequentist model and its extensions)
```

### Run scripts (`scripts/`)

| Script | What it runs |
|---|---|
| `run_simulation.R` | Base model on simulated data, plus all checks |
| `run_real_data.R` | Base model on national NHSN and ILI+ |
| `run_joint_simulation.R`, `run_joint_real_data.R` | Joint vs separate phase-amplitude |
| `run_hier_simulation.R`, `run_hier_real_data.R` | Hierarchical nation + states |
| `run_real_data_pooled.R` | Frequentist pooled model, all curves |
| `run_bayes_pooled.R` | Empirical-Bayes pooled model. Arguments pick the variant: `ar1`, `ar_lds`, `ka4`, `reuse`, `pool=`, `lik=`, `sampler=`, `out=` (see `scripts/README.md`) |
| `run_bayes_filter.R` | Closeness-filtered / ABC forecasts on top of the Bayes model |
| `run_prior_predictive.R` | Prior predictive check for the EB pooled model: where each held-out season falls in the prior, and whether the shape space can reproduce it |
| `export_trajectory_explorer.R` | Writes the data files (JSON) for the trajectory explorer page from saved runs |

Run from anywhere, e.g. `Rscript scripts/run_bayes_pooled.R`; each script moves to the project root first, so `R/`, `data/` and `output/` stay where they are. Real-data scripts need
R >= 4.5, `fdasrvf`, and `epidatr` + `dplyr` for downloads; they fall back to the cached
CSVs in `data/` when offline. The Bayesian scripts also need `coda` and `posterior`, and
the explorer export needs `jsonlite`. Run times range from a few minutes to about an hour.

### Notes and findings

| File | Contents |
|---|---|
| `shape_plan.md` | Original specification for the frequentist model |
| `findings_prefix_fit.md` | Why LOSO forecasts don't trace the observed weeks (only 3 training seasons) |
| `ili_plus_history_findings.md` | How to get ILI+ before 2016 via Reich Lab `iddata` |
| `bayes_pooled_takeaways.md`, `bayes_pooled_results_2026-11-17.md` | EB pooled model results |
| `bayes_pooled_ka4_takeaways.md` | Four amplitude components in the `all` pool |
| `bayes_filter_takeaways.md` | Does filtering trajectories by closeness help? |
| `pooled_bayes_ar1_summary.md` | AR(1) and level-dependent AR(1) noise models and the adaptive sampler: model statement, full validation results, Q&A |
| `trajectory_realism_notes.md` | Why trajectories looked unrealistic, and the checks behind the AR(1) work |
| `trajectory_explorer_notes.md` | How the first version of the explorer was built (the page has since gained more models, a mean overlay and a full-season option; see the section above) |
| `shape_components_notes.md` | Should Ka and Kp be larger? |
