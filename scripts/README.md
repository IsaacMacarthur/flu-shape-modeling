# scripts/: entry points

Each script runs one study. Run from anywhere, e.g. `Rscript scripts/run_bayes_pooled.R ka4`.
Each script first moves to the project root (the parent of this folder), so `R/`, `data/`
and `output/` resolve there, not here. See `README.md` in the project root for what each
script does; the arguments are listed below.

| Script | Arguments |
|---|---|
| `run_simulation.R`, `run_joint_simulation.R`, `run_hier_simulation.R` | `scaled`: use the original simulator (whose early weeks leak the season intensity). Output goes to `output/<name>/` instead of `output/fixed_<name>/` |
| `run_bayes_pooled.R` | `ka4`: four amplitude components in the `all` pool, output `output/bayes_pooled_ka4/`. `ar1`: AR(1) likelihoods `ar1`, `ar1_target`, output `output/bayes_pooled_ar1/`. `ar_lds`: level-dependent likelihoods `ar_lds`, `ar_lds_pool`, `ar_lds_target`, output `output/bayes_pooled_ar_lds/`. `reuse`: reload the saved validation (`validation_raw.rds`) instead of recomputing it. `pool=all` or `pool=nhsn`: run one pool. `lik=<name,name,...>`: run only those likelihoods. `sampler=rwm` or `sampler=adaptive`: override the default sampler (adaptive for AR(1) likelihoods, `rwm` otherwise). `out=<folder>`: output folder under `output/` |
| `run_bayes_filter.R` | `reuse`: reload the saved validation |
| `run_prior_predictive.R` | `target`: fit the noise to the national curves only, output `output/prior_predictive_target_noise/` |
| `run_bayes_registration_plot.R` | `[run_dir [config [season ...]]]`: the saved Bayes run to read (default `output/bayes_pooled_ar_lds_pool_nhsn_adaptive`), the configuration (default `bayes_nhsn_ar_lds_pool`) and the held-out seasons (default all). Writes `output/bayes_registration/warps_<config>_<season>.png` and a summary CSV; takes seconds |
| `export_trajectory_explorer.R` | `<run_dir>` or `<run_dir>@<config regex>`, repeatable: the saved runs to read and, optionally, which configurations to keep. Default: `output/bayes_pooled_ka4`, `output/bayes_pooled_ar1` and the `ar_lds_pool` configurations of the two adaptive-sampler runs |

Example, a single pool and likelihood with the default (adaptive) sampler, about 20 minutes:

```
Rscript scripts/run_bayes_pooled.R ar_lds pool=nhsn lik=ar_lds_pool out=bayes_pooled_ar_lds_pool_nhsn
```

`run_bayes_pooled.R` uses two worker processes (four exhausted memory on the development
machine) and takes about 50 minutes for the default two-likelihood run.
