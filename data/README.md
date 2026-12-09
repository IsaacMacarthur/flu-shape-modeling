# data/: cached source data

Raw weekly series downloaded by `R/data_fetch.R` and cached here, so the real-data scripts
can be rerun offline against a fixed snapshot. Nothing in this folder is hand-edited.

Real-data scripts query the [Delphi Epidata API](https://cmu-delphi.github.io/delphi-epidata/)
(via `epidatr`) and overwrite these files. If the API is unreachable they fall back to the
cache with a warning.

## Files

| File | Columns | Contents |
|---|---|---|
| `nhsn_national.csv` | `date, value` | National weekly confirmed influenza hospital admissions (NHSN `confirmed_admissions_flu_ew`). Forecasting target. About 330 weeks from 2020-08 |
| `nhsn_states.csv` | `geo, date, value` | Same series for 56 geographies (lower-case codes, e.g. `ak`): the 50 states, DC and five territories (`as, gu, mp, pr, vi`). All start 2020-08. The scripts use the 50 states and DC |
| `nhsn_state_all_raw_probe.csv` | `geo, date, value` | Early unfiltered state-level pull used to check which geographies and weeks exist. Not read by the main scripts |
| `ili_plus_national.csv` | `date, value, ili, pct_positive` | National ILI+ = weighted ILI x clinical-lab % positive / 100 (`ili` and `pct_positive` are the two inputs). Delphi data, starts 2016-10 |
| `ili_plus_states.csv` | `geo, date, value, ili, pct_positive` | Same ILI+ for 51 geographies. Rhode Island and the territories other than Puerto Rico are absent, and New York appears only as `ny_minus_nyc` (the only New York series with clinical-lab data) |
| `ili_plus_national_historical.csv` | `date, value, ili, pct_positive, source` | Longer national ILI+ history from 1997, from the Reich Lab `iddata` S3 files (`source = "iddata_s3"`). `fetch_flu_data()` prepends it automatically to the weeks before the first Delphi week (2016-10). Pandemic seasons 2008-09 and 2009-10 are excluded by default. The file ends Sept 2023, but only the part before 2016-10 is used |
| `downloaded_at.txt` | text | Timestamp of the national NHSN / ILI+ download |
| `states_downloaded_at.txt` | text | Timestamp of the state NHSN download |
| `ili_states_downloaded_at.txt` | text | Timestamp of the state ILI+ download |

Dates are the Saturday ending each epidemiological week.

## Things to know

- **NHSN is short.** The scripts use seasons from 2022-23 (`first_season`), giving only 4
  national seasons. The files also hold 2020-21 and 2021-22, but those peak at only 765 and
  3,446 admissions (against 21,000-56,000 since), and 2020-21 is excluded explicitly. This
  is the main reason shape is borrowed from states and ILI+.
- **Some state-seasons are incomplete.** Among the 50 states and DC there are 36 missing
  (`NA`) weeks, 24 in 2023-24 and 12 in 2024-25, which make five state-seasons incomplete
  (Massachusetts and Minnesota in both seasons, West Virginia in 2024-25); they are dropped. A full fit therefore uses 203 NHSN curves in 52 sets (the nation with
  4 seasons, 49 states with 4, one with 3, two with 2). Weeks with zero admissions are
  common in small states and are kept.
- **ILI+ starts in 2016-10** (when the clinical-lab positivity signal begins). For the
  nation the historical file extends it back to 1997, which gives 20 complete national
  seasons for training (from 2003-04, after dropping 2008-09, 2009-10 and 2020-21); see
  `ili_plus_history_findings.md` in the project root. State ILI+ comes from Delphi only and
  has many missing weeks, so many state-seasons are incomplete and dropped.
- **Revisions.** Recent weeks and state data can be revised between downloads. The
  timestamp files tell you which snapshot a result came from. Result write-ups name the
  snapshot date (e.g. data snapshot 2026-11-27).
- **Snapshot currently here:** downloaded 2026-12-02. The `ili_plus_national_historical.csv`
  file is from 2026-11-17.
