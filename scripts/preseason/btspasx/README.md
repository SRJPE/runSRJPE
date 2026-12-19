# BT-SPAS-X: capture probability (pCap) and abundance

This directory contains juvenile abundance estimated at each rotary screw trap, by week, from the catch and the trap's efficiency trials. The model code is in [SRJPEmodel](https://github.com/SRJPE/SRJPEmodel) (`fit_pCap_model()`, `fit_abundance_model_BUGS()`). These scripts fit the models and save what the rest of the repository reads.

Two models are fit in turn:

- **pCap** (Stan, rstan): capture probability from the efficiency trials. Three fits: all sites, Knights Landing and Tisdale (one-site models). They are always refit in full.
- **Abundance** (WinBUGS): weekly abundance (all runs) for one site and run year, using its pCap fit. Needs WinBUGS 1.4.3 on Windows (README, "Setup").

The spring-run share (PLAD) is applied downstream.

## Run order

| Run | How | `refit_scope` | Abundance fits | Output folders (dated by) | Fits on Google Drive (`jpe-model-output-storage/0.0.0/`) |
|---|---|---|---|---|---|
| Preseason, once | step 1 of `scripts/preseason/run_preseason_models.R` | `all_history` (default) | Every complete past season; pCap and abundance use no data from the run year | the day it runs | `preseason-btspasx/` |
| Each forecast date | step 1 of `scripts/forecast/run_forecast.R` | `current_year` | Every site with catch in the run year so far | `forecast_issue_date` | `<month>/btspasx/` |

The scope is set by the `BTSPASX_REFIT_SCOPE` environment variable, which the control scripts set. A season fit uses whatever `SRJPEdata` holds when it runs, not cut at the forecast's data week (README, "Known V1 limitation"). The WY 2027 preseason run (2026-12-15) is frozen: `past_btspasx_dir` in `config/forecast_config.R` points to it.

## Steps

| Step | What | Writes (`data/btspasx/`) |
|---|---|---|
| `01_fit_btspasx.R` | Fits pCap, then abundance for each site and run year; screens every fit with `SRJPEmodel::compute_diagnostics()` (a fit that misses a threshold is flagged, not stopped) and uploads each fit as `.rds` | `pcap_run_<date>/`: `kl_pcap_prior.csv` (the survival model's pCap prior), `pcap_diagnostics.csv`. `abundance_run_<date>/`: one `.csv.gz` of weekly abundance draws per site and run year, `fit_index.csv` (one row per fit: file, weeks fit and with catch, data and model versions, diagnostics), `parameter_diagnostics.csv`, `kl_weekly_pcap.csv` |
| `02_export_btspasx_summaries.R` | Summaries of one abundance run (default: `past_btspasx_dir`) | `btspasx_weekly_<date>.csv`, `btspasx_annual_<date>.csv` |

The full list of outputs and their columns is in the header of `01_fit_btspasx.R`.

## Who reads the outputs

- **Forecast** (`scripts/forecast/forecast_functions.R`): the season fit (`abundance_run_<forecast date>/`) is the `btspasx` abundance to date; the preseason run rescales the `low`, `medium` and `high` capture probability scenarios.
- **Stock-recruit** (`scripts/preseason/stockrecruit/`) and **in-season timing** (`scripts/preseason/inseason/`): the preseason run, × PLAD, for past juvenile totals and timing.
- **Survival refit** (`scripts/preseason/survival/refit/05`, `06`): `kl_pcap_prior.csv` and `kl_weekly_pcap.csv`.
