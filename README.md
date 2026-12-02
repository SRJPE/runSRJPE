# runSRJPE

R code for the Sacramento River spring-run Chinook salmon Juvenile Production Estimate (JPE): the number of spring-run juveniles (young of year) forecasted to reach the Delta in a given run year.

This repository contains all code needed to produce a JPE and does not include model modifications or development that may be happening in the background. 

For WY 2027, we internally have been calling this **JPE version 1 (V1)**. The goal is for V1 to be self-contained: every model's code, fits and inputs live here, with nothing pulled from other repositories at run time. Currently this goal has been met except for the PLAD model results which cannot be reproduced and we rely on model output being shared manually by Noble Hendrix. 

Other SRJPE repositories (stock-recruit, in-season, survival, PLAD, and other branches of this one) may hold additional exploratory work that is not part of V1.

## V1: the WY 2027 modeling suite

The version of the JPE modeling suite we will run for WY 2027 is set and currently referred to as **V1**.

The [SR JPE Independent Peer Review](https://deltacouncil.ca.gov/delta-science-program/spring-run-juvenile-production-estimate-independent-peer-review) serves as the best resource for model documentation. Manuscripts are in development but not yet complete. In some cases, modifications to the models have been made since the peer review and are described below.

| Component | V1 specification |
|---|---|
| Survival | A telemetry-based Stan model (survival and travel time) with continuous discharge and fork length as covariates. For fish smaller than the tagged fish (under 70 mm), survival is extrapolated with a Lorenzen size-mortality function whose exponent is estimated from existing Sacramento CWT release and recovery data. |
| In-season | A "checkpoint" model that provides run timing. |
| PLAD | No changes from the peer review report. |
| Stock-recruit | A no-covariate model. |
| JPE.stan | The model that pulls it all together. Its only change is the removal of survival, which moved into R for a cleaner workflow. |
| Forecasting covariates | For survival: low, medium and high flows plus an "analog" weighting of historical years. The low, medium and high flows are updated with actual flow data up to the forecast date. For abundance: low, medium and high capture probabilities plus the season's BT-SPAS-X fit. See "Forecast scenarios" below. |
| BT-SPAS-X (pCap and abundance models) | No changes since the manuscript was submitted. pCap and abundance are fit to all past years before the season. On every forecast date, pCap is refit with the season's efficiency trials so far and abundance is fit to the season so far; this is the fourth capture probability result, `btspasx`. |

**V2** covers everything exploratory, conceptual or in progress, including:

- an integrated model framework combining capture probability, abundance, in-season timing and physics-based priors;
- a log-transformed flow effect on capture probability;
- integrating additional CWT data into survival modeling.

## How the forecast works

For each tributary, `scripts/forecast/stan/JPE.stan` combines three inputs to estimate the season's total outmigrants at the rotary screw trap (RST):

- a **stock-recruit prior** on the season total, from spawner counts and the stock-recruit model;
- a **timing prior** on the share of the run passed so far, from the in-season timing model (past seasons only);
- the **abundance to date** using the season's pCap and abundance (BT-SPAS-X) fit. The option to run under three different capture probability conditions is available (low, medium, high). 

Survival from the RST to the Delta is then applied week by week to the posterior draws, under four discharge scenarios. This gives the Delta JPE. Travel time spreads it over the weeks it arrives.

Forecasts are made on five dates: January 15, February 19, March 19, April 16 and May 14.

## Forecast scenarios

Each forecast date gives **16 results**: 4 capture probability results × 4 discharge scenarios. Every forecast date produces all 16, with the same names in every results table (`capture_probability_scenario`, `discharge_scenario`; see `results/results.md`).

**Capture probability (abundance to date at the trap).** `JPE.stan` is fit once for each.

| `capture_probability_scenario` | Abundance to date |
|---|---|
| `low` | Catch to date × PLAD spring-run share, divided by the 10th percentile of the trap's past efficiency trials (`efficiency_low_quantile`). The lowest capture probability produces the **most** fish. |
| `medium` | The same, divided by the mean efficiency of the trap's past trials. |
| `high` | The same, divided by the 90th percentile of the trap's past trials (`efficiency_high_quantile`). The highest capture probability produces the **fewest** fish. |
| `btspasx` | The season's BT-SPAS-X fit to date × PLAD spring-run share. The pCap models are refit with the season's efficiency trials so far, and abundance is fit to the season so far, by step 1 of `scripts/forecast/run_forecast.R` on each forecast date. A fitted estimate using real-time data and not a "scenario". |

`low`, `medium` and `high` use only earlier run years' efficiency trials. The season's own trials enter only through `btspasx`.

A trap with no abundance to date is forecast from its stock-recruit and timing priors alone. In `low`, `medium` and `high` this means no catch yet. In `btspasx` it means no BT-SPAS-X fit for the trap this season (for example too few weeks or efficiency trials early in the season). `btspasx` never borrows a number from the other three, so it is purely the fit (decided 2026-11-30). `observed` in `trap_forecasts.csv` and `summary.csv` says which traps were forecast from priors alone in each version.

**Discharge (survival to the Delta).** Applied to each of the four model fits after fitting.

| `discharge_scenario` | Monthly maximum discharge for the months ahead |
|---|---|
| `dry` | The 16th percentile of each gauge's monthly maximum over past complete seasons. |
| `average` | The 50th percentile. |
| `wet` | The 84th percentile. |
| `similar past years` | A past season, sampled per draw, weighted by how closely its discharge to date matches this season's. |

Months before the forecast month use the season's observed discharge.

**This produces 16 results per forecast date** (one row each in `delta_headline.csv`):

| | `dry` | `average` | `wet` | `similar past years` |
|---|---|---|---|---|
| **`low`** | low · dry | low · average | low · wet | low · similar |
| **`medium`** | medium · dry | medium · average | medium · wet | medium · similar |
| **`high`** | high · dry | high · average | high · wet | high · similar |
| **`btspasx`** | btspasx · dry | btspasx · average | btspasx · wet | btspasx · similar |


## How to run a forecast

Two control scripts run everything, and the settings for each run are in `config/forecast_config.R`.

**Preseason: once before the season** (when the season's adult counts are available):

1. Run `source("scripts/preseason/run_preseason_models.R")`. It fits pCap and abundance to every past year, then the stock-recruit and in-season timing models, and writes their draws to `data/`. Survival is switched off by default: `data/survival/` already holds the WY 2027 model fit by Bill Pine in November 2026.
2. The script stops after the pCap and abundance fits. Set `past_btspasx_dir` in the config to the new `data/btspasx/abundance_run_<date>/` folder, set `.run$btspasx <- FALSE` at the top of the script, and run it again.

**For each forecast date:**

1. Edit `config/forecast_config.R`: `run_year`, `forecast_issue_date` (one of the five dates) and `tributaries`.
2. Run `source("scripts/forecast/run_forecast.R")`. Step 1 refits pCap and fits abundance to the season so far (Windows with WinBUGS; see "Setup"), writing `data/btspasx/pcap_run_<forecast date>/` and `abundance_run_<forecast date>/`, named by `forecast_issue_date`. Step 2 makes the forecast from that folder (or the one `inseason_fit_dir` in the config names) and stops if it is missing. Each step has a switch in `.run` at the top of the script, so the season fit can run the day before (step 2 off), or the forecast can be rerun without refitting (step 1 off). Set `.run$upload_to_drive <- FALSE` for a hindcast or test run.

Outputs go to `results/<run_year>_<forecast_issue_date>/` (see `results/results.md`). `scripts/scripts.md` gives an overview of the scripts, and each `scripts/preseason/` folder's README describes its steps.

**Model fits and Google Drive (WY 2027).** Each time a script fits a model it uploads the fit as an `.rds` file to the model output Google Drive (`jpe-model-output-storage/0.0.0/`) and writes what the next step needs as `.csv`, committed to git. Later steps read the CSVs; nothing is saved as `.rds` or `.Rdata` in the repository. Done for BT-SPAS-X (`preseason-btspasx/`, or `<month>/btspasx/` for a season fit), stock-recruit (`stockrecruit/`) and the in-season timing model (`inseason/`), with `scripts/gdrive_functions.R`. File names are `date-model-component[-runyear][-stream-site][-scenario]-version.rds`, dated by the forecast date for season fits and by the fit date for preseason models. A failed upload warns, and the script stops at the end listing it. Still marked `# TODO (Google Drive)`: the JPE forecast's outputs, and the survival downloads (survival was not refit in V1; its fits were uploaded by hand).

## Inputs from other repositories

The one input V1 still takes from outside this repository is PLAD's output (the June 2026 release): `SRforklength_<site>.csv` (fork length, in git) and `<site>/propSR_<year>.csv.gz` (spring-run share draws, in git; converted from PLAD's `.rds` files by `data-raw/convert_plad_share_to_csv.R`), in `data/plad/`. `data/data.md` lists every data folder.

## Setup

- R 4.4 or later.
- Packages: `SRJPEdata`, `SRJPEmodel`, `cmdstanr` (with CmdStan), `posterior`, `rstan`, `R2WinBUGS`, `googledrive`, `here`, `tidyverse`. Versions are not pinned (no `renv.lock` yet).
- Google Drive: requires access to the `jpe-model-output-storage` folder. Add a shortcut to the folder in your "My Drive". The fitting scripts sign in with `gd_auth()` (a browser the first time; the token is cached). Add `GDRIVE_EMAIL=<your Google account>` to `~/.Renviron` so `Rscript` runs pick the account without a prompt.
- WinBUGS 1.4.3, for BT-SPAS-X (preseason step 1, and step 1 of `forecast/run_forecast.R` on every forecast date). To install it:
  1. Download WinBUGS 1.4.3 and the free immortality key from the BUGS Project pages of the MRC Biostatistics Unit (mrc-bsu.cam.ac.uk).
  2. Install it, then open WinBUGS and apply the key (open the key file, then `Tools > Decode > Decode All`).
  3. Add the install folder to `~/.Renviron`, e.g. `WINBUGS_DIR=C:/Users/User/Documents/WinBUGS14`, and restart R. If `WINBUGS_DIR` is not set, `btspasx/01_fit_btspasx.R` looks in `data-raw/WinBUGS14/`, which git ignores.

  WinBUGS runs on Windows. `SRJPEmodel::fit_abundance_model_BUGS()` does not pass `useWINE` to `R2WinBUGS::bugs()`, so running it on macOS or Linux under Wine would need a change in SRJPEmodel.

## License

GNU General Public License v3.0; see `LICENSE`.

## Contact

Alex Vaisvil, alexander.vaisvil@water.ca.gov; Liz Stebbins, lstebbins@flowwest.com
