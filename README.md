# runSRJPE

R code for the Sacramento River spring-run Chinook salmon Juvenile Production Estimate (JPE): the number of spring-run juveniles (young of year) forecasted to reach the Delta in a given run year.

This repository contains all code needed to produce a JPE and does not include model modifications or development that may be happening in the background. 

For WY 2027, we internally have been calling this **JPE version 1 (V1)**. The goal is for V1 to be self-contained: every model's code, fits and inputs live here, with nothing pulled from other repositories at run time. Currently this goal has been met except for the PLAD model results which cannot be reproduced and we rely on model output being shared manually by Noble Hendrix. 

Other SRJPE repositories (stock-recruit, in-season, survival, PLAD, and other branches of this one) may hold additional exploratory work that is not part of V1.

## WY 2027 preseason run (frozen)

The preseason fits below are the ones every WY 2027 forecast uses. `past_btspasx_dir` in `config/forecast_config.R` points to the BT-SPAS-X run below.

- **Data:** [SRJPEdata v2.1.0](https://github.com/SRJPE/SRJPEdata/tree/8deb437) (commit `8deb437`), with PLAD's June 2026 release (`data/plad/`). BT-SPAS-X ran on [SRJPEmodel](https://github.com/SRJPE/SRJPEmodel) commit `86fae08`, with rstan 2.39.1 and StanHeaders 2.39.2; stock-recruit and in-season on CmdStan 2.40.0. Every fit uses the one seed in `config/forecast_config.R` (`seed = 123`).
- **Fits:** Model fits are stored as `.rds` on the model output Google Drive, `jpe-model-output-storage/0.0.0/`, in the folder listed for each model. They are not in git.
- **Draws:** the posterior draws the forecast reads are `.csv` files in git.

| Model | Run on | Fits (Google Drive, `jpe-model-output-storage/0.0.0/`) | Draws (CSVs stored in this repository) | Committed |
|---|---|---|---|---|
| BT-SPAS-X pCap and abundance fit to historical data | 2026-12-15 | `preseason-btspasx/12152026-btspasx-*.rds` | Abundance: `data/btspasx/abundance_run_2026-12-15/`, has one `.csv.gz` per site and run year and are listed in `fit_index.csv`. Diagnostics: `fit_index.csv` (per fit), `parameter_diagnostics.csv`, and `data/btspasx/pcap_run_2026-12-15/pcap_diagnostics.csv`. pCap prior: `data/btspasx/pcap_run_2026-12-15/kl_pcap_prior.csv`. Summaries: `data/btspasx/btspasx_{annual or weekly}_2026-12-15.csv` | `c9e61a9` |
| Stock-recruit | 2026-12-15 | `stockrecruit/12152026-stockrecruit-*.rds` | `data/stockrecruit/stock_recruit_draws.csv`. The model used for each tributary is in `stock_recruit_fits.csv`. Juvenile estimates it was fit to (BT-SPAS-X 2026-12-15 × PLAD): `data/stockrecruit/juvenile_estimates/` | `0ba64c4` |
| In-season timing (checkpoint) | 2026-12-15 | `inseason/12152026-inseason-checkpoint-2027-*.rds` | `data/inseason/checkpoint_draws_2027.csv.gz`. Joined into the timing curves the forecast reads: `data/inseason/timing_2027.csv.gz` | `0ba64c4` |
| Survival and travel time | Not rerun in WY 2027. Bill Pine's fits were delivered 2026-11-19 (SRJPEdata 1.1.0) | `survivaltt/` (`.Rdata`, as delivered) | `data/survival/survival_pars.csv.gz`, `travel_time_pars.csv.gz`, `lorenzen_pars.csv.gz` | |

## WY 2027 forecasts

The results are stored as a table with one row per forecast date. Each date's results are in `results/2027_<forecast date>/` (see `results/results.md`), and its `run_metadata.json` records the inputs, package versions and code commit.

| Forecast date | Results committed | Code | BT-SPAS-X season fit | Google Drive (`jpe-model-output-storage/0.0.0/`) |
|---|---|---|---|---|
| 2026-12-17 | `5b5f2bc` (run 2026-12-18) | `e7c5a8c`; SRJPEdata v2.1.0, SRJPEmodel `86fae08`, cmdstanr 0.9.0, CmdStan 2.40.0, R 4.6.2 | `data/btspasx/abundance_run_2026-12-17/`, `pcap_run_2026-12-17/` (fit 2026-12-18) | `dec/jpe/` (JPE fits, Delta draws, metadata), `dec/btspasx/` (season fits) |

### December 17, 2026

The December 17, 2026 forecast utilized trap data through Julian week 49 (ends 2026-12-09). The Delta JPE, all tributaries, spring-run juveniles (`delta_headline.csv`, capture probability `btspasx`) results are:

| Discharge scenario | Median | 80% interval | Half arrived at the Delta by (median) |
|---|---|---|---|
| `dry` | 338,000 | 40,000 – 730,000 | 2027-02-11 |
| `similar past years` | 1,083,000 | 80,000 – 2,402,000 | 2027-02-18 |
| `wet` | 2,055,000 | 546,000 – 3,967,000 | 2027-02-18 |

- **Season fits:** BT-SPAS-X produced abundance estimates for Clear (`ucc`), Battle (`ubc`), Butte and Yuba (`hallwood`), plus Lower Clear Creek (`lcc`), which is not forecast. Mill Creek, Deer Creek and the Feather River had no catch yet this season, and no WY 2027 BT-SPAS-X fit; forecasts for these tribs were forecast from their stock-recruit and timing priors alone.
- **Diagnostics:** the JPE.stan fit passed every check (`fit_diagnostics.csv`). All 5 BT-SPAS-X season abundance fits (`fit_index.csv`) were flagged for low ESS (and 4 for R-hat), mostly in the spline and in weeks without catch. All 3 pCap fits were flagged (`pcap_diagnostics.csv`): `pcapall` 134 divergences, `pcapkl` R-hat 1.024 and min ESS 78 per chain, `pcaptis` 39 divergences.
- **Rerun.** The forecast was first run on 2026-12-17 (commit `25e45ae`) with all four capture probability and four discharge scenarios, and was not uploaded to Google Drive. It was rerun on 2026-12-18 with the WY 2027 reported scenarios and uploaded; the rerun also refit the BT-SPAS-X season fit on a different machine. Delta JPE medians moved 1–3% and arrival dates did not change. The 2026-12-18 results replace the first run's.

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
| Forecasting covariates | For survival: wet and dry discharge scenarios plus a "similar to past years" weighting of historical years. The wet and dry scenarios are updated with actual discharge data up to the forecast date. |
| BT-SPAS-X (pCap and abundance models) | pCap and abundance are fit to all past years before the season. On every forecast date, pCap is refit with the season's efficiency trials so far and abundance is fit to the season so far. |

**V2** covers everything exploratory, conceptual or in progress, including:

- an integrated model framework combining capture probability, abundance, in-season timing and physics-based priors;
- a log-transformed flow effect on capture probability;
- integrating additional CWT data into survival modeling.

## How the forecast works

For each tributary, `scripts/forecast/stan/JPE.stan` combines three inputs to estimate the season's total outmigrants at the rotary screw trap (RST):

- a **stock-recruit prior** on the season total, from spawner counts and the stock-recruit model;
- a **timing prior** on the share of the run passed so far, from the in-season timing model (past seasons only);
- the **abundance to date**, from the season's pCap and abundance (BT-SPAS-X) fit. Three other ways of estimating it from past capture probability (low, medium, high) are available but not reported for WY 2027 (see "Forecast scenarios").

Survival from the RST to the Delta is then applied week by week to the posterior draws, under each discharge scenario. This gives the Delta JPE. Travel time spreads it over the weeks it arrives.

Forecasts are made on six dates: December 17 (of the year before the run year), January 15, February 19, March 19, April 16 and May 14.

## Forecast scenarios

The scenarios each forecast runs are set in `config/forecast_config.R`: `capture_probability_scenarios` and `discharge_lines`. For WY 2027 each forecast date reports **3 results**: the `btspasx` capture probability with the `dry`, `similar past years` and `wet` discharge scenarios. The other scenarios below are kept and can be added to those settings (for example, a sensitivity check). Every results table names them the same way (`capture_probability_scenario`, `discharge_scenario`; see `results/results.md`).

### Discharge (survival to the Delta)

Applied to each JPE.stan fit after fitting. Each gives its own Delta JPE.

| `discharge_scenario` | Monthly maximum discharge for the months ahead | WY 2027 |
|---|---|---|
| `dry` | The 16th percentile of each gauge's monthly maximum over past complete seasons. | reported |
| `similar past years` | A past season, sampled per draw, weighted by how closely its discharge to date matches this season's. | reported |
| `wet` | The 84th percentile. | reported |
| `average` | The 50th percentile. | available |

Months before the forecast month use the season's observed discharge.

### Other sensitivity scenarios
-*Note that this is not currently utilized*

`JPE.stan` is fit once for each.
-**Capture probability (abundance to date at the trap).**

| `capture_probability_scenario` | Abundance to date | WY 2027 |
|---|---|---|
| `btspasx` | The season's BT-SPAS-X fit to date × PLAD spring-run share. The pCap models are refit with the season's efficiency trials so far, and abundance is fit to the season so far, by step 1 of `scripts/forecast/run_forecast.R` on each forecast date. A fitted estimate using real-time data, not a "scenario". | reported |
| `low` | Catch to date × PLAD spring-run share, divided by the 10th percentile of the trap's past efficiency trials (`efficiency_low_quantile`). The lowest capture probability produces the **most** fish. | available |
| `medium` | The same, divided by the trap's pooled past efficiency (all recaptures / all releases). | available |
| `high` | The same, divided by the 90th percentile of the trap's past trials (`efficiency_high_quantile`). The highest capture probability produces the **fewest** fish. | available |

`low`, `medium` and `high` use only earlier run years' efficiency trials. The season's own trials enter only through `btspasx`. The inputs of all four (efficiencies, past ratios, BT-SPAS-X abundance to date) are written to `model_inputs.csv` on every run; only the scenarios named in `capture_probability_scenarios` are fit.

A trap with no abundance to date is forecast from its stock-recruit and timing priors alone. In `btspasx` this means no BT-SPAS-X fit for the trap this season (for example no catch, or too few weeks or efficiency trials early in the season); `btspasx` never borrows a number from the other three, so it is purely the fit (decided 2026-11-30). In `low`, `medium` and `high` it means no catch yet. `observed` in `trap_forecasts.csv` and `summary.csv` says which traps were forecast from priors alone.

**Known V1 limitation.** The BT-SPAS-X season fit uses whatever `SRJPEdata` holds when step 1 runs; it is not cut at the forecast's data week. On December 17, 2026 the Yuba River fit included catch through week 50, one week past the data week.

## How to run a forecast

Two control scripts run everything, and the settings for each run are in `config/forecast_config.R`.

**Preseason: once before the season** (when the season's adult counts are available):

1. Set `.run$btspasx <- TRUE` at the top of `scripts/preseason/run_preseason_models.R` (it is `FALSE` in the repository, because the WY 2027 run is frozen) and run `source("scripts/preseason/run_preseason_models.R")`. It fits pCap and abundance to every past year, then the stock-recruit and in-season timing models, and writes their draws to `data/`. Survival is switched off by default: `data/survival/` already holds the WY 2027 model fit by Bill Pine in November 2026.
2. The script stops after the pCap and abundance fits. Set `past_btspasx_dir` in the config to the new `data/btspasx/abundance_run_<date>/` folder, set `.run$btspasx <- FALSE` again, and rerun the script.

**For each forecast date:**

1. Edit `config/forecast_config.R`: `run_year`, `forecast_issue_date` (one of the six dates), and if needed `tributaries`, `capture_probability_scenarios` and `discharge_lines`.
2. Run `source("scripts/forecast/run_forecast.R")`. Step 1 refits pCap and fits abundance to the season so far (Windows with WinBUGS; see "Setup"), writing `data/btspasx/pcap_run_<forecast date>/` and `abundance_run_<forecast date>/`, named by `forecast_issue_date`. Step 2 makes the forecast from that folder (or the one `inseason_fit_dir` in the config names) and stops if it is missing. Each step has a switch in `.run` at the top of the script, so the season fit can run the day before (step 2 off), or the forecast can be rerun without refitting (step 1 off). Set `.run$upload_to_drive <- FALSE` for a hindcast or test run.

Outputs go to `results/<run_year>_<forecast_issue_date>/` (see `results/results.md`). `scripts/scripts.md` gives an overview of the scripts, and each `scripts/preseason/` folder's README describes its steps.

**Model fits and Google Drive (WY 2027).** Each time a script fits a model it uploads the fit as an `.rds` file to the model output Google Drive (`jpe-model-output-storage/0.0.0/`) and writes what the next step needs as `.csv`, committed to git. Later steps read the CSVs; no model fit is saved as `.rds` or `.Rdata` in the repository (the only `.Rdata` files in git are the reference outputs in `results/original_results/`). Done for BT-SPAS-X (`preseason-btspasx/`, or `<month>/btspasx/` for a season fit), stock-recruit (`stockrecruit/`), the in-season timing model (`inseason/`) and the survival refit scripts (`survivaltt/`), with `scripts/gdrive_functions.R`. File names are `date-model-component[-runyear][-stream-site][-scenario]-version.rds`, dated by the forecast date for season fits and by the fit date for preseason models. A failed upload warns, and the script stops at the end listing it. The JPE forecast uploads its fits, Delta JPE draws and metadata to `<month>/jpe/` (step 2 of `scripts/forecast/run_forecast.R`). Still marked `# TODO (Google Drive)`: the survival downloads (survival was not refit in V1; its fits were uploaded by hand).

## Inputs from other repositories

The one input V1 still takes from outside this repository is PLAD's output (the June 2026 release): `SRforklength_<site>.csv` (fork length, in git) and `<site>/propSR_<year>.csv.gz` (spring-run share draws, in git; converted from PLAD's `.rds` files by `data-raw/convert_plad_share_to_csv.R`), in `data/plad/`. `data/data.md` lists every data folder.

## Setup

- Windows, for WinBUGS (below). Install the Rtools version that matches your R.
- R 4.4 or later.
- Package versions for the December 17, 2026 forecast (there is no `renv.lock` yet):

  | Package | Version |
  |---|---|
  | `SRJPEdata` | v2.1.0 (commit `8deb437`) |
  | `SRJPEmodel` | commit `86fae08` (no release tag) |
  | `rstan` / `StanHeaders` | 2.39.1 / 2.39.2 |
  | `cmdstanr` / CmdStan | 0.9.0 / 2.40.0 |

  `tidyverse`, `here`, `brms`, `R2WinBUGS`, `googledrive` and `posterior` are also needed; their versions are not pinned. To install everything (`SRJPEdata` before `SRJPEmodel`, so the pinned version is kept):

  ```r
  install.packages(c("remotes", "tidyverse", "here", "rstan", "brms",
                     "R2WinBUGS", "googledrive", "posterior"))
  remotes::install_github("stan-dev/cmdstanr@v0.9.0", upgrade = "never")
  cmdstanr::install_cmdstan(version = "2.40.0")
  remotes::install_github("SRJPE/SRJPEdata@v2.1.0")
  remotes::install_github("SRJPE/SRJPEmodel@86fae08", upgrade = "never")
  ```

  Install `cmdstanr` from its GitHub tag as above: the Stan R-universe serves the newest version (1.0.0 as of December 2026), which the forecast has not been run with. Update the `SRJPEdata` pin when a later forecast date uses a newer release.
- Google Drive: requires access to the `jpe-model-output-storage` folder. Add two lines to `~/.Renviron` and restart R:
  - `GDRIVE_EMAIL=<your Google account>`, so `Rscript` runs pick the account without a prompt.
  - `GDRIVE_ROOT_ID=<folder ID>`, the ID of the `jpe-model-output-storage` folder: open the folder in Google Drive and copy the part of its URL after `/folders/`. The scripts find every subfolder from this ID, so a shortcut in "My Drive" is not needed (it is still handy for browsing).

  The fitting scripts sign in with `gd_auth()` (a browser the first time; the token is cached).
- WinBUGS 1.4.3, for BT-SPAS-X (preseason step 1, and step 1 of `forecast/run_forecast.R` on every forecast date). To install it:
  1. Download WinBUGS 1.4.3 and the free immortality key from the BUGS Project pages of the MRC Biostatistics Unit (mrc-bsu.cam.ac.uk).
  2. Install it, then open WinBUGS and apply the key (open the key file, then `Tools > Decode > Decode All`).
  3. Add the install folder to `~/.Renviron`, e.g. `WINBUGS_DIR=C:/Users/User/Documents/WinBUGS14`, and restart R. If `WINBUGS_DIR` is not set, `btspasx/01_fit_btspasx.R` looks in `data-raw/WinBUGS14/`, which git ignores.

  WinBUGS runs on Windows. `SRJPEmodel::fit_abundance_model_BUGS()` does not pass `useWINE` to `R2WinBUGS::bugs()`, so running it on macOS or Linux under Wine would need a change in SRJPEmodel.

## License

GNU General Public License v3.0; see `LICENSE`.

## Contact

Alex Vaisvil, alexander.vaisvil@water.ca.gov; Liz Stebbins, lstebbins@flowwest.com
