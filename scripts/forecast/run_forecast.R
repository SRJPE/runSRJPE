# run_forecast.R
# -----------------------------------------------------------------------------
# This script runs the JPE forecast for one forecast date:
# forecast_config$forecast_issue_date, which must be one of the forecast dates
# in forecast_config$schedule: December 17, January 15, February 19, March 19,
# April 16 or May 14. Run it from the repo root on each forecast date, after editing
# config/forecast_config.R.
#
# The steps, each switched on or off in .run below:
#   1. BT-SPAS-X season fit (needs WinBUGS and WINBUGS_DIR; see README Setup).
#      Refits the pCap models with the season's efficiency trials so far and
#      fits abundance to the season so far (refit_scope = "current_year"),
#      with the same code as the preseason all-history run
#      (scripts/preseason/btspasx/01_fit_btspasx.R). Writes
#      data/btspasx/pcap_run_<forecast date>/ and abundance_run_<forecast date>/,
#      named by forecast_issue_date, so it can be run before the forecast date
#      itself. Known V1 limitation: the fit uses whatever SRJPEdata holds when
#      it runs (no cut at the forecast's data week), so a fit run late, or a
#      hindcast, sees later catch and efficiency trials than the data week.
#   2. JPE forecast, by run_jpe_forecast() (scripts/forecast/forecast_functions.R).
#      Stops if step 1's fit folder is missing (or the folder named by
#      inseason_fit_dir in the config).
#
# The abundance to date can be given four ways (capture probability
# scenarios); the forecast is made once for each one named in
# forecast_config$capture_probability_scenarios (WY 2027: btspasx only;
# README, "Forecast scenarios"):
#   low, medium, high  the catch (x PLAD spring-run share) divided by the
#                      low, medium and high capture probability scenarios
#   btspasx            the season's pCap + abundance fit (step 1) x PLAD share;
#                      a trap with no fit is forecast from its priors alone
#
# The model is scripts/forecast/stan/JPE.stan, fit with cmdstanr. Survival to the Delta is
# applied after the fit, by week, under each discharge assumption.
#
# Step 2 writes results/<run_year>_<forecast date>/:
#   draws_<capture probability scenario>.csv.gz   posterior draws (log season
#                         total and logit share passed, by tributary)
#   summary.csv           median, 80% interval, R-hat, effective sample size
#   diagnostics.csv       divergences, tree-depth hits, E-BFMI by chain
#   fit_diagnostics.csv   one row per fit: worst R-hat and ESS, sampler checks,
#                         pass and flag_reasons (flagged fits don't stop the run)
#   trap_forecasts.csv    season total at each trap, fish
#   delta_jpe.csv         Delta JPE by capture probability scenario, discharge
#                         scenario and tributary
#   delta_draws.csv.gz    draws of the Delta JPE total
#   delta_arrivals.csv, delta_arrivals_cumulative.csv, delta_arrival_timing.csv,
#   delta_headline.csv    the Delta JPE by week of arrival, its cumulative
#                         curve, arrival dates, and one headline row per scenario
#   survival_flags.csv    share of weeks the survival model was outside its data
#   model_inputs.csv      the model's inputs by tributary
#   btspasx_weeks.csv     weeks of the season's fit, marked at the model's
#                         upper bound
#   stan_data_<capture probability scenario>.json   the data each fit was given
#   run_metadata.json     config, input folders and files, seed, version
# Every column is defined in results/results.md.
#
# and uploads to the model output Google Drive (scripts/gdrive_functions.R),
# jpe-model-output-storage/<version>/<month>/jpe/, named by the forecast date:
#   <capture probability scenario>/  ...-jpe-fit-<run year>-<scenario>-v<version>.rds
#                                    (the JPE.stan fit, its data and draws) and
#                                    ...-jpe-delta-<run year>-<scenario>-<discharge>-v<version>.rds
#                                    (the Delta JPE draws, one per discharge scenario)
#   ...-jpe-metadata-<run year>-v<version>.rds
# Set .run$upload_to_drive <- FALSE below for a hindcast or test run.
#
#   Rscript scripts/forecast/run_forecast.R
# -----------------------------------------------------------------------------
library(here)

# ── which steps to run ──────────────────────────────────────────────────────
.run <- list(
  btspasx_season  = TRUE,  # step 1: season's pCap + abundance fit (WinBUGS)
  forecast        = TRUE,  # step 2: JPE forecast
  upload_to_drive = TRUE   # step 2: upload fits to Google Drive
)

# ── 1. BT-SPAS-X season fit ─────────────────────────────────────────────────
if (.run$btspasx_season) {
  old_scope <- Sys.getenv("BTSPASX_REFIT_SCOPE", NA)
  Sys.setenv(BTSPASX_REFIT_SCOPE = "current_year")
  source(here("scripts", "preseason", "btspasx", "01_fit_btspasx.R"))
  if (is.na(old_scope)) Sys.unsetenv("BTSPASX_REFIT_SCOPE") else Sys.setenv(BTSPASX_REFIT_SCOPE = old_scope)
}

# ── 2. JPE forecast ─────────────────────────────────────────────────────────
if (.run$forecast) {
  source(here("scripts", "forecast", "forecast_functions.R"))
  source(here("config", "forecast_config.R"))
  run_id <- paste0(forecast_config$run_year, "_", forecast_config$forecast_issue_date)
  results_dir <- here("results", run_id)

  # Google Drive: the forecast date's month folder, jpe/
  drive_dir <- NULL
  if (.run$upload_to_drive) {
    source(here("scripts", "gdrive_functions.R"))
    gd_auth()
    drive_dir <- gd_path(gd_month_folder(forecast_config$forecast_issue_date), "jpe")
  }
  forecast <- run_jpe_forecast(forecast_config, results_dir, drive_dir = drive_dir)

  # console summary
  options(width = 200)
  cat("\nFit diagnostics, worst case over every parameter:\n")
  forecast$fit_diagnostics |>
    dplyr::select(capture_probability_scenario, max_rhat, min_ess_per_chain, n_divergent, pass, flag_reasons) |>
    as.data.frame() |>
    print()
  cat("\nDelta JPE, spring-run juveniles: median (80% interval)\n")
  fish <- function(x) formatC(round(x), format = "d", big.mark = ",")
  forecast$delta |>
    dplyr::filter(trib == "total") |>
    dplyr::transmute(capture_probability_scenario, discharge_scenario, forecast = sprintf("%s (%s-%s)", fish(median), fish(lo80), fish(hi80))) |>
    tidyr::pivot_wider(names_from = discharge_scenario, values_from = forecast) |>
    as.data.frame() |>
    print()
}
