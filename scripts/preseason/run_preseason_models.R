# run_preseason_models.R
# this script sources all the R scripts needed to run
# the historical BT-SPAS-X, stock-recruit, survival, and in-season
# models prior to a forecasting season.

# it should be run once adult count data is available for the season
#
# Run from the repo root. Each step reads config/forecast_config.R itself.
# The steps (scripts/scripts.md, "preseason/run_preseason_models.R"):
#   1. BT-SPAS-X, every past year (hours; needs WinBUGS and WINBUGS_DIR; see README Setup)
#   2. survival model, only if the model or its data change (off by default)
#   3. stock-recruit model
#   4. in-season timing model
# Steps 3 and 4 read the BT-SPAS-X fits named by past_btspasx_dir in the
# config, so after a new step-1 run this script stops until you point
# past_btspasx_dir at the new abundance_run_<date>/ folder. Then set
# .run$btspasx to FALSE and run this script again.

library(here)

# ── which steps to run ──────────────────────────────────────────────────────
# A dot name, because the survival scripts start with rm(list = ls()), which
# leaves dot names alone.
.run <- list(
  btspasx         = FALSE,   # step 1: pCap + abundance fits, every past year
  btspasx_exports = FALSE,  # step 1b: optional weekly/annual BT-SPAS-X CSVs
  survival_refit  = FALSE,  # step 2a: only when telemetry or CWT data change (~10 h)
  survival_export = FALSE,  # step 2b: fits -> data/survival/ (fits from Google Drive)
  stock_recruit   = TRUE,   # step 3
  inseason        = TRUE    # step 4
)

# ── 1. BT-SPAS-X (scripts/preseason/btspasx/) ───────────────────────────────
if (.run$btspasx) {
  Sys.setenv(BTSPASX_REFIT_SCOPE = "all_history")
  source(here("scripts", "preseason", "btspasx", "01_fit_btspasx.R"))

  # steps 3 and 4 read past_btspasx_dir: stop if it is not the run just made
  source(here("config", "forecast_config.R"))
  if (normalizePath(forecast_config$past_btspasx_dir, mustWork = FALSE) !=
      normalizePath(abundance_output_filepath, mustWork = FALSE)) {
    stop("BT-SPAS-X fits written to ", abundance_output_filepath, ".\n",
         "Set past_btspasx_dir in config/forecast_config.R to that folder, ",
         "set .run$btspasx <- FALSE here, and run this script again.")
  }
}
if (.run$btspasx_exports) {
  source(here("scripts", "preseason", "btspasx", "02_export_btspasx_summaries.R"))
}

# ── 2. survival (scripts/preseason/survival/; see its README) ───────────────
# 01b_filter_cwt_reading_years.R and 02_get_data.R are sourced by the steps
# that need them. 15_discharge_scenarios.R is deprecated and not run.
if (.run$survival_refit) {
  source(here("scripts", "preseason", "survival", "refit", "00_save_taggedfish.R")) # needs internet
  source(here("scripts", "preseason", "survival", "refit", "01_prep_data.R"))
  source(here("scripts", "preseason", "survival", "refit", "03_fit_telemetry.R"))   # ~8 h
  source(here("scripts", "preseason", "survival", "refit", "04_check_telemetry.R"))
  source(here("scripts", "preseason", "survival", "refit", "05_fit_cwt_weekly.R"))  # reads kl_weekly_pcap.csv from step 1
  source(here("scripts", "preseason", "survival", "refit", "06_fit_cwt_oneway.R"))
  source(here("scripts", "preseason", "survival", "refit", "07_fit_cwt_gamma.R"))
}
if (.run$survival_export) {
  source(here("scripts", "preseason", "survival", "export", "09_check_fits.R"))
  source(here("scripts", "preseason", "survival", "export", "10_predict_stm.R"))    # ~11 GB in memory
  source(here("scripts", "preseason", "survival", "export", "11_add_tt_spread.R"))
  source(here("scripts", "preseason", "survival", "export", "12_export_survival_pars.R"))
  source(here("scripts", "preseason", "survival", "export", "12b_export_travel_time_pars.R"))
  source(here("scripts", "preseason", "survival", "export", "13_export_lorenzen_pars.R"))
  source(here("scripts", "preseason", "survival", "export", "16_check_size_rule.R"))
  source(here("scripts", "preseason", "survival", "export", "17_check_travel_time.R"))
  source(here("scripts", "preseason", "survival", "export", "19_write_forecast_inputs.R"))
}

# ── 3. stock-recruit (scripts/preseason/stockrecruit/) ──────────────────────
if (.run$stock_recruit) {
  source(here("scripts", "preseason", "stockrecruit", "01_prepare_juvenile_estimates.R"))
  source(here("scripts", "preseason", "stockrecruit", "02_fit_stock_recruit.R"))
}

# ── 4. in-season timing (scripts/preseason/inseason/) ───────────────────────
if (.run$inseason) {
  source(here("scripts", "preseason", "inseason", "01_prepare_checkpoint_inputs.R"))
  source(here("scripts", "preseason", "inseason", "02_fit_checkpoint.R"))
  source(here("scripts", "preseason", "inseason", "03_write_timing_curves.R"))
}
