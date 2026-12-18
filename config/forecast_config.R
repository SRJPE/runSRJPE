# forecast_config.R
# -----------------------------------------------------------------------------
# Configures one JPE forecast run. Edit this file, then run
# scripts/forecast/run_forecast.R. It replaces Josh's data/For_Input.xlsx.
# -----------------------------------------------------------------------------

forecast_config <- list(
  # ── Forecast metadata ────────────────────────────────────────────────────────
  run_year = 2027, # outmigration season being forecast (e.g. fall 2026-spring 2027 = 2027)
  # The forecast date, typed (not Sys.Date()): it must be a date in `schedule`
  # below. Step 1's BT-SPAS-X season fit folders are named by it and step 2
  # looks for them by it, so the steps can run on different days (e.g. step 1
  # the day before). Change it before each forecast date.
  forecast_issue_date = as.Date("2026-12-17"),
  # JPE model code version (semantic versioning: major = forecast year, minor =
  # an iteration within it, patch = fixes). 0.0.0 = WY 2027, the beta season;
  # WY 2028 = 1.0.0. Names the Google Drive folder (jpe-model-output-storage/
  # <version>/) and every uploaded file (v<version>); tag the GitHub release
  # of a published forecast with it.
  jpe_version = "0.0.0",

  # ── tributaries included in forecast ─────────────
  # One row per tributary; delete a row to leave that tributary out of a run.
  #
  #   trib             site code matching SRJPEdata/SRJPEmodel site names
  #   trib_name        short display name (e.g. "Clear") used in plots/reports
  #   adult_stream,    the SRJPEdata::annual_adult series (stream, data_type)
  #   adult_data_type  used as spawner abundance for this trib's stock-recruit
  #                    model - must be the series the stock-recruit fit was
  #                    trained on. Spawners are that series' count for brood
  #                    year run_year - 1.
  tributaries = tibble::tribble(
    ~trib         , ~trib_name , ~adult_stream   , ~adult_data_type    ,
    "ucc"         , "Clear"    , "clear creek"   , "upstream_estimate" ,
    "ubc"         , "Battle"   , "battle creek"  , "upstream_estimate" ,
    "mill creek"  , "Mill"     , "mill creek"    , "redd"              ,
    "deer creek"  , "Deer"     , "deer creek"    , "holding"           ,
    "butte creek" , "Butte"    , "butte creek"   , "carcass_estimate"  ,
    "hallwood"    , "Yuba"     , "yuba river"    , "upstream_estimate" ,
    "lfc"         , "Feather"  , "feather river" , "broodstock_tag"    ,
  ),

  # The one seed for every random process in this repository: R's random
  # numbers, Stan and WinBUGS. Where several fits or draws must differ from each
  # other, a script adds a fixed offset to it (e.g. the model week).
  seed = 123,

  # ── Forecast schedule and settings ───────────────────────────────────────────
  # Decisions behind each setting: docs/decisions.qmd on branch
  # integrated-trap-model (3b3614f); it is not on this branch.
  #
  # Forecast dates (month-day) and the last Julian week of trap data each one
  # uses (the week that ended 8 days earlier). December dates fall in
  # run_year - 1 (e.g. 2026-12-17 for run_year 2027).
  schedule = tibble::tribble(
    ~month_day , ~data_week ,
    "12-17"    , 49L        ,
    "01-15"    ,  1L        ,
    "02-19"    ,  6L        ,
    "03-19"    , 10L        ,
    "04-16"    , 14L        ,
    "05-14"    , 18L
  ),

  # Capture probability scenarios: how the abundance to date at each trap is
  # estimated. JPE.stan is fit once for each one listed (README, "Forecast
  # scenarios"). Any of:
  #   btspasx  the season's pCap + abundance fit to date (see
  #            inseason_fit_dir). A fitted estimate, not a scenario.
  #   low      catch to date / the efficiency_low_quantile of the trap's past
  #            efficiency trials (earlier run years), rescaled to past
  #            BT-SPAS-X abundance. Low capture probability gives the MOST fish
  #   medium   the same with the mean of the trap's past trials
  #   high     the same with the efficiency_high_quantile
  # WY 2027 reports btspasx only (decided 2026-12-18).
  capture_probability_scenarios = c("btspasx"),
  efficiency_low_quantile = 0.1,
  efficiency_high_quantile = 0.9,

  # The season's pCap + abundance fit (fit_index.csv and <site>_<run year>.csv.gz),
  # made on every forecast date by step 1 of scripts/forecast/run_forecast.R.
  # NULL = data/btspasx/abundance_run_<forecast date>, where that script writes it.
  inseason_fit_dir = NULL,

  # Discharge scenarios for the months ahead, each giving its own Delta JPE.
  # Any of: "dry", "average", "wet" (the 0.16, 0.5 and 0.84 quantiles of each
  # gauge's monthly maximum over past complete seasons, SRJPEdata) and
  # "similar past years" (past seasons sampled, weighted by how closely their
  # discharge to date matches this season's). WY 2027 reports dry, similar
  # past years and wet (decided 2026-12-18).
  discharge_lines = c("dry", "similar past years", "wet"),
  # Survival of fish smaller than the tagged fish (70 mm): "lorenzen" (decided
  # 2026-11-19), "extrapolate" or "clamp" (see section 2 of scripts/forecast/forecast_functions.R)
  survival_small_fish = "lorenzen",
  # Travel time of fish smaller than the tagged fish (70 mm): "clamp" (70 mm
  # travel time; decided 2026-12-02) or "extrapolate" (telemetry size slope)
  # (see predict_travel_time() in section 2 of scripts/forecast/forecast_functions.R)
  travel_time_small_fish = "clamp",
  # Release-group effects on survival (e1-e3) and travel time (t1-t3), one
  # effect drawn per: "month" (draw x month x re_group: mainstem RSTs share a
  # month's effect, Butte and Feather their own; recommended in the
  # survival-travel-time handoff), "season" (one for the whole season, as the
  # stm does), "month_site" (every site and month) or "none" (no effect)
  # (see draw_re() in section 2 of scripts/forecast/forecast_functions.R)
  release_group_effect = "month",
  # Date through which discharge counts as observed. NULL = the forecast
  # date. TODO: only the complete month's maximum is in SRJPEdata, so the
  # forecast month's discharge is not yet "observed so far".
  discharge_as_of = NULL,

  # Tributaries summed into the Delta JPE. NULL = all in `tributaries`
  # (Deer Creek is in the 2027 trial).
  delta_tributaries = NULL,

  # The Yuba River's spawner count arrives late: use its latest count from
  # at most this many brood years back. Other tributaries need the brood
  # year's own count.
  spawner_max_lag = c(hallwood = 2),
  # For a hindcast only: the last brood year whose count was known, by
  # tributary (e.g. c(hallwood = 2023)). NULL = whatever SRJPEdata holds.
  spawners_known_through = NULL,

  # Inputs from files
  #   past_btspasx_dir           past BT-SPAS-X fits (fit_index.csv and one
  #                              draws CSV per trap-year), for the trap's usual ratio
  #                              of the BT-SPAS-X total to catch over efficiency
  #   plad_share_dir             PLAD spring-run share draws,
  #                              <site>/propSR_<year>.csv.gz (June 2026 PLAD
  #                              release, converted to CSV)
  #   fork_length_dir            PLAD weekly median fork length (SRforklength_<trib>.csv)
  #   survival_export_dir        survival model draws, site tables and discharge
  #                              seasons (scripts/preseason/survival/)
  #   stock_recruit_dir          stock_recruit_fits.csv and stock_recruit_draws.csv
  #                              (scripts/preseason/stockrecruit/)
  #   timing_file                the in-season timing curves (NULL =
  #                              data/inseason/timing_<run_year>.csv.gz, from
  #                              scripts/preseason/inseason/)
  # INPUT CHECK (2026-11-19): each path below was checked on this branch.
  #   past_btspasx_dir: abundance_run_2026-11-05/ is not here (only
  #     abundance_run_2026-09-17/). Regenerate with scripts/preseason/btspasx/01_fit_btspasx.R
  #     (refit_scope = "all_history") and update the folder date.
  past_btspasx_dir = here::here("data", "btspasx", "abundance_run_2026-12-15"),
  plad_share_dir = here::here("data", "plad"),
  fork_length_dir = here::here("data", "plad"),
  survival_export_dir = here::here("data", "survival"),
  stock_recruit_dir = here::here("data", "stockrecruit"),
  timing_file = NULL,

  # Sampler (cmdstanr) and the number of posterior draws carried to the Delta step
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 2000,
  n_delta_draws = 2000
)
