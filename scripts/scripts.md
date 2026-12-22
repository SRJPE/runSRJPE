# scripts/

`preseason/` contains the scripts to run once before the season and `forecast/` contains scripts to run on each forecast date. Numbered files are scripts to be run and are sourced in the control scripts (`preseason/run_preseason_models.R` and `forecast/run_forecast.R`). Files ending in `_functions.R` only define functions. Each submodel folder in `preseason/` has its own README.

```
scripts/
├── preseason/
│   ├── run_preseason_models.R   # runs every preseason step in order
│   ├── btspasx/                 # pCap + abundance fits, preseason and each forecast date (README)
│   ├── survival/                # survival to the Delta (README)
│   ├── stockrecruit/            # stock-recruit prior (README)
│   └── inseason/                # in-season timing curves (README)
├── forecast/
│   ├── run_forecast.R           # season's BT-SPAS-X fit + one forecast
│   ├── forecast_functions.R     # every forecast function, by step
│   └── stan/JPE.stan
├── shared_functions.R           # used by preseason/ and forecast/
└── gdrive_functions.R           # Google Drive uploads and downloads of model fits
```

## `preseason/run_preseason_models.R`

Run once before the season, when the season's adult counts are available. It sources each preseason step in order. A switch for each step sits at the top, in `.run`:

| Step | Default | Writes |
|---|---|---|
| 1. BT-SPAS-X (`btspasx/01`) for all historical record. This needs WinBUGS installed and `WINBUGS_DIR` set (README "Setup") | off (the WY 2027 run is frozen; set it on for a new preseason run) | `data/btspasx/abundance_run_<date>/`, `pcap_run_<date>/` |
| 1b. BT-SPAS-X summary CSVs (`btspasx/02`) | off | `btspasx_{weekly,annual}_<run>.csv` |
| 2. Survival refit and export (`survival/refit/`, `survival/export/`), only if the model or its data change | off | `data/survival/` |
| 3. Stock-recruit (`stockrecruit/01`, `02`) | on | `data/stockrecruit/` |
| 4. In-season timing (`inseason/01`–`03`) | on | `data/inseason/` |

Steps 3 and 4 read the BT-SPAS-X fits named by `past_btspasx_dir` in `config/forecast_config.R`. After a new step-1 run the script stops: point `past_btspasx_dir` at the new `abundance_run_<date>/`, set `.run$btspasx <- FALSE`, and run it again.

## `forecast/run_forecast.R`

Run on each forecast date. Like `run_preseason_models.R`, a switch for each step sits at the top, in `.run`:

| Step | Default | Writes |
|---|---|---|
| 1. BT-SPAS-X season fit: the preseason BT-SPAS-X script (`preseason/btspasx/01`) with `refit_scope = "current_year"`, refitting pCap with the season's efficiency trials so far and fitting abundance to the season so far. This step needs WinBUGS | on | `data/btspasx/pcap_run_<forecast date>/`, `abundance_run_<forecast date>/` (dated by `forecast_issue_date`) |
| 2. JPE forecast (`run_jpe_forecast()`) | on | `results/<run_year>_<forecast date>/`, and the fits to Google Drive unless `upload_to_drive = FALSE` |

Step 1 is the `btspasx` capture probability result. It fits whatever `SRJPEdata` holds when it runs, not cut at the data week (README, "Forecast scenarios", known V1 limitation).

Step 2 makes the forecast for `forecast_issue_date` in the config (December 17, January 15, February 19, March 19, April 16 or May 14) by calling `run_jpe_forecast()` (section 5 of `forecast_functions.R`):

1. Stock-recruit prior on each trap's season total and the timing prior (share of the run passed by the data week).
2. Abundance to date, four versions: the season's BT-SPAS-X fit × PLAD share (`btspasx`; a trap with no fit is forecast from its priors alone) and catch × PLAD spring-run share ÷ the low, medium and high capture probability scenarios. See README, "Forecast scenarios".
3. `JPE.stan`, fit once for each version named in `capture_probability_scenarios` in the config (WY 2027: `btspasx`).
4. Survival to the Delta and arrival timing, applied to the draws by week under each discharge scenario in `discharge_lines` (WY 2027: `dry`, `similar past years`, `wet`).

It writes `results/<run_year>_<forecast date>/` (every file and column is described in `results/results.md`) and prints the sampler checks and the Delta JPE. All fish counts are individual spring-run juveniles.

> **`forecast/forecast_functions.R`** holds every forecast function, in sections: 1. abundance to date and priors, 2. survival and travel time prediction (also used by `preseason/survival/export/`), 3. the Delta step, 4. the `JPE.stan` fit, 5. `run_jpe_forecast()`.

> **`shared_functions.R`** is used by both `preseason/` and `forecast/`: week lookups (`calendar_weeks`, `julian_weeks`, `plad_weeks`, `julian_week_end_date()`), the BT-SPAS-X draws writer and readers (`write_btspasx_draws()`, `read_btspasx_draws()`, `read_btspasx_index()`), the timing-curve reader (`read_timing_curves()`), and the PLAD spring-run share and fork-length readers.

> **`gdrive_functions.R`** pushes model fits to and pulls them from the model output Google Drive (`gd_auth()`, `gd_upload()`, `gd_file_name()`, `gd_path()`); see README, "Model fits and Google Drive".
