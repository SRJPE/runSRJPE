# Survival model (preseason)

Juvenile Chinook survival and travel time from each RST to the Sacramento station (Delta entry): a telemetry CJS model with discharge and fork length as covariates and a CWT model whose Lorenzen exponent sets survival below 70 mm (the smallest tagged fish). Work by Bill Pine in November 2026 (code from `SRJPE/survival-travel-time`, branch `survival-v1-2026-11`, commit `0cbd256`).

The forecast reads only `data/survival/` (written in step 19). Run these scripts only when the model or its input data change.

| Folder | Contents |
|---|---|
| `refit/` | Data prep and model fits (hours) |
| `export/` | Fits to the CSVs in `data/survival/` (no refitting) |
| `stan/` | Telemetry (`CovIndCont_ncRE.stan`) and CWT models |
| `survival_data_functions.R` | Data prep helpers |

Prediction functions (`predict_survival()`, `predict_travel_time()`, `draw_re()`) are in section 2 of `scripts/forecast/forecast_functions.R`, shared with the forecast.

## Refit (only when the telemetry or CWT data change)

| Step | Output (fits to Google Drive `survivaltt/` as `.rds`; tables and CmdStan files in `results/survival/`) | Time |
|---|---|---|
| `00_save_taggedfish.R` | `data/survival/model_data/TaggedFish.csv.gz` (needs internet) | seconds |
| `01_prep_data.R` (+ `01b`) | model data in `data/survival/model_data/` | minutes |
| `02_get_data.R` | sourced by 03, 05, 06, 10, 11, 12 and 12b | |
| `03_fit_telemetry.R`, `04_check_telemetry.R` | telemetry fit (`survivaltt-telemetry`; 04 checks it) | ~8 h |
| `05_fit_cwt_weekly.R` | CWT weekly and pooled fits (`survivaltt-cwtweekly`, `cwtpooled`) | ~1 h |
| `06_fit_cwt_oneway.R` | CWT one-way fits (`survivaltt-cwtoneway<run>`) | ~30 min |
| `07_fit_cwt_gamma.R` | CWT gamma fits, the Lorenzen exponent (`survivaltt-cwtgamma<run>`) | ~30 min |

05 and 06 read `kl_weekly_pcap.csv` from the all-history BT-SPAS-X run the config names (`past_btspasx_dir`, written by `scripts/preseason/btspasx/01_fit_btspasx.R`), not the newest folder: a season fit's copy is empty. 05 also reads the pooled pCap prior (mean and sd of the Knights Landing pCap fit's `logit_pCap` draws), `kl_pcap_prior.csv`, from the `pcap_run_<date>/` of the same date.

## Export

| Step | Contents |
|---|---|
| `09_check_fits.R` | Fits match `data/survival/fit_checksums.csv` |
| `10_predict_stm.R`, `11_add_tt_spread.R` | Intermediate stm (~11 GB; needs plenty of memory) |
| `12`, `12b`, `13` | Survival, travel-time and Lorenzen draws |
| `15_discharge_scenarios.R` | Whole-season dry / average / wet. **Deprecated**, reference only (`data/survival/discharge/`); the forecast uses quantiles instead (section 3 of `scripts/forecast/forecast_functions.R`) |
| `16`, `17` | Checks of the size rule and travel time |
| `19_write_forecast_inputs.R` | Copies the CSVs to `data/survival/` with `MANIFEST.csv` |

## Fits

Fits are not stored in git. The WY 2027 fits are from Bill's handoff (2026-11-19), stored as delivered (`.Rdata`, original names) in `jpe-model-output-storage/0.0.0/survivaltt/`; copy them into `results/survival/`, and step 09 checks them. Fits from a future refit are uploaded by steps 03–07 as `.rds` named by the storage convention; 04 and the export steps still `load()` the delivered `.Rdata` from `results/survival/`. Data: SRJPEdata 1.1.0.
