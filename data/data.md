# data/

Inputs to the forecast and to the preseason models. Most are written by this repo's scripts, but PLAD's files are an outside input provided by the PLAD modeler. Model fits (`.rds`, `.Rdata`) are not kept in git and they go to the WY 2027 model fits Google Drive.

| Folder | Contents | Made by | In git |
|---|---|---|---|
| `btspasx/` | `abundance_run_<date>/`: per site and run year, the abundance fit's weekly draws (draw x Julian week, all runs), named as the fit's `.rds` on the Google Drive with `.csv.gz`, listed in `fit_index.csv` (with each fit's diagnostics), plus `parameter_diagnostics.csv` and `kl_weekly_pcap.csv` (empty in a season fit). `pcap_run_<date>/`: `kl_pcap_prior.csv` (the survival model's pooled Knights Landing pCap prior) and `pcap_diagnostics.csv`. A preseason run is dated by the day it ran (`2026-12-15`), a season fit by its forecast date. The fit objects go to Google Drive. `btspasx_{weekly,annual}_<run>.csv`: summaries | `scripts/preseason/btspasx/01_fit_btspasx.R`, `02_export_btspasx_summaries.R` | yes (all but the `.rds` fits) |
| `plad/` | `SRforklength_<site>.csv`: weekly median fork length. `<site>/propSR_<year>.csv.gz`: spring-run share draws, one row per week and draw (`week`, `draw`, `PrSRtotal`), June 2026 release. Converted by `data-raw/convert_plad_share_to_csv.R` from PLAD's `propSR_<year>.gz` (`.rds`; on the WY 2027 Google Drive, git-ignored), for the folders V1 reads: `ubc/`, `mill creek/`, `deer creek/`, `okie dam/` (Butte Creek), `hallwood/`, `eye riffle/`, `steep riffle/`, `gateway riffle/` (Feather River LFC), and `knights landing/` (stock-recruit step 01 only) | PLAD (outside this repo) | yes |
| `stockrecruit/` | `model_choice.csv`; `juvenile_estimates/` (juveniles by site and brood year, QA files); `stock_recruit_{draws,fits,diagnostics,data}.csv` | `scripts/preseason/stockrecruit/` | yes |
| `inseason/` | `checkpoint_inputs_<year>.csv`, `checkpoint_draws_<year>.csv.gz` (share passed by tributary, issue week and draw), `checkpoint_diagnostics_<year>.csv`; `timing_<year>.csv.gz`: timing curve draws; `timing_manifest_<year>.csv` | `scripts/preseason/inseason/` | yes |
| `survival/` | Survival, travel-time and Lorenzen draws, site tables, `fit_checksums.csv`, `MANIFEST.csv`; `discharge/` (reference only); `model_data/`: telemetry and CWT input data | `scripts/preseason/survival/` | yes |

Seasons are labeled by run year (fall to spring: run year 2027 = fall 2026 to spring 2027); juveniles of run year Y come from brood year Y - 1.
