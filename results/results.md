# results/

Results are written by `scripts/forecast/run_forecast.R` and are structured to have one folder per forecast date. Each folder holds the scenarios named in `config/forecast_config.R` (`capture_probability_scenarios`, `discharge_lines`); for WY 2027 that is `btspasx` with `dry`, `similar past years` and `wet` (README, "Forecast scenarios"). These folders should not be edited by hand but produced by running with the same config. `run_metadata.json` records the inputs used. The JPE.stan fits and the Delta JPE draws are also uploaded as `.rds` to the model output Google Drive (`<month>/jpe/<capture_probability_scenario>/`), and the run metadata to `<month>/jpe/` (see `scripts/forecast/run_forecast.R`).

```
results/
├── <run_year>_<forecast_issue_date>/
│   ├── draws_<capture_probability_scenario>.csv.gz  # posterior draws, one file per capture probability scenario run (WY 2027: btspasx)
│   ├── stan_data_<capture_probability_scenario>.json # the data each fit was given (Stan JSON)
│   ├── summary.csv               # median, 80% interval, R-hat, ESS
│   ├── diagnostics.csv           # divergences, tree-depth hits, E-BFMI by chain
│   ├── fit_diagnostics.csv       # one row per fit: worst R-hat and ESS, sampler checks, pass or flagged
│   ├── trap_forecasts.csv        # season total at each trap (fish)
│   ├── delta_jpe.csv             # Delta JPE by capture probability scenario, discharge scenario and tributary
│   ├── delta_draws.csv.gz        # draws of the Delta JPE total
│   ├── delta_arrivals.csv        # Delta JPE by week of arrival (travel time)
│   ├── delta_arrivals_cumulative.csv # Delta JPE arrived by the end of each week (cumulative curve)
│   ├── delta_arrival_timing.csv  # date by which 10%, 50%, 90% of the Delta JPE has arrived
│   ├── delta_headline.csv        # per scenario pair: Delta JPE total and 50% arrival date
│   ├── survival_flags.csv        # share of weeks with discharge clamped or fish under 70 mm
│   ├── model_inputs.csv          # the model's inputs by tributary
│   ├── btspasx_weeks.csv         # the season's BT-SPAS-X fit by week, marked at the upper bound
│   └── run_metadata.json         # config, input folders and files, seed, version (its discharge_scenarios lists the dry, average and wet quantiles whichever lines were run)
└── original_results/             # outputs of Josh's original pipeline (reference only)
```

## Columns

Fish counts are **spring-run juveniles (individual fish)**. Every `median`, `lo80`, `hi80` set is the posterior median and the 80% highest-density interval (lower, upper) over draws.

### Shared columns

| Column | Meaning |
|---|---|
| `capture_probability_scenario` | How abundance to date was estimated (README, "Forecast scenarios"). `btspasx` (reported for WY 2027): the season's BT-SPAS-X capture probability and abundance fit to date (a fitted estimate, not a scenario); a trap with no fit is forecast from its priors alone. Available when added to `capture_probability_scenarios`: `low`, `medium`, `high`, catch to date divided by the low (10th percentile), mean, or high (90th percentile) trap efficiency of past mark-recapture trials (so `low` capture probability gives the **highest** abundance). |
| `discharge_scenario` | Monthly maximum discharge assumed for the months ahead in the survival model: `dry`, `average`, `wet` (the 16th, 50th and 84th percentile of each gauge's monthly maximum over past complete seasons) or `similar past years` (a past season sampled per draw, weighted by how closely its discharge to date matches this season's). WY 2027 reports `dry`, `similar past years` and `wet`. Months before the forecast month use the run year's observed discharge; the forecast month uses the larger of observed and assumed. |
| `forecast_date` | The forecast's schedule date, as month and day (`Jan 15`). The year is the folder's run year. |
| `trib` | Tributary (rotary screw trap): `ucc` Upper Clear Creek, `ubc` Upper Battle Creek, `lfc` Feather River (Eye Riffle trap), `hallwood` Yuba River (Hallwood trap), `butte creek`, `deer creek`, `mill creek`. `total` is the sum over tributaries, computed draw by draw. |

### delta_jpe.csv

One row per scenario pair and tributary: `median`, `lo80`, `hi80` of the Delta JPE - the juveniles from that tributary that survive to Delta entry (the survival model's Sacramento station) over the season.

### delta_arrivals.csv, delta_arrivals_cumulative.csv

One row per scenario pair, tributary and arrival week (long format).

| Column | Meaning |
|---|---|
| `arrival_season_week` | Week of the season the fish arrive at the Delta, counted from 1 (Julian week 45, early November). Weeks 1 to 31 are the trap season (to late May); later weeks hold fish still in transit. |
| `arrival_julian_week` | The same week as a Julian week (45 to 53, then 1 onward; 23 and up are past the trap season). |
| `arrival_week_end_date` | Last day of the arrival week. |
| `median`, `lo80`, `hi80` | `delta_arrivals.csv`: fish arriving **during** the week. `delta_arrivals_cumulative.csv`: fish arrived **by the end of** the week. The cumulative interval is from each draw's running total, so it is not the sum of the weekly intervals; the last week equals `delta_jpe.csv`. |

### delta_arrival_timing.csv

| Column | Meaning |
|---|---|
| `share_arrived` | Share of the Delta JPE that has arrived: 0.1, 0.5, 0.9. |
| `median`, `lo80`, `hi80` | **Dates**: the last day of the arrival week by which that share has arrived, over draws. |

### delta_headline.csv

One row per scenario pair, for the headline numbers. `jpe_median`, `jpe_lo80`, `jpe_hi80`: the Delta JPE summed over all tributaries (the `total` row of `delta_jpe.csv`). `half_arrived_median`, `half_arrived_lo80`, `half_arrived_hi80`: the date by which half of it has reached the Delta (`share_arrived` 0.5 of `delta_arrival_timing.csv`).

### trap_forecasts.csv

| Column | Meaning |
|---|---|
| `median`, `lo80`, `hi80` | Season total of spring-run juveniles passing the trap. |
| `has_catch` | TRUE if the trap caught any fish by the forecast's last week of data. |
| `observed` | TRUE if this version's fit used the trap's abundance to date; FALSE means forecast from its priors alone (no usable timing prior, or no abundance to date in this version: no catch for `low`, `medium`, `high`, no BT-SPAS-X fit for `btspasx`). |
| `has_btspasx_fit` | `btspasx` rows only: TRUE if the trap had a BT-SPAS-X fit this season. |
| `marked_weeks` | `btspasx` rows only: weeks where BT-SPAS-X abundance sits at the model's upper bound. |
| `marked_share` | `btspasx` rows only: share of the abundance to date in those weeks. |

### summary.csv, diagnostics.csv, fit_diagnostics.csv

`summary.csv`: one row per scenario, model parameter and tributary. `parameter`: `pred_lgNtot` log season total at the trap (log fish), `lt_cp` logit share of the run passed by the trap by the data week. `posterior::rhat`, `posterior::ess_bulk`, `posterior::ess_tail`: convergence (R-hat should be under 1.01) and effective sample sizes. `observed` as in `trap_forecasts.csv` (by scenario).

`diagnostics.csv`: one row per scenario and MCMC chain. `num_divergent` divergent transitions, `num_max_treedepth` iterations that hit the maximum tree depth (both should be 0), `ebfmi` energy Bayesian fraction of missing information (under 0.3 is a problem).

`fit_diagnostics.csv`: one row per scenario, from `SRJPEmodel::compute_diagnostics()`, over every parameter of the fit. `max_rhat` and `min_ess_per_chain` are the worst values (`rhat_variable` and `ess_variable` name the parameter), `n_divergent`, `n_max_treedepth` and `min_ebfmi` the sampler checks. `pass` is TRUE if R-hat is at most 1.01, ESS at least 100 per chain, there are no divergences or tree-depth hits, and E-BFMI is at least 0.3; otherwise `flag_reasons` says why. A flagged fit does not stop the run.

### survival_flags.csv

One row per discharge scenario and tributary. `share_clamped`: share of trap weeks x draws where discharge was outside the survival model's fitted range and was clamped to it. `share_below_70mm`: share where fish were smaller than the tagged fish (70 mm), so survival used the Lorenzen size rule.

### model_inputs.csv

The JPE model's inputs. These are structured to have one row per tributary.

| Column | Meaning |
|---|---|
| `has_catch` | Any fish caught by the data week. |
| `obs_lgC_spring`, `obs_sd` | Mean and sd over PLAD draws of log(spring-run catch to date, fish). |
| `cp_usable` | TRUE if the timing curve gives a usable prior on the share passed by the data week. |
| `cp_mu`, `cp_sd` | Prior on the logit share of the run passed by the data week (timing curves of past years). |
| `srNtot_mu`, `srNtot_sd` | Stock-recruit prior on the log season total (log fish). |
| `n_trials`, `p_mean`, `p_low`, `p_high` | Past efficiency trials: count, pooled efficiency (recaptures / releases), and the 10th and 90th percentile of single-trial efficiency (the `medium`, `low` and `high` abundance scenarios divide by these, in that order). |
| `jweek`, `n_years`, `log_ratio_median`, `log_ratio_sd` | Data week (Julian), and the rescaling of catch / efficiency to past BT-SPAS-X abundance at that week: years used, median and sd of the log ratio. |
| `observed` | `has_catch` and `cp_usable`: the `low`, `medium` and `high` fits use the trap's abundance to date. |
| `btspasx_mu`, `btspasx_sd`, `marked_weeks`, `marked_share` | Log BT-SPAS-X spring-run abundance to date (fish) and its sd (NA with no fit), and the marked-week columns of `trap_forecasts.csv`. |
| `has_btspasx_fit` | The trap had a BT-SPAS-X fit this season. |
| `btspasx_observed` | `has_btspasx_fit` and `cp_usable`: the `btspasx` fit uses the trap's abundance to date. |

### btspasx_weeks.csv

One row per tributary and week of the season's BT-SPAS-X fit. `jweek` Julian week; `fished` the trap fished; `catch` fish caught; `upper_bound` abundance at the model's upper bound ((catch + 1) / bound efficiency); `share_at_bound` share of draws at it; `marked` the week counts as at the bound; `abundance_median` median abundance, all runs; `spring_median` median spring-run abundance (fish).
