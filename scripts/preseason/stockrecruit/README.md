# Stock-recruit model (preseason)

A Bayesian Ricker model of log juveniles per spawner with no covariates: `mu` (density-independent) or `null` (with spawners, `beta ≤ 0`). One model is fit per tributary, for the adult series the config names (`adult_data_type` in `forecast_config$tributaries`); `data/stockrecruit/model_choice.csv` holds the selected model for each tributary and adult series, so a tributary can have more than one row. Its draws give the forecast's prior on each trap's season total (`stock_recruit_prior()` in section 1 of `scripts/forecast/forecast_functions.R`).

Ported from `SRJPE/stock-recruit` (main, `d06b9e2`): the Stan models (unchanged), the observation moments, inits, diagnostic screen and sampler tiers (`R/workflow_helpers.R`), and the WY 2027 forecast fits (`data-raw/wy_2027_forecast/`), with cmdstanr in place of rstan. Not ported: covariate models, leave-one-out cross-validation and model selection. The model choice is fixed from the stock-recruit team's selection of 2026-11-06 (commit `569c228`); where it chose a covariate model, its `mu`/`null` baseline is used.

Run once before the season from the repo root after the `all_history` BT-SPAS-X run (`past_btspasx_dir` in the config):

| Step | What | Writes (`data/stockrecruit/`) |
|---|---|---|
| `01_prepare_juvenile_estimates.R` | Annual spring-run juveniles by site and brood year: BT-SPAS-X × PLAD draws, summed over the season | `juvenile_estimates/juv_estimates.csv` and QA files |
| `02_fit_stock_recruit.R` | Pairs juveniles with `SRJPEdata::annual_adult` spawners (the config's adult series) and fits each tributary's model, escalating the sampler until clean (R-hat ≤ 1.01, ESS ≥ 100 per chain, no divergences, E-BFMI ≥ 0.3, no treedepth hits); a series that never gets a clean fit is flagged (`pass`, `flag_reasons` in `stock_recruit_fits.csv`), not stopped | `stock_recruit_draws.csv`, `stock_recruit_fits.csv`, `stock_recruit_diagnostics.csv`, `stock_recruit_data.csv` |

Functions are in `stock_recruit_functions.R`. Step 01 reproduces the stock-recruit repository's juvenile estimates exactly from the same BT-SPAS-X run and PLAD release except that `muJuv` is in fish whereas previous work was in thousands of fish.
