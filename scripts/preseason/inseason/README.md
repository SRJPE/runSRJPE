# In-season timing model (preseason)

The "checkpoint" model: for each tributary and issue week estimates the share of the spring run passed by that week in past complete seasons as one normal across years on the logit (`stan/model_checkpoint_uni_wy.stan`). It uses nothing from the season being forecast. Its draws are `JPE.stan`'s timing prior and the Delta step's weekly shares.

Ported from Alex Vaisvil's `SRJPE/in-season` (main, `4c48404`; the code behind the 2027 hand-off, `3ec41bc`): the timing step of `jpe_handoff.R`, `paired_draws.R` and `prop_checkpoint_moment.R`. The Stan model is unchanged (same md5). Not ported: discharge scenarios, pace updates, shadow fits, and the Tisdale and Knights Landing curves.

Run once before the season from the repo root after the `all_history` BT-SPAS-X run (`past_btspasx_dir` in the config):

| Step | What | Writes |
|---|---|---|
| `01_prepare_checkpoint_inputs.R` | Each past season's logit share passed by each issue week: BT-SPAS-X × PLAD draws, paired (median, sd, censoring) | `data/inseason/checkpoint_inputs_<run_year>.csv` |
| `02_fit_checkpoint.R` | One fit per tributary and issue week (cmdstanr); retried if R-hat > 1.01 or any divergences; a fit that misses any diagnostic threshold is flagged (`pass`, `flag_reasons`), not stopped | `data/inseason/checkpoint_draws_<run_year>.csv.gz`, `checkpoint_diagnostics_<run_year>.csv`; the fits go to Google Drive (`inseason/`, one file per tributary) |
| `03_write_timing_curves.R` | Draws joined into curves: cumulative share passed by calendar week, one row per draw | `data/inseason/timing_<run_year>.csv.gz`, `timing_manifest_<run_year>.csv` |

Functions are in `checkpoint_functions.R`. Seasons are every complete 31-week fit before the run year; the Feather River is whichever of eye, steep or gateway riffle was fished; Mill Creek 2025 is excluded (median total 0.5 fish).
