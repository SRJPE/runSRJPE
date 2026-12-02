# 01_prepare_checkpoint_inputs.R
# -----------------------------------------------------------------------------
# Each past complete season's share of the spring run passed by each issue
# week, from the all-history BT-SPAS-X fits (past_btspasx_dir) times PLAD's
# spring-run share (plad_share_dir), paired draw by draw.
#
# Reads:  config/forecast_config.R (run_year, past_btspasx_dir, plad_share_dir)
# Writes: data/inseason/checkpoint_inputs_<run_year>.csv
#         one row per tributary, season and issue week: ybar and sd_up (median
#         and sd of the logit share passed), cens, the trap and PLAD years used
#
#   Rscript scripts/preseason/inseason/01_prepare_checkpoint_inputs.R
# -----------------------------------------------------------------------------

library(here)
source(here("config", "forecast_config.R"))
source(here("scripts", "shared_functions.R"))
source(here("scripts", "preseason", "inseason", "checkpoint_functions.R"))

run_year <- forecast_config$run_year
inputs <- map(names(checkpoint_traps), function(trib) {
  message(trib)
  season_inputs(trib, run_year, forecast_config$past_btspasx_dir, forecast_config$plad_share_dir)
}) |>
  list_rbind()

dir.create(here("data", "inseason"), showWarnings = FALSE)
out <- here("data", "inseason", paste0("checkpoint_inputs_", run_year, ".csv"))
write_csv(inputs, out)
print(count(inputs, trib, name = "rows") |> left_join(summarise(inputs, seasons = n_distinct(run_year),
                                                                first = min(run_year), last = max(run_year), .by = trib), by = "trib"))
message("Wrote ", out)
