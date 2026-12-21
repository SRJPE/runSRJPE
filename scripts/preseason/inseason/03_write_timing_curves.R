# 03_write_timing_curves.R
# -----------------------------------------------------------------------------
# Joins each tributary's issue-week draws into timing curves: the cumulative
# share of the run passed by each calendar week, one row per draw. This is the
# file the forecast reads (read_timing_curves() in scripts/forecast/forecast_functions.R).
#
# Reads:  data/inseason/checkpoint_draws_<run_year>.csv.gz (step 02)
#         data/inseason/checkpoint_inputs_<run_year>.csv, checkpoint_diagnostics_<run_year>.csv
# Writes: data/inseason/timing_<run_year>.csv.gz   trib, draw, then one column per
#           calendar week (Sep-07 ... Aug-31, model weeks 1-53)
#         data/inseason/timing_manifest_<run_year>.csv   seasons, diagnostics and
#           inputs behind each tributary's curves
#
#   Rscript scripts/preseason/inseason/03_write_timing_curves.R
# -----------------------------------------------------------------------------

library(here)
library(tidyr)
source(here("config", "forecast_config.R"))
source(here("scripts", "shared_functions.R"))
source(here("scripts", "preseason", "inseason", "checkpoint_functions.R"))

run_year <- forecast_config$run_year
draws <- read_csv(here("data", "inseason", paste0("checkpoint_draws_", run_year, ".csv.gz")), show_col_types = FALSE)
inputs <- read_csv(here("data", "inseason", paste0("checkpoint_inputs_", run_year, ".csv")), show_col_types = FALSE)
diagnostics <- read_csv(here("data", "inseason", paste0("checkpoint_diagnostics_", run_year, ".csv")), show_col_types = FALSE)

tribs <- names(checkpoint_traps)
curves <- map(set_names(tribs), function(trib) {
  week_draws <- draws |>
    filter(trib == !!trib) |>
    pivot_wider(id_cols = draw, names_from = model_week, values_from = share) |>
    select(all_of(as.character(issue_weeks))) |>
    as.matrix()
  # the config's seed + the tributary's position, so each tributary's curves are
  # shuffled into a different order
  m <- timing_curves(week_draws, seed = forecast_config$seed + match(trib, tribs))
  check_timing_curve(m, trib)
  m
})

timing <- imap(curves, \(m, trib) bind_cols(tibble(trib = trib, draw = seq_len(nrow(m))), as_tibble(signif(m, 6)))) |>
  list_rbind()
out <- here("data", "inseason", paste0("timing_", run_year, ".csv.gz"))
write_csv(timing, out)

git_sha <- tryCatch(system2("git", c("-C", shQuote(here()), "rev-parse", "--short", "HEAD"), stdout = TRUE),
                    error = \(e) NA_character_)
manifest <- inputs |>
  summarise(seasons = n_distinct(run_year), first_season = min(run_year), last_season = max(run_year),
            traps = paste(unique(trap), collapse = ";"), .by = trib) |>
  left_join(summarise(diagnostics, max_rhat = max(max_rhat), divergences = sum(divergences),
                      weeks_retried = sum(adapt_delta > sampler$adapt_delta), .by = trib), by = "trib") |>
  mutate(draws = map_int(trib, \(t) nrow(curves[[t]])), run_year = run_year,
         btspasx_run = basename(forecast_config$past_btspasx_dir), plad_dir = sub(paste0("^", here(), "/"), "", forecast_config$plad_share_dir),
         srjpedata = as.character(packageVersion("SRJPEdata")), runsrjpe_commit = git_sha[1],
         written = format(Sys.time(), "%Y-%m-%d %H:%M"))
write_csv(manifest, here("data", "inseason", paste0("timing_manifest_", run_year, ".csv")))
print(manifest)
message("Wrote ", out)
