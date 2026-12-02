# 02_fit_checkpoint.R
# -----------------------------------------------------------------------------
# Fits the checkpoint (stan/model_checkpoint_uni_wy.stan) once per tributary
# and issue week (model weeks 10-39), with cmdstanr: 4 chains x 1000 warmup +
# 1000 sampling draws. Stops if any fit misses the gate (max R-hat 1.01, no
# divergences, every chain finished).
#
# Reads:  data/inseason/checkpoint_inputs_<run_year>.csv (step 01)
# Writes: data/inseason/checkpoint_draws_<run_year>.csv.gz: trib, model_week,
#           draw, share (about 5 MB, committed)
#         data/inseason/checkpoint_diagnostics_<run_year>.csv
# Uploads one .rds per tributary to the model output Google Drive, inseason/,
# named by the fit date: a list of its 30 issue-week fits (cmdstanr), named
# model_week_10 ... model_week_39, e.g.
#   11202026-inseason-checkpoint-2027-deer_creek-deer_creek-v0.0.0.rds
# (stream = the tributary's adult_stream in the config); the diagnostics name
# it (drive_file).
#
#   Rscript scripts/preseason/inseason/02_fit_checkpoint.R
# -----------------------------------------------------------------------------

library(here)
library(cmdstanr)
source(here("config", "forecast_config.R"))
source(here("scripts", "shared_functions.R"))
source(here("scripts", "preseason", "inseason", "checkpoint_functions.R"))
source(here("scripts", "gdrive_functions.R"))
gd_auth()
gd_inseason_dir <- gd_path("inseason")
gd_folder(gd_inseason_dir) # stops now if the folder can't be reached

run_year <- forecast_config$run_year
inputs <- read_csv(here("data", "inseason", paste0("checkpoint_inputs_", run_year, ".csv")), show_col_types = FALSE)
model <- cmdstan_model(here("scripts", "preseason", "inseason", "stan", "model_checkpoint_uni_wy.stan"))

# One tributary at a time: fit its issue weeks, upload them as one file, then
# keep only the draws and diagnostics
fits <- inputs |>
  group_split(trib) |>
  map(function(trib_inputs) {
    trib <- trib_inputs$trib[1]
    week_fits <- trib_inputs |>
      group_split(model_week) |>
      map(function(week_inputs) {
        message(trib, " model week ", week_inputs$model_week[1])
        fit_issue_week(week_inputs, model)
      })
    stream <- forecast_config$tributaries$adult_stream[match(trib, forecast_config$tributaries$trib)]
    if (is.na(stream)) stop(trib, " is not in forecast_config$tributaries (its adult_stream names the Drive file)")
    drive_file <- gd_file_name(Sys.Date(), "inseason", "checkpoint", run_year = run_year, stream = stream, site = trib)
    week_names <- paste0("model_week_", map_int(week_fits, \(f) f$diagnostics$model_week))
    gd_upload(set_names(map(week_fits, \(f) gd_load_cmdstan(f$fit)), week_names), file.path(gd_inseason_dir, drive_file))
    map(week_fits, \(f) list(draws = f$draws, diagnostics = mutate(f$diagnostics, drive_file = drive_file)))
  }) |>
  list_flatten()

draws <- map(fits, \(f) tibble(trib = f$diagnostics$trib, model_week = f$diagnostics$model_week,
                               draw = seq_along(f$draws), share = signif(f$draws, 6))) |>
  list_rbind()
diagnostics <- map(fits, "diagnostics") |>
  list_rbind()

dir.create(here("data", "inseason"), recursive = TRUE, showWarnings = FALSE)
write_csv(draws, here("data", "inseason", paste0("checkpoint_draws_", run_year, ".csv.gz")))
write_csv(diagnostics, here("data", "inseason", paste0("checkpoint_diagnostics_", run_year, ".csv")))

missed <- filter(diagnostics, !(max_rhat <= timing_gate$max_rhat & divergences <= timing_gate$divergences &
                                  chains == sampler$chains))
if (nrow(missed)) {
  print(missed)
  stop("fits above miss the gate (max R-hat ", timing_gate$max_rhat, ", ", timing_gate$divergences, " divergences)")
}
message("All ", nrow(diagnostics), " fits pass the gate")
gd_report_failures()
