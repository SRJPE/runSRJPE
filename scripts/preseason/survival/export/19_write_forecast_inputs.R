# Survival fits, WY 2027: survival was not refit in V1. The fits this script
# reads are Bill's handoff (2026-11-19), .Rdata under their original names
# (fit_CovIndCont_studymonth_ncRE_KLdelta_MaxFlow_FL.Rdata,
# fit_CWT_gamma_G1.Rdata), uploaded as delivered to
# jpe-model-output-storage/0.0.0/survivaltt/. Copy them into results/survival/
# to run this script. A future refit uploads its fits as .rds named by the
# storage convention (e.g. <fit date>-survivaltt-telemetry-v<version>.rds).
# TODO (Google Drive): after the next refit, read the fits from the Drive with
# gd_read_rds() instead of load()-ing a local .Rdata.

# ============================================================
# scripts/preseason/survival/export/19_write_forecast_inputs.R
# (was Bill Pine's 19_write_handoff.R, survival-travel-time 0cbd256)
#
# Copies the survival files the forecast reads into data/survival/ and writes
# data/survival/MANIFEST.csv (checksums, the step that made each file, versions).
# Run after 09, 12, 12b, 13 and 15. The fits stay in results/survival/; upload
# them to the WY 2027 model fits Google Drive.
# ============================================================

library(tidyverse)
library(here)

out <- \(...) here("data", "survival", ...)
ex  <- \(...) here("results", "survival", "survival_export", ...)
tab <- \(...) here("results", "survival", "tables", ...)

# discharge/ files are reference only (step 15 is deprecated)
files <- tribble(
  ~from,                                ~file,                                 ~made_by,
  ex("survival_pars.csv.gz"),           "survival_pars.csv.gz",                "12_export_survival_pars.R",
  ex("survival_sites.csv"),             "survival_sites.csv",                  "12_export_survival_pars.R",
  ex("travel_time_pars.csv.gz"),        "travel_time_pars.csv.gz",             "12b_export_travel_time_pars.R",
  ex("travel_time_sites.csv"),          "travel_time_sites.csv",               "12b_export_travel_time_pars.R",
  ex("lorenzen_pars.csv.gz"),           "lorenzen_pars.csv.gz",                "13_export_lorenzen_pars.R",
  tab("12_scenario_seasons.csv"),       "discharge/scenario_seasons.csv",      "15_discharge_scenarios.R",
  tab("12_monthly_max_by_season.csv"),  "discharge/monthly_max_by_season.csv", "15_discharge_scenarios.R"
)
fits <- here("results", "survival", c("fit_CovIndCont_studymonth_ncRE_KLdelta_MaxFlow_FL.Rdata", "fit_CWT_gamma_G1.Rdata"))

missing <- filter(files, !file.exists(from))
if (nrow(missing) > 0) { print(select(missing, from, made_by)); stop("Run the steps above first") }

# The fits must match data/survival/fit_checksums.csv (step 09)
ref <- read_csv(out("fit_checksums.csv"), show_col_types = FALSE)
stopifnot("fits differ from data/survival/fit_checksums.csv: run 09" =
            setequal(unname(tools::md5sum(fits)), ref$md5))

dir.create(out("discharge"), recursive = TRUE, showWarnings = FALSE)
stopifnot(all(file.copy(files$from, out(files$file), overwrite = TRUE, copy.date = TRUE)))

git_sha <- tryCatch(system2("git", c("-C", shQuote(here()), "rev-parse", "--short", "HEAD"), stdout = TRUE),
                    error = \(e) NA_character_, warning = \(w) NA_character_)
manifest <- files |>
  mutate(bytes = file.size(out(file)), md5 = unname(tools::md5sum(out(file)))) |>
  select(file, bytes, md5, made_by) |>
  bind_rows(
    transmute(ref, file = paste0("fit: ", file), bytes, md5, made_by = "Google Drive (WY 2027 model fits)"),
    tibble(file = c("SRJPEdata version", "R version", "CmdStan version", "runSRJPE git commit"),
           made_by = c(as.character(packageVersion("SRJPEdata")), R.version.string,
                       tryCatch(as.character(cmdstanr::cmdstan_version()), error = \(e) NA_character_),
                       git_sha[1] %||% NA_character_))
  ) |>
  mutate(written = format(Sys.time(), "%Y-%m-%d %H:%M"))
write_csv(manifest, out("MANIFEST.csv"))
print(manifest, n = Inf, width = Inf)
