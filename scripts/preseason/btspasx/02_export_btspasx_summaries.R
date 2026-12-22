# 02_export_btspasx_summaries.R
# -----------------------------------------------------------------------------
# BT-SPAS-X abundance as two summary CSVs everyone can work from. Reads the
# weekly abundance draws (one .csv.gz per site and run year, listed in
# fit_index.csv) in one fit folder written
# by 01_fit_btspasx.R and writes beside it, in data/btspasx/:
#
#   btspasx_weekly_<run>.csv   one row per site, run year and Julian week:
#     posterior mean, sd and quantiles of weekly abundance N (all runs, fish),
#     mean and sd of log N, and whether the week had catch (otherwise imputed)
#   btspasx_annual_<run>.csv   one row per site and run year: the season
#     total Ntot, the same summaries, plus the fit's provenance (SRJPEdata and
#     SRJPEmodel commits, weeks fit, draws)
#
# All runs, not spring run: the spring-run share (PLAD) is applied downstream. Weeks are Julian weeks (week k = days 7(k-1)+1 to 7k).
#
#   "C:\Program Files\R\R-4.5.2\bin\Rscript.exe" scripts/preseason/btspasx/02_export_btspasx_summaries.R [fit folder]
#   default: forecast_config$past_btspasx_dir, the all-history run folder
#   01_fit_btspasx.R writes (data/btspasx/abundance_run_<date>/)
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
})
source(here("config", "forecast_config.R"))   # past_btspasx_dir
source(here("scripts", "shared_functions.R")) # read_btspasx_draws()

# The fit folder: a command-line argument, else the all-history run the config
# names (run_preseason_models.R stops after 01_fit_btspasx.R until
# past_btspasx_dir is that run's abundance_run_<date>/ folder)
fit_dir <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(fit_dir)) fit_dir <- forecast_config$past_btspasx_dir
if (!file.exists(file.path(fit_dir, "fit_index.csv"))) {
  stop("No fit_index.csv in ", fit_dir, ". Set past_btspasx_dir in config/forecast_config.R ",
       "to the abundance_run_<date>/ folder 01_fit_btspasx.R wrote.", call. = FALSE)
}
run <- sub("^abundance_run_", "", basename(fit_dir))
index <- read_csv(file.path(fit_dir, "fit_index.csv"), col_types = cols(.default = "c"))

summ <- function(x) {
  q <- quantile(x, c(0.025, 0.1, 0.5, 0.9, 0.975), names = FALSE)
  lx <- log(pmax(x, 1)) # one fish floor for the log moments; zero-draw weeks exist
  tibble(mean = mean(x), sd = sd(x), q2.5 = q[1], q10 = q[2], median = q[3], q90 = q[4], q97.5 = q[5],
         log_mean = mean(lx), log_sd = sd(lx))
}

weekly <- list()
annual <- list()
for (i in seq_len(nrow(index))) {
  r <- index[i, ]
  N <- read_btspasx_draws(file.path(fit_dir, r$file)) # draws x weeks fit, all runs
  weeks <- as.integer(strsplit(r$weeks_fit, ";")[[1]])
  catch <- as.integer(strsplit(r$weeks_catch, ";")[[1]])
  stopifnot(identical(btspasx_draw_weeks(N), weeks)) # strata are the weeks fit, in order
  weekly[[i]] <- bind_rows(lapply(seq_along(weeks), function(k) summ(N[, k]))) |>
    mutate(btspas_site = r$btspas_site, trib = r$trib, run_year = as.integer(r$run_year),
           jweek = weeks, catch_week = weeks %in% catch, .before = 1)
  annual[[i]] <- summ(rowSums(N)) |> # Ntot (the BUGS model's Ntot <- sum(N[]))
    mutate(btspas_site = r$btspas_site, trib = r$trib, run_year = as.integer(r$run_year), .before = 1) |>
    mutate(n_weeks_fit = length(weeks), n_weeks_catch = length(catch), n_draws = nrow(N),
           srjpedata_version = r$srjpedata_version, srjpedata_sha = r$srjpedata_sha,
           srjpemodel_sha = r$srjpemodel_sha, fitted_on = r$fitted_on, fit_file = r$file)
}
out_dir <- dirname(fit_dir)
weekly <- bind_rows(weekly) |> arrange(btspas_site, run_year, match(jweek, c(45:53, 1:44)))
annual <- bind_rows(annual) |> arrange(btspas_site, run_year)
write_csv(weekly, file.path(out_dir, paste0("btspasx_weekly_", run, ".csv")))
write_csv(annual, file.path(out_dir, paste0("btspasx_annual_", run, ".csv")))
message("Wrote ", nrow(weekly), " site-weeks and ", nrow(annual), " site-years from ", fit_dir)
