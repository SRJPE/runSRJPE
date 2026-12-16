# 01_fit_btspasx.R
# this script fits the BT-SPAS-X juvenile abundance models (code in SRJPEmodel)
# and indexes the fits: it fits pCap + BT-SPAS-X
# abundance models -> data/btspasx/pcap_run_<date>/,
# data/btspasx/abundance_run_<date>/.
#
# Run once before the season with every past year (refit_scope = "all_history",
# the default here). That run is preseason: it uses no data from the season
# being forecast (forecast_config$run_year), neither its catch nor its
# efficiency trials. On every forecast date, scripts/forecast/run_forecast.R (step 1)
# runs this script for the current season only (refit_scope = "current_year"),
# and the output folders are dated by forecast_config$forecast_issue_date
# rather than the day it runs.
#
# These fits feed the forecast's abundance to date (section 1 of scripts/forecast/forecast_functions.R),
# the in-season timing model (scripts/preseason/inseason/), and the
# stock-recruit juvenile estimates (scripts/preseason/stockrecruit/).
#
# -----------------------------------------------------------------------------
# Outputs (data/btspasx/)
# -----------------------------------------------------------------------------
#   pcap_run_<date>/
#     kl_pcap_prior.csv         the survival model's pooled pCap prior
#                               (survival/refit/05): mean and sd of every
#                               logit_pCap draw of the Knights Landing pCap fit
#     pcap_diagnostics.csv      one row per pCap fit: R-hat, ESS, divergences,
#                               treedepth hits, E-BFMI, pass and flag_reasons
#                               (SRJPEmodel::compute_diagnostics())
#   abundance_run_<date>/
#     <fit's Drive name>.csv.gz one per site/run_year, named as the fit's .rds
#                               on the Drive, e.g.
#                               01152027-btspasx-abundance-2027-deer_creek-deer_creek-v0.0.0.csv.gz:
#                               the fit's weekly abundance draws, sims.list$N
#                               (all runs, fish), one row per draw and one
#                               column per Julian week fit
#                               (write_btspasx_draws(), shared_functions.R).
#                               Readers find it through fit_index.csv.
#     fit_index.csv             per fit: its site, trib, run_year, file (the
#                               draws CSV), md5, weeks_fit (the Julian week of
#                               each column), weeks_catch (those with catch
#                               data; the rest are imputed), draw count,
#                               SRJPEdata version and GitHub commit, and its
#                               diagnostics: max_rhat, min_ess_per_chain, the
#                               parameter with each, pass and flag_reasons. A
#                               fit that misses a threshold is flagged, not stopped
#     parameter_diagnostics.csv R-hat and ESS of every screened parameter, by fit
#     kl_weekly_pcap.csv        Knights Landing weekly pCap (see the end)
#
# Nothing is saved as .rds here: the fit objects stay in memory, and each one
# is uploaded to the model output Google Drive (scripts/gdrive_functions.R):
#   all-history run   jpe-model-output-storage/<version>/preseason-btspasx/,
#                     named by the fit date
#   season fit        jpe-model-output-storage/<version>/<month>/btspasx/,
#                     named by the forecast date
#   e.g. 01152027-btspasx-abundance-2027-deer_creek-deer_creek-v0.0.0.rds and
#        01152027-btspasx-pcapkl-v0.0.0.rds
# fit_index.csv names each abundance fit's Drive file (drive_file). A failed
# upload warns and the run continues; the script stops at the end listing
# them. Everything downstream reads the CSVs.
# -----------------------------------------------------------------------------

library(tidyverse)
library(SRJPEdata) # install if necessary using remotes::install_github()
library(SRJPEmodel) # install if necessary using remotes::install_github()
library(here)
library(rstan)
library(brms)
library(R2WinBUGS)

# STAN specs
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

# run_year of the season to fit
forecast_config_path <- here("config", "forecast_config.R")
source(forecast_config_path) # defines forecast_config
source(here("scripts", "shared_functions.R")) # for plad_weeks

# set refit_scope - if set to "all_history", this will run the 
# abundance model (BUGS) for all site/run_year combinations (takes much longer). If 
# set to "current_year", it is only run for the current run year.
# the pCap models are ALWAYS refit in full to incorporate new
# capture efificency data
refit_scope <- Sys.getenv("BTSPASX_REFIT_SCOPE", "all_history") # "all_history" | "current_year"

min_pcap_mult <- 0.5 # argument used to set ceiling (see SRJPEmodel)

if (!refit_scope %in% c("all_history", "current_year")) {
  stop("BTSPASX_REFIT_SCOPE must be 'all_history' or 'current_year', not '", refit_scope, "'", call. = FALSE)
}

# A season fit is named by its forecast date, where run_jpe_forecast() looks
# for it (forecast_config$inseason_fit_dir = NULL); an all-history fit by the
# day it ran
run_date <- if (refit_scope == "current_year") as.Date(forecast_config$forecast_issue_date) else Sys.Date()
btspasx_output_dir <- here("data", "btspasx")
pcap_output_filepath <- file.path(btspasx_output_dir, paste0("pcap_run_", run_date))
abundance_output_filepath <- file.path(btspasx_output_dir, paste0("abundance_run_", run_date))

# Google Drive folder for the fits: run_date is the fit date (all-history) or
# the forecast date (season fit), as the naming convention says
source(here("scripts", "gdrive_functions.R"))
gd_auth()
gd_btspasx_dir <- if (refit_scope == "current_year") {
  gd_path(gd_month_folder(run_date), "btspasx")
} else {
  gd_path("preseason-btspasx")
}
gd_folder(gd_btspasx_dir) # stops now, not after hours of fitting, if the folder can't be reached

# WinBUGS is not in this repository (its licence does not allow
# redistribution); see "Setup" in README.md to install it. Set WINBUGS_DIR in
# ~/.Renviron to your WinBUGS14 folder, e.g.
# WINBUGS_DIR=C:/Users/User/Documents/WinBUGS14
# Without WINBUGS_DIR, the script looks in data-raw/WinBUGS14 (git-ignored).
winbugs_filepath <- Sys.getenv("WINBUGS_DIR", unset = here("data-raw", "WinBUGS14"))
if (!file.exists(file.path(winbugs_filepath, "WinBUGS14.exe"))) {
  stop("WinBUGS14.exe not found in '", winbugs_filepath, "'. Install WinBUGS 1.4.3 ",
       "and set WINBUGS_DIR in ~/.Renviron (see Setup in README.md).", call. = FALSE)
}
winbugs_filepath <- normalizePath(winbugs_filepath, winslash = "/")

dir.create(pcap_output_filepath, recursive = TRUE, showWarnings = FALSE)
dir.create(abundance_output_filepath, recursive = TRUE, showWarnings = FALSE)


# The abundance parameters screened for convergence: the totals and weekly
# abundance the forecast uses, capture probability, and the spline and
# process-error terms
abundance_screened <- c("Ntot", "N", "lt_pCap_U", "sd.N", "sd.Ne", "Usp")

# Helper functions -------------------------------------------------------

# Knights Landing and Tisdale have their own (skewed) pCap models; every other
# site uses the all-sites model.
pcap_model_type_for_site <- function(site) {
  if (site %in% c("knights landing", "tisdale")) "one_site_skew" else "all_sites"
}

# BT-SPAS-X fits are by SRJPEdata site, which are the config's trib codes,
# except lfc (Feather River Low Flow Channel): it's fit at whichever of the
# SRJPEdata "upper feather lfc" riffles ran that year (eye, steep, or gateway
# riffle - never more than one at a time).
lfc_sites <- SRJPEdata::site_lookup |>
  filter(site_group == "upper feather lfc") |>
  distinct(site) |>
  pull(site)

# runSRJPE trib code for a BT-SPAS-X (SRJPEdata) site: the lfc riffles are one
# tributary, and SRJPEdata may still name the Butte Creek RST "okie dam"
btspas_site_to_trib <- function(site) {
  case_when(
    site %in% lfc_sites ~ "lfc",
    site == "okie dam" ~ "butte creek",
    .default = site
  )
}


# 1a. Fit pCap models -----------------------------------------------------

# The pCap models' data. The all-history run leaves out the season being
# forecast; a season fit (current_year) uses every trial, this season's
# included. prepare_pCap_inputs() only joins the catch data onto the
# efficiency trials (for flow), so filtering the trials alone would do;
# the catch data are filtered too to make the cut explicit.
pcap_catch <- SRJPEdata::weekly_juvenile_abundance_catch_data
pcap_efficiency <- SRJPEdata::weekly_juvenile_abundance_efficiency_data
if (refit_scope == "all_history") {
  pcap_catch <- filter(pcap_catch, run_year < forecast_config$run_year)
  pcap_efficiency <- filter(pcap_efficiency, run_year < forecast_config$run_year)
}

# all sites
pCap_inputs_all_sites <- prepare_pCap_inputs(
  model_type = "all_sites",
  input_catch_data = pcap_catch,
  input_efficiency_data = pcap_efficiency
)
pcap_all_sites <- fit_pCap_model(pCap_inputs_all_sites, seed = forecast_config$seed)
gd_upload(pcap_all_sites, file.path(gd_btspasx_dir, gd_file_name(run_date, "btspasx", "pcapall")))

# knights landing
pCap_inputs_kl <- prepare_pCap_inputs(
  model_type = "one_site",
  site_selection = "knights landing",
  skew = TRUE,
  input_catch_data = pcap_catch,
  input_efficiency_data = pcap_efficiency
)
pcap_kl <- fit_pCap_model(pCap_inputs_kl, seed = forecast_config$seed)
gd_upload(pcap_kl, file.path(gd_btspasx_dir, gd_file_name(run_date, "btspasx", "pcapkl")))
# The survival model's pooled pCap prior
# (scripts/preseason/survival/refit/05_fit_cwt_weekly.R): every logit_pCap
# draw of every parameter, pooled, as one normal
kl_logit_pcap <- unlist(as.data.frame(pcap_kl, pars = "logit_pCap"))
kl_logit_pcap <- kl_logit_pcap[is.finite(kl_logit_pcap)]
write_csv(
  tibble(lt_mu_pCap = mean(kl_logit_pcap), lt_sd_pCap = sd(kl_logit_pcap), n_values = length(kl_logit_pcap)),
  file.path(pcap_output_filepath, "kl_pcap_prior.csv")
)

# tisdale
pCap_inputs_tisdale <- prepare_pCap_inputs(
  model_type = "one_site",
  skew = TRUE,
  site_selection = "tisdale",
  input_catch_data = pcap_catch,
  input_efficiency_data = pcap_efficiency
)
pcap_tisdale <- fit_pCap_model(pCap_inputs_tisdale, seed = forecast_config$seed)
gd_upload(pcap_tisdale, file.path(gd_btspasx_dir, gd_file_name(run_date, "btspasx", "pcaptis")))

pcap_diagnostics <- list(pcapall = pcap_all_sites, pcapkl = pcap_kl, pcaptis = pcap_tisdale) |>
  map(\(fit) compute_diagnostics(fit, "stan")$fit) |>
  list_rbind(names_to = "pcap_fit")
write_csv(pcap_diagnostics, file.path(pcap_output_filepath, "pcap_diagnostics.csv"))
pcap_flagged <- filter(pcap_diagnostics, !pass)
if (nrow(pcap_flagged)) {
  message("pCap fits flagged:\n", paste0("  ", pcap_flagged$pcap_fit, ": ", pcap_flagged$flag_reasons, collapse = "\n"))
}


# 1b. Fit abundance models -----------------------------------------------

# Completed seasons: rst_model_years, minus the site-years it excludes for
# spring run. The table has one row per site-year for each
# apply_to ("all runs", "spring"); the spring rows carry the all-runs
# exclusions plus the spring-specific ones (tisdale 2013, herringer riffle 2008)
history <- SRJPEdata::rst_model_years |>
  ungroup() |>
  filter(apply_to == "spring", !exclude, run_year != forecast_config$run_year) |>
  distinct(site, run_year) |>
  mutate(in_progress = FALSE)

# The season in hand. rst_model_years excludes a site-year until it has 19
# sampled weeks (its rule for complete training seasons), which a season in
# progress doesn't reach until about mid-March, so it would never be fit in
# time for the May 14 forecast. Instead every modelled site with a count
# in the 31-week window is fit; ones prepare_abundance_inputs() can't use yet
# are skipped with a message (see fit_and_save_abundance())
in_progress <- SRJPEdata::weekly_juvenile_abundance_catch_data |>
  filter(
    run_year == forecast_config$run_year,
    week %in% plad_weeks,
    !is.na(count),
    site %in% SRJPEdata::rst_model_years$site
  ) |>
  distinct(site, run_year) |>
  mutate(in_progress = TRUE)

if (refit_scope == "current_year") {
  site_run_years <- in_progress

  if (nrow(site_run_years) == 0) {
    stop(
      "No catch data in SRJPEdata::weekly_juvenile_abundance_catch_data for ",
      "run_year = ", forecast_config$run_year, " (refit_scope = 'current_year'). ",
      "Check config/forecast_config.R's run_year, or update SRJPEdata (installed ",
      "from commit ", packageDescription("SRJPEdata")$RemoteSha %||% "unknown", ")."
    )
  }
} else {
  # preseason: completed seasons only
  site_run_years <- history
}

# The dates of the data this run fits: the pCap models' efficiency trials and
# the abundance fits' catch (31-week window). SRJPEdata's weekly tables have
# a calendar year and week; week k is days 7(k - 1) + 1 to 7k of its year.
data_dates <- function(d) {
  jan1 <- as.Date(paste0(d$year, "-01-01"))
  c(first = min(jan1 + 7 * (d$week - 1)),
    last = max(pmin(jan1 + 7 * d$week - 1, as.Date(paste0(d$year, "-12-31")))))
}
pcap_dates <- pcap_efficiency |>
  filter(!is.na(number_released), !is.na(number_recaptured)) |>
  data_dates()
abundance_dates <- SRJPEdata::weekly_juvenile_abundance_catch_data |>
  filter(week %in% plad_weeks, !is.na(count)) |>
  semi_join(site_run_years, by = c("site", "run_year")) |>
  data_dates()
cli::cli_alert_info(paste0(
  "BT-SPAS-X ", refit_scope, " run (run_year ", forecast_config$run_year, "): ",
  "pCap efficiency trials ", pcap_dates["first"], " to ", pcap_dates["last"], "; ",
  "abundance catch ", abundance_dates["first"], " to ", abundance_dates["last"]
))

# attach the right pCap fit/model type per row so each row is self-contained for pmap
site_run_years <- site_run_years |>
  mutate(
    pcap_model_type = map_chr(site, pcap_model_type_for_site),
    pcap_object = map(site, function(s) {
      if (s == "knights landing") {
        pcap_kl
      } else if (s == "tisdale") {
        pcap_tisdale
      } else {
        pcap_all_sites
      }
    })
  )

fit_and_save_abundance <- function(
  site,
  run_year,
  pcap_model_type,
  pcap_object,
  in_progress = FALSE,
  ...
) {
  message(paste("fitting btspasx for", site, "and", run_year))

  # A season in progress can be too short to fit yet (SRJPEmodel skips fewer
  # than 4 weeks, and refuses a site with a single efficiency trial), so its
  # failures skip that site-year; a completed season's still stop the run
  # prepare_abundance_inputs() simulates the pCap priors. Seeded for each
  # site-year, so a fit doesn't depend on which ones ran before it
  set.seed(forecast_config$seed)
  abundance_inputs <- tryCatch(
    prepare_abundance_inputs(
      site = site,
      run_year = run_year,
      pCap_model_type = pcap_model_type,
      min_pCap_mult = min_pcap_mult,
      pCap_model_object = pcap_object
    ),
    error = function(e) {
      if (!in_progress) stop(e)
      message("skipping ", site, " ", run_year, " (season in progress): ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(abundance_inputs)) {
    message("no abundance fit for ", site, " ", run_year)
    return(NULL)
  }

  # The weeks with catch data (a count, zeros included). BT-SPAS-X imputes the
  # rest of weeks_fit, e.g. the weeks an in-progress season hasn't reached yet
  weeks_catch <- abundance_inputs$weeks_fit[abundance_inputs$inputs$data$Uwc_ind]
  if (length(weeks_catch) == 0) {
    stop(
      "prepare_abundance_inputs() gave no catch-week indices (inputs$data$Uwc_ind) for ",
      site, " ", run_year, "; fit_index.csv's weeks_catch needs them"
    )
  }

  abundance_fit <- fit_abundance_model_BUGS(abundance_inputs, winbugs_filepath, seed = forecast_config$seed)

  drive_file <- gd_file_name(run_date, "btspasx", "abundance", run_year = run_year,
                             stream = gd_stream(site), site = site)
  gd_upload(abundance_fit, file.path(gd_btspasx_dir, drive_file))

  # What everything downstream reads: the weekly abundance draws, columns
  # named by the Julian week fit
  # named as the fit's .rds on the Drive (the storage convention for a CSV
  # extracted from one fit)
  draws_path <- file.path(abundance_output_filepath, sub("[.]rds$", ".csv.gz", drive_file))
  write_btspasx_draws(abundance_fit$sims.list$N, abundance_inputs$weeks_fit, draws_path)

  diagnostics <- compute_diagnostics(abundance_fit, "bugs", variables = abundance_screened)

  # weeks_fit says which column of sims.list$N is which Julian week; only
  # N and lt_pCap_U (for kl_weekly_pcap.csv below) are kept from the fit
  list(
    site = site,
    run_year = run_year,
    draws_path = draws_path,
    drive_file = drive_file,
    N = abundance_fit$sims.list$N,
    lt_pCap_U = abundance_fit$sims.list$lt_pCap_U,
    weeks_fit = abundance_inputs$weeks_fit,
    weeks_catch = weeks_catch,
    diagnostics = diagnostics
  )
}

abundance_results <- pmap(site_run_years, fit_and_save_abundance) |>
  compact() # site-years skipped above

# Which Julian week each column of a fit's sims.list$N is (weeks_fit; also
# the draws CSV's column names), and which of those weeks had catch data
# (weeks_catch). The fit objects carry neither (both come from
# prepare_abundance_inputs()). Its nx sums weeks_fit's weeks from
# Julian week 45 through the forecast week, BT-SPAS-X's estimates for weeks
# without catch (trap gaps) included; weeks_catch says which of those weeks
# are data, e.g. whether the latest weeks are still imputed.
fit_index <- abundance_results |>
  map_dfr(function(result) {
    tibble(
      btspas_site = result$site,
      trib = btspas_site_to_trib(result$site),
      run_year = result$run_year,
      file = basename(result$draws_path),
      md5 = unname(tools::md5sum(result$draws_path)),
      drive_file = result$drive_file, # the fit's .rds, in gd_btspasx_dir
      weeks_fit = paste(result$weeks_fit, collapse = ";"),
      weeks_catch = paste(result$weeks_catch, collapse = ";"),
      n_draws = nrow(result$N),
      select(result$diagnostics$fit, max_rhat, rhat_variable, min_ess_per_chain, ess_variable, pass, flag_reasons),
      srjpedata_version = as.character(packageVersion("SRJPEdata")),
      # the version string isn't bumped when the data are refreshed; the
      # GitHub commit it was installed from is
      # (installed from a local clone there's no RemoteSha; SRJPEDATA_SHA
      # names the clone's commit)
      srjpedata_sha = packageDescription("SRJPEdata")$RemoteSha %||% Sys.getenv("SRJPEDATA_SHA", NA_character_),
      # SRJPEmodel's site lists must use SRJPEdata's site names (e.g. "butte
      # creek" from 1.1.0); an older SRJPEmodel silently drops the site
      srjpemodel_sha = packageDescription("SRJPEmodel")$RemoteSha %||% NA_character_,
      fitted_on = as.character(Sys.Date())
    )
  })
write_csv(fit_index, file.path(abundance_output_filepath, "fit_index.csv"))

abundance_results |>
  map(\(result) mutate(result$diagnostics$parameters, btspas_site = result$site, run_year = result$run_year, .before = 1)) |>
  list_rbind() |>
  write_csv(file.path(abundance_output_filepath, "parameter_diagnostics.csv"))
flagged <- filter(fit_index, !pass)
message(nrow(flagged), " of ", nrow(fit_index), " abundance fits flagged by the diagnostics (fit_index.csv)")
if (nrow(flagged)) message(paste0("  ", flagged$btspas_site, " ", flagged$run_year, ": ", flagged$flag_reasons, collapse = "\n"))

# Knights Landing weekly capture probability, for the survival model's CWT fits
# (scripts/preseason/survival/refit/05 and 06). One row per Knights Landing fit
# and run week (1-31 = Julian weeks 45-53, then 1-22): the posterior mean, sd and
# 95% interval of logit pCap, and the median pCap. Covers every year only after
# a refit_scope = "all_history" run.
kl_weekly_pcap <- abundance_results |>
  keep(\(result) result$site == "knights landing") |>
  map_dfr(function(result) {
    lt <- result$lt_pCap_U # draws x weeks_fit
    tibble(
      fit = paste0(result$site, "_", result$run_year),
      week = match(result$weeks_fit, plad_weeks),
      lp_mean = colMeans(lt),
      lp_sd = apply(lt, 2, sd),
      lp_q025 = apply(lt, 2, quantile, 0.025),
      lp_q975 = apply(lt, 2, quantile, 0.975),
      p_median = plogis(apply(lt, 2, median))
    )
  })
write_csv(kl_weekly_pcap, file.path(abundance_output_filepath, "kl_weekly_pcap.csv"))

message("BT-SPAS-X run complete. Outputs written under: ", btspasx_output_dir,
        "; fits uploaded to ", gd_btspasx_dir)
gd_report_failures()
