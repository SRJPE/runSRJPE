# forecast_functions.R
# -----------------------------------------------------------------------------
# The JPE forecast as one function, run_jpe_forecast(). It is called
# by scripts/forecast/run_forecast.R with config/forecast_config.R, and can
# be called with another configuration for a hindcast.
#
# One call makes the forecast of one forecast date. Steps:
#   1. Find the forecast date in the schedule: its last week of trap data.
#   2. The stock-recruit prior for each trap, with the Yuba River's latest
#      known spawner count.
#   3. The timing prior: the share of the run passed by the data week, from
#      the timing curve of past years alone.
#   4. The abundance to date and its standard deviation, four versions
#      (capture probability scenarios):
#        low, medium, high  catch to date x PLAD spring-run share, divided by
#                           the low, medium and high capture probability
#                           scenarios (past years' efficiency trials)
#        btspasx            the season's pCap + abundance fit to date x PLAD
#                           share (step 1 of scripts/forecast/run_forecast.R)
#   5. Fit JPE.stan once per version named in
#      forecast_config$capture_probability_scenarios (cmdstanr). A trap with no abundance
#      to date in a version (no catch; for btspasx, no fit) is forecast from
#      its priors alone in that version.
#   6. The Delta step: survival by week applied to the posterior draws, under
#      each discharge scenario in forecast_config$discharge_lines (dry,
#      average, wet, similar past years), and
#      the Delta JPE by week of arrival (travel time).
#   7. Save the posterior draws, a summary table, the sampler diagnostics, the
#      forecasts at the traps and at the Delta, and a record of the inputs.
#
# Inputs and where each comes from:
#   catch and efficiency trials   SRJPEdata
#   PLAD spring-run share draws   forecast_config$plad_share_dir (data/plad/,
#                                 CSV copies in git)
#   past abundance fits           forecast_config$past_btspasx_dir (rescales the
#                                 capture probability scenarios)
#   the season's pCap + abundance forecast_config$inseason_fit_dir (every forecast
#   fit                           date; step 1 of scripts/forecast/run_forecast.R)
#   timing curves                 data/inseason/timing_<run_year>.csv.gz
#                                 (scripts/preseason/inseason/), or forecast_config$timing_file
#   stock-recruit draws           forecast_config$stock_recruit_dir (scripts/preseason/stockrecruit/)
#   spawner counts                SRJPEdata::annual_adult
#   survival export, fork length  forecast_config$survival_export_dir, forecast_config$fork_length_dir
#   discharge                     SRJPEdata
#
# This file holds every forecast function, in sections:
#   1. Abundance to date and priors        steps 1-4 below
#   2. Survival and travel time prediction  step 6; also preseason/survival/export/12, 12b, 16, 17
#   3. Delta step                           step 6
#   4. JPE.stan fit                         step 5
#   5. The forecast run, run_jpe_forecast()
# Week lookups, the PLAD readers and the timing-curve reader are in
# scripts/shared_functions.R, sourced below. cmdstanr and posterior are
# called with :: rather than attached, so posterior does not mask sd(),
# match() and %in%.
# -----------------------------------------------------------------------------

library(here)
library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)

source(here("scripts", "shared_functions.R"))    # weeks, PLAD readers, read_timing_curves()

# ════════════════════════════════════════════════════════════════════════════
# 1. ABUNDANCE TO DATE AND PRIORS
#    Used by: run_jpe_forecast() steps 1-4
# ════════════════════════════════════════════════════════════════════════════

# -----------------------------------------------------------------------------
# Inputs of the JPE forecast that come from the traps, plus the
# stock-recruit and timing priors. On every forecast date the abundance to
# date is given four ways: the catch divided by three capture probability
# scenarios (low, medium, high) from the trap's past efficiency trials, and
# the season's pCap + abundance (BT-SPAS-X) fit to date (decided 2026-11-30;
# this replaces 2026-11-19's "no pCap fit in-season before May"). The
# forecast is made once per version. The inputs:
#
#   the catch to date      each week's catch of all Chinook, scaled to the
#                          trap's standard hours fished, times the PLAD
#                          spring-run share of that week, summed to the
#                          forecast's data week
#   the trap's efficiency  from every efficiency trial at the trap in earlier
#                          run years, at three levels (a low quantile, the
#                          mean and a high quantile of the trials), put on the
#                          BT-SPAS-X scale
#   the abundance to date  the catch to date divided by that efficiency, with
#                          its standard deviation: what JPE.stan is given
#   the timing prior       the share of the run passed by the data week, from
#                          the timing curve of past years
#   the stock-recruit prior, with the Yuba River's latest known spawner count
#
# "On the BT-SPAS-X scale" (decided 2026-11-13, option 2): the stock-recruit
# prior and the post-season estimate are BT-SPAS-X season totals. For the same
# trap and year, BT-SPAS-X's total is usually larger than the catch divided by
# the trap's mean trial efficiency. So the efficiency used here is the trial
# efficiency divided by the trap's median past ratio of the two:
#
#   ratio_k = BT-SPAS-X cumulative passage through week k
#             / (cumulative standard catch through week k / mean trial efficiency)
#
# computed for every past trap-year with a BT-SPAS-X fit, with that year's own
# trials left out of the mean. The standard deviation of the abundance to date
# is the spread of that ratio across past years (with the PLAD share's own
# spread added). No separate widening is applied.
#
# Origin: ported from prototypes/mean_efficiency/01_mean_efficiency_2025.R
# (catch, efficiency levels, the past ratio, the abundance to date), the
# in-season repo's plad_draws() (the pooled PLAD share) and
# hindcast/R/hindcast_2025.R's sr_from_handoff() (the stock-recruit prior from
# the hand-off tables).
#
# Functions:
#   weekly_standard_catch()        a trap's weekly catch in season order
#   efficiency_levels()            mean, low and high trial efficiency by trap
#   past_ratio_history()           the ratio above for every past trap-year and week
#   past_ratio_by_week()           its median and sd by trap and week
#   plad_share_draws()             draws of the weekly spring-run share
#   catch_to_date()                log catch to date x PLAD share, and its sd
#   timing_prior()                 logit mean and sd of the share passed
#   abundance_to_date_levels()     log abundance to date and its sd, each efficiency level
#   latest_spawner_counts()        spawner counts, with a lag allowed where set
#   stock_recruit_prior()          log mean and sd of the season total by trap
#   The btspasx version (the season's BT-SPAS-X fit):
#   btspasx_upper_bound_efficiency()  the efficiency in the abundance model's upper bound, by trap
#   btspasx_to_date()              abundance to date from an in-season pCap +
#                                  abundance fit, with weeks at its upper bound marked
# -----------------------------------------------------------------------------

# ── Settings ────────────────────────────────────────────────────────────────
# The trap's site name in SRJPEdata and in the BT-SPAS-X fits, by tributary code
trap_site <- c(ucc = "ucc", ubc = "ubc", `mill creek` = "mill creek", `deer creek` = "deer creek",
               `butte creek` = "butte creek", hallwood = "hallwood", lfc = "eye riffle")
# The trap's folder of PLAD spring-run share files. Upper Clear Creek has none:
# its catch is taken as all spring run.
plad_share_site <- c(ubc = "ubc", `mill creek` = "mill creek", `deer creek` = "deer creek",
                     `butte creek` = "okie dam", hallwood = "hallwood", lfc = "eye riffle")
season_weeks <- c(45:53, 1:22)   # Julian weeks of the season, in order
min_ratio_years <- 8L            # past years a trap needs at a week for its own ratio
ratio_smooth_window <- 5         # weeks in the running median that smooths the ratio
one_fish <- 1                    # one fish: the floor for a draw of zero
min_usable_curve_share <- 0.5    # share of timing-curve draws that must lie strictly in (0, 1)
min_catch_sd <- 1e-3             # floor on the catch's sd (the PLAD share's sd can be near zero)

# ── Catch and efficiency trials ─────────────────────────────────────────────

# One trap's weekly catch for one run year, in season order.
# Returns one row per week of the season:
#   c_std   catch scaled to the trap's mean hours fished during efficiency
#           trials (BT-SPAS-X standardizes the same way); 0 if not fished
#   count   raw catch
#   fished  TRUE if the trap has a catch record for the week (a count, which
#           may be zero); FALSE if it did not fish
# Weeks after `through_week` (a Julian week), if given, are set to zero and
# not fished, so a forecast uses only the catch it would have had.
weekly_standard_catch <- function(site_name, run_yr, catch_data, through_week = NULL) {
  by_week <- catch_data |>
    filter(site == site_name, run_year == run_yr, week %in% season_weeks) |>
    summarise(
      c_std = sum(count * average_hours_fished_during_efficiency_trials / hours_fished, na.rm = TRUE),
      fished = any(!is.na(count)),
      count = sum(count, na.rm = TRUE),
      .by = week
    )
  by_week <- by_week[match(season_weeks, by_week$week), ]
  weekly <- tibble(jweek = season_weeks,
                   c_std = coalesce(by_week$c_std, 0),
                   count = coalesce(by_week$count, 0),
                   fished = coalesce(by_week$fished, FALSE))
  if (!is.null(through_week)) {
    later <- seq_along(season_weeks) > match(through_week, season_weeks)
    weekly$c_std[later] <- 0
    weekly$count[later] <- 0
    weekly$fished[later] <- FALSE
  }
  weekly
}

# The timing curve's column for a Julian week (the curve has 53 columns that
# start at Julian week 36).
curve_column <- function(jweek) if_else(jweek >= 45, jweek - 35L, jweek + 18L)

# Trial efficiency by trap, from the trials given (already limited to the run
# years to use). Returns one row per tributary:
#   p_mean          recaptures / releases, summed over all trials
#   p_low, p_high   the low and high quantile of single-trial efficiency
efficiency_levels <- function(trials, low_quantile = 0.1, high_quantile = 0.9) {
  trials |>
    mutate(trib = names(trap_site)[match(site, trap_site)],
           # one trial's efficiency; the half fish keeps a trial with no recapture above zero
           p_trial = (number_recaptured + 0.5) / (number_released + 1)) |>
    summarise(n_trials = n(),
              p_mean = sum(number_recaptured) / sum(number_released),
              p_low = quantile(p_trial, low_quantile, names = FALSE),
              p_high = quantile(p_trial, high_quantile, names = FALSE),
              .by = trib)
}

# ── The past ratio of BT-SPAS-X to catch over mean efficiency ───────────────

# For every past trap-year with a BT-SPAS-X fit: cumulative standard catch
# over mean efficiency and BT-SPAS-X's median cumulative passage, by week.
#   past_fits_dir  a BT-SPAS-X run folder with fit_index.csv and one draws
#                  CSV (<site>_<run year>.csv.gz) per trap-year
#   trials         efficiency trials to use (earlier run years only)
#   before_year    only fits of run years before this one
# Reads one draws file per trap-year, so it takes a minute or two. Returns
# (trib, run_year, jweek, season_position, log_ratio).
# INPUT CHECK (2026-11-19): past_fits_dir defaults to
# data/btspasx/abundance_run_2026-11-05/ (forecast_config$past_btspasx_dir), which is not on
# disk. Regenerate with scripts/preseason/btspasx/01_fit_btspasx.R (refit_scope = "all_history").
past_ratio_history <- function(past_fits_dir, catch_data, trials, tribs, before_year) {
  fit_index <- read.csv(file.path(past_fits_dir, "fit_index.csv"), colClasses = "character") |>
    filter(btspas_site %in% trap_site[tribs], as.integer(run_year) < before_year)
  one_fit <- function(i) {
    site_name <- fit_index$btspas_site[i]
    run_yr <- as.integer(fit_index$run_year[i])
    abundance_draws <- read_btspasx_draws(file.path(past_fits_dir, fit_index$file[i])) # draws x weeks, all runs
    fit_weeks <- as.integer(strsplit(fit_index$weeks_fit[i], ";")[[1]])
    if (!identical(btspasx_draw_weeks(abundance_draws), fit_weeks)) return(NULL) # the index and the draws disagree: skip
    abundance_draws <- unname(abundance_draws)
    # the year's own trials are left out of the mean efficiency
    other_years <- filter(trials, site == site_name, run_year != run_yr)
    p_mean <- sum(other_years$number_recaptured) / sum(other_years$number_released)
    catch_year <- weekly_standard_catch(site_name, run_yr, catch_data)
    position <- match(fit_weeks, season_weeks)
    cumulative_draws <- t(apply(abundance_draws, 1, cumsum))
    tibble(trib = names(trap_site)[match(site_name, trap_site)],
           run_year = run_yr,
           jweek = fit_weeks,
           season_position = position,
           catch_over_efficiency = cumsum(catch_year$c_std[position]) / p_mean,
           btspasx = apply(cumulative_draws, 2, median))
  }
  map(seq_len(nrow(fit_index)), one_fit) |>
    list_rbind() |>
    filter(is.finite(catch_over_efficiency), catch_over_efficiency > 0, btspasx > 0) |>
    mutate(log_ratio = log(btspasx / catch_over_efficiency))
}

# For each position of x, the value at the nearest position where ok is TRUE.
nearest_valid <- function(x, ok) {
  valid <- which(ok)
  x[vapply(seq_along(x), function(k) valid[which.min(abs(valid - k))], integer(1))]
}

# By trap and week of the season: the median and the sd of the log ratio over
# past years. A week with fewer than min_ratio_years years takes the values of
# the nearest week with enough, and both are smoothed over weeks.
# Returns (trib, jweek, n_years, log_ratio_median, log_ratio_sd).
past_ratio_by_week <- function(history) {
  history |>
    summarise(n_years = n(), median_raw = median(log_ratio), sd_raw = sd(log_ratio), .by = c(trib, season_position)) |>
    complete(trib, season_position = seq_along(season_weeks), fill = list(n_years = 0L)) |>
    arrange(trib, season_position) |>
    mutate(
      enough = n_years >= min_ratio_years,
      log_ratio_median = nearest_valid(median_raw, enough),
      log_ratio_sd = nearest_valid(sd_raw, enough),
      log_ratio_median = as.numeric(runmed(log_ratio_median, ratio_smooth_window, endrule = "median")),
      log_ratio_sd = as.numeric(runmed(log_ratio_sd, ratio_smooth_window, endrule = "median")),
      .by = trib
    ) |>
    transmute(trib, jweek = season_weeks[season_position], n_years, log_ratio_median, log_ratio_sd)
}

# ── The PLAD spring-run share ───────────────────────────────────────────────

# Draws of the spring-run share of each week's passage at one trap, [draw x 31
# weeks]. If the run year's own PLAD file holds every week it is used. Until
# it exists, every other year's file is pooled as an equal-weight mixture:
# each draw takes a year at random, then one of that year's draws (decided
# 2026-11-10). Upper Clear Creek is all spring run.
#   plad_share_dir  folder with <site>/propSR_<year>.csv.gz (data/plad/)
plad_share_draws <- function(trib, run_year, plad_share_dir, seed, n_draws = 4000) {
  if (!trib %in% names(plad_share_site)) return(matrix(1, n_draws, length(season_weeks)))
  site_dir <- file.path(plad_share_dir, plad_share_site[[trib]])
  # one year's file as [week x draw], or NULL if it lacks a week of the season
  one_year <- function(year) {
    file <- plad_share_file(plad_share_dir, plad_share_site[[trib]], year)
    if (!file.exists(file)) return(NULL)
    shares <- read_plad_share(file) # weeks x draws
    rows <- match(season_weeks, as.integer(rownames(shares)))
    if (anyNA(rows)) return(NULL)
    unname(shares[rows, , drop = FALSE])
  }
  set.seed(seed)
  own_year <- one_year(run_year)
  if (!is.null(own_year)) return(t(own_year[, sample(ncol(own_year), n_draws, replace = TRUE), drop = FALSE]))

  years <- setdiff(plad_share_years(plad_share_dir, plad_share_site[[trib]]), run_year)
  by_year <- compact(map(set_names(years), one_year))
  if (!length(by_year)) stop("plad_share_draws(): no PLAD file with every week of the season for ", trib, " in ", site_dir)
  year_of_draw <- sample(length(by_year), n_draws, replace = TRUE)
  map(year_of_draw, function(y) by_year[[y]][, sample.int(ncol(by_year[[y]]), 1)]) |>
    do.call(what = rbind)
}

# ── The model's inputs for one trap and data week ───────────────────────────

# The catch to date for one trap and data week.
#   weekly_catch  weekly_standard_catch()'s table for the run year
#   share_draws   plad_share_draws()'s [draw x week] matrix
#   data_week     last Julian week of trap data
# Returns one row:
#   has_catch       TRUE if any fish was caught by the data week
#   obs_lgC_spring  mean over PLAD draws of log(catch to date x PLAD spring-run
#                   share), in fish; 0 with no catch
#   obs_sd          sd of that log over PLAD draws (the PLAD share's own
#                   spread), with a small floor; 1 with no catch
catch_to_date <- function(weekly_catch, share_draws, data_week) {
  through <- seq_len(match(data_week, season_weeks))
  has_catch <- sum(weekly_catch$count[through]) > 0
  # by draw: sum over weeks of standard catch x that draw's share, in fish
  spring_catch <- as.vector(share_draws[, through, drop = FALSE] %*% weekly_catch$c_std[through])
  spring_catch[spring_catch <= 0] <- one_fish
  tibble(has_catch = has_catch,
         obs_lgC_spring = if (has_catch) mean(log(spring_catch)) else 0,
         obs_sd = if (has_catch) max(sd(log(spring_catch)), min_catch_sd) else 1)
}

# Cumulative catch x PLAD share by week (median over PLAD draws), for the
# weekly shares of the passage to date in the Delta step. The efficiency
# cancels in a share, so it is left out. Returns (jweek, cum).
cumulative_spring_catch <- function(weekly_catch, share_draws) {
  by_week <- sweep(share_draws, 2, weekly_catch$c_std, `*`)
  tibble(jweek = season_weeks, cum = apply(t(apply(by_week, 1, cumsum)), 2, median))
}

# The prior on the share of the run passed by the data week, from the timing
# curve of past years alone: mean and sd of the logit over the curve draws
# strictly between 0 and 1. With too few such draws there is no usable prior
# (a week before the run starts or after it ends): usable = FALSE.
timing_prior <- function(curve, data_week) {
  column <- curve_column(data_week) # the curve's column for this Julian week
  share <- curve[, column]
  inside <- share[is.finite(share) & share > 0 & share < 1]
  usable <- length(inside) >= min_usable_curve_share * length(share)
  tibble(cp_usable = usable,
         cp_mu = if (usable) mean(qlogis(inside)) else 0,
         cp_sd = if (usable) sd(qlogis(inside)) else 1.5)
}

# The abundance to date at each efficiency level, as JPE.stan takes it, for
# a table of cells (one row per trap) with the catch to date, the trap's
# efficiency levels and the past ratio joined on.
#   mu   log(catch to date x PLAD share) - log(efficiency at the level on the
#        BT-SPAS-X scale), where the efficiency on that scale is the trial
#        efficiency divided by the trap's median past ratio. A low efficiency
#        gives a high abundance.
#   sd   sqrt(sd of the past log ratio^2 + sd of the PLAD share^2): how far a
#        season's ratio strays from the usual one, and the PLAD share's own spread
# A trap with no measured ratio takes no change of scale and sd 1.
# Returns a named list (low, medium, high: the efficiency the catch is divided
# by) of list(mu, sd), one element per cell.
abundance_to_date_levels <- function(cells) {
  scale_change <- coalesce(cells$log_ratio_median, 0)
  ratio_sd <- coalesce(cells$log_ratio_sd, 1)
  at_level <- function(efficiency) {
    list(mu = cells$obs_lgC_spring - (log(efficiency) - scale_change),
         sd = sqrt(ratio_sd^2 + cells$obs_sd^2))
  }
  list(low = at_level(cells$p_low), medium = at_level(cells$p_mean), high = at_level(cells$p_high))
}

# ── The stock-recruit prior ─────────────────────────────────────────────────

# Spawner counts for the brood year of the juveniles being forecast. A
# tributary named in `max_lag` may use its latest count from up to that many
# brood years back when the brood year's own count is not in yet (decided
# 2026-11-10 for the Yuba River, whose count arrives late). `known_through`
# (named by tributary) caps the brood years treated as known, for a hindcast.
# Returns (trib, brood_year_used, spawners).
latest_spawner_counts <- function(tributaries, brood_year, max_lag = c(hallwood = 2),
                                  known_through = NULL, annual_adult = SRJPEdata::annual_adult) {
  one_trib <- function(i) {
    trib <- tributaries$trib[i]
    lag <- if (trib %in% names(max_lag)) max_lag[[trib]] else 0
    last_known <- if (trib %in% names(known_through)) known_through[[trib]] else brood_year
    counts <- annual_adult |>
      filter(stream == tributaries$adult_stream[i], data_type == tributaries$adult_data_type[i],
             year >= brood_year - lag, year <= min(brood_year, last_known), !is.na(count)) |>
      slice_max(year, n = 1)
    if (nrow(counts) != 1) {
      stop("latest_spawner_counts(): no spawner count for ", trib, " in brood years ",
           brood_year - lag, " to ", min(brood_year, last_known))
    }
    tibble(trib = trib, brood_year_used = counts$year, spawners = counts$count)
  }
  map(seq_len(nrow(tributaries)), one_trib) |> list_rbind()
}

# The stock-recruit prior on each trap's season total, from the stock-recruit
# model's draws (scripts/preseason/stockrecruit/: stock_recruit_fits.csv names
# the model for each trap; stock_recruit_draws.csv holds its posterior draws of
# alpha, beta and the process sd). Juveniles = spawners x exp(alpha + beta x spawners +
# process error), in fish. The seed is reset for each trap, as the
# existing pipeline does. Returns (trib, srNtot_mu, srNtot_sd): mean and sd of
# the log season total.
stock_recruit_prior <- function(stock_recruit_dir, spawners, seed) {
  fits <- read_csv(file.path(stock_recruit_dir, "stock_recruit_fits.csv"), show_col_types = FALSE)
  draws <- read_csv(file.path(stock_recruit_dir, "stock_recruit_draws.csv"), show_col_types = FALSE) |>
    semi_join(fits, by = c("trib", "am", "model"))
  one_trib <- function(i) {
    trib_draws <- filter(draws, trib == spawners$trib[i])
    if (!nrow(trib_draws)) stop("stock_recruit_prior(): no stock-recruit draws for ", spawners$trib[i], "; run scripts/preseason/stockrecruit/")
    count <- spawners$spawners[i]
    set.seed(seed)
    process_error <- vapply(trib_draws$sd_pro, function(sd) rnorm(1, 0, sd), numeric(1))
    juveniles <- count * exp(trib_draws$alpha + coalesce(trib_draws$beta, 0) * count + process_error)
    tibble(trib = spawners$trib[i], srNtot_mu = mean(log(juveniles)), srNtot_sd = sd(log(juveniles)))
  }
  map(seq_len(nrow(spawners)), one_trib) |> list_rbind()
}

# ── The BT-SPAS-X number: the season's BT-SPAS-X fit to date ────────────────
# Decided 2026-11-30: on every forecast date the abundance to date is given four
# ways: the catch over low, medium and high efficiency, and BT-SPAS-X fit to the
# season so far (SRJPEmodel's abundance model, fit by step 1 of scripts/forecast/run_forecast.R).
# Weeks that hit a hard constraint of that model are marked. The model has one:
#
#   lg_N[i] ~ dnorm(Usp[i], tau.Ne) I(, lgN_max[i])
#
# the upper bound on a week's abundance,
#   (catch + 1) / (min_pCap_mult x the trap's lowest trial efficiency above zero).
# The matching lower bound on capture probability is commented out in the
# model, so nothing is marked for it.

# A draw counts as at the upper bound when it is above this share of it, and a
# week is marked when more than this share of its draws are at the bound.
at_bound_within <- 0.9
marked_week_share <- 0.5

# The efficiency in BT-SPAS-X's upper bound, by trap: min_pcap_mult times the
# lowest efficiency above zero among the trials the fit was given (earlier run
# years, and the run year through the data week) in weeks with a catch record.
# This follows SRJPEmodel's prepare_abundance_inputs(). Returns a named vector.
# Known V1 limitation: the fit itself is given whatever SRJPEdata holds when
# it runs, with no cut at the data week, so it may also have seen later
# trials; this function assumes it did not (README, "Forecast scenarios").
btspasx_upper_bound_efficiency <- function(tribs, run_yr, data_week, catch_data, efficiency_data, min_pcap_mult = 0.5) {
  later_weeks <- season_weeks[seq_along(season_weeks) > match(data_week, season_weeks)]
  one_trap <- function(trib) {
    site_name <- trap_site[[trib]]
    positive <- efficiency_data |>
      filter(site == site_name, number_released > 0,
             run_year < run_yr | (run_year == run_yr & !week %in% later_weeks)) |>
      semi_join(filter(catch_data, site == site_name), by = c("year", "run_year", "week", "stream", "site")) |>
      mutate(efficiency = number_recaptured / number_released) |>
      filter(efficiency > 0)
    if (!nrow(positive)) return(NA_real_)
    min_pcap_mult * min(positive$efficiency)
  }
  map_dbl(set_names(tribs), one_trap)
}

# BT-SPAS-X's spring-run abundance to date for one trap, from the season's fit.
#   fit_dir           the BT-SPAS-X run folder of the forecast date
#                     (fit_index.csv and <site>_<run year>.csv.gz, as
#                     scripts/preseason/btspasx/01_fit_btspasx.R writes them)
#   share_draws       plad_share_draws()'s [draw x week] matrix
#   weekly_catch      weekly_standard_catch()'s table, cut at the data week
#   bound_efficiency  the trap's value from btspasx_upper_bound_efficiency()
# Each BT-SPAS-X draw of weekly abundance is paired with one PLAD draw of the
# weekly spring-run share. Returns NULL when the trap has no fit in the folder
# (the trap is then forecast from its priors alone in the btspasx version),
# otherwise a list:
#   cell        one row: btspasx_mu and btspasx_sd, the mean and sd of the log
#               abundance to date (spring-run fish); marked_weeks,
#               the number of weeks at the upper bound; marked_share, the
#               share of the abundance to date that sits in those weeks
#   weeks       one row per week of the fit to date: catch, the upper bound,
#               the share of draws at it, marked, and the median abundance
#   cumulative  (jweek, cum): median cumulative spring-run abundance by week
#               of the season, for the weekly shares of the Delta step
btspasx_to_date <- function(trib, run_yr, fit_dir, share_draws, weekly_catch, data_week, bound_efficiency, seed) {
  site_name <- trap_site[[trib]]
  if (is.null(fit_dir) || !file.exists(file.path(fit_dir, "fit_index.csv"))) return(NULL)
  fit_row <- read.csv(file.path(fit_dir, "fit_index.csv"), colClasses = "character") |>
    filter(btspas_site == site_name, as.integer(run_year) == run_yr)
  if (nrow(fit_row) != 1 || !file.exists(file.path(fit_dir, fit_row$file))) return(NULL)
  abundance_draws <- read_btspasx_draws(file.path(fit_dir, fit_row$file)) # draws x weeks, all runs, fish
  fit_weeks <- as.integer(strsplit(fit_row$weeks_fit, ";")[[1]])
  if (!identical(btspasx_draw_weeks(abundance_draws), fit_weeks)) return(NULL) # the index and the draws disagree
  abundance_draws <- unname(abundance_draws)
  # the weeks of the fit up to the data week
  keep <- which(fit_weeks %in% season_weeks[seq_len(match(data_week, season_weeks))])
  if (!length(keep)) return(NULL)
  weeks <- fit_weeks[keep]
  abundance_draws <- abundance_draws[, keep, drop = FALSE]

  # spring-run abundance by draw and week: one PLAD draw for each BT-SPAS-X draw
  set.seed(seed)
  share_rows <- sample(nrow(share_draws), nrow(abundance_draws), replace = TRUE)
  spring_draws <- abundance_draws * share_draws[share_rows, match(weeks, season_weeks), drop = FALSE]
  to_date <- pmax(rowSums(spring_draws), one_fish) # fish

  # the upper bound of each week, as the model is given it: from the week's
  # catch, or from the mean catch of the fished weeks where the trap did not fish
  catch <- weekly_catch[match(weeks, weekly_catch$jweek), ]
  count <- if_else(catch$fished, catch$count, mean(catch$count[catch$fished]))
  upper_bound <- (count + 1) / bound_efficiency
  share_at_bound <- map_dbl(seq_along(weeks), \(w) mean(abundance_draws[, w] > at_bound_within * upper_bound[w]))
  week_table <- tibble(trib = trib, jweek = weeks, fished = catch$fished, catch = catch$count,
                       upper_bound = upper_bound, share_at_bound = share_at_bound,
                       marked = share_at_bound > marked_week_share,
                       abundance_median = apply(abundance_draws, 2, median),
                       spring_median = apply(spring_draws, 2, median))
  marked_share <- sum(week_table$spring_median[week_table$marked]) / sum(week_table$spring_median)

  # median cumulative spring-run abundance by week of the season; weeks not in
  # the fit carry the last value
  cumulative <- tibble(jweek = season_weeks, cum = 0)
  cumulative$cum[match(weeks, season_weeks)] <- apply(t(apply(spring_draws, 1, cumsum)), 2, median)
  cumulative$cum <- cummax(cumulative$cum)

  list(cell = tibble(trib = trib, btspasx_mu = mean(log(to_date)), btspasx_sd = sd(log(to_date)),
                     marked_weeks = sum(week_table$marked), marked_share = marked_share),
       weeks = week_table, cumulative = cumulative)
}

# ════════════════════════════════════════════════════════════════════════════
# 2. SURVIVAL AND TRAVEL TIME PREDICTION
#    Used by: section 3 (Delta step); preseason/survival/export/12, 12b, 16, 17
# ════════════════════════════════════════════════════════════════════════════

# ============================================================
#
# Survival and travel time from an RST to the Sacramento station (Delta
# entry), from the posterior draws exported by
#   preseason/survival/export/12_export_survival_pars.R  -> survival_pars.csv.gz, survival_sites.csv
#   preseason/survival/export/12b_export_travel_time_pars.R -> travel_time_pars.csv.gz, travel_time_sites.csv
#   preseason/survival/export/13_export_lorenzen_pars.R  -> lorenzen_pars.csv.gz
# Same formulas as the stm forecasts (SurvForecastSz_rst, TribSurvForecastSz_rst,
# TTForecastSz_rst, TTForecastTSz_rst), but at any fork length, discharge and
# release-group effect. Uses dplyr and tidyr.
#
# predict_survival(x, pars, sites, lz, small_fish, L_ref)
#   x: one row per draw x site x (week, month, ...), with columns
#      draw, site, fl_mm, cfs, e1, e2, e3
#      cfs   = monthly max discharge at the site's gauge, raw cfs
#      e1-e3 = release-group effects on the logit scale, one per reach
#              (mainstem: 3 reaches; tributary sites use e1 only). From draw_re().
#   Discharge outside the fitted range is clamped to its ends (cfs_used,
#   clamped = TRUE where that changed it).
#   small_fish: rule for fish smaller than L_ref (70 mm, the smallest tagged fish).
#     At L_ref and above all three rules are identical.
#     "extrapolate" (DEFAULT) telemetry size slope extended as a straight line
#                   on the logit scale.
#     "lorenzen"    S(L) = S(L_ref)^((L_ref / L)^c): cumulative hazard over the
#                   route scales with (L_ref / L)^c, c from the CWT gamma fit,
#                   one c per draw from lz (lorenzen_pars.csv.gz).
#     "clamp"       S(L) = S(L_ref): small fish get 70 mm survival. An upper bound.
#   TO USE LORENZEN: read lz and pass both arguments, e.g.
#     predict_survival(x, pars, sites, lz = lz, small_fish = "lorenzen")
#   To make Lorenzen the default everywhere instead, put "lorenzen" first in the
#   small_fish vector in the function definition below.
#   Not applied, by design: the CWT offset delta, the CWT group effects, and the
#   exposure term T^gamma (gamma about 0.02, so it is about 1).
#   Returns x plus cfs_used, clamped, S and size_rule ("telemetry" or the rule
#   used for that row).
#
# predict_travel_time(x, tt_pars, tt_sites, small_fish, L_ref)
#   x: draw, site, fl_mm, cfs, t1, t2, t3 (t1-t3 = release-group effects on the
#      log travel-rate scale, from draw_re(..., tt_pars = tt_pars)).
#   Travel time in days, RST to the Sacramento station: the sum over reaches of
#   exp(rate) * km / 100. Discharge is clamped as in predict_survival().
#   small_fish: rule for fish smaller than L_ref (70 mm). Identical at L_ref and above.
#     "clamp"       (DEFAULT) small fish get the 70 mm travel time. A bound.
#     "extrapolate" telemetry size slope extended in a straight line
#                   on the log travel-rate scale.
#     There is no Lorenzen-type rule for travel time.
#   Returns x plus cfs_used, clamped and
#     tt       model travel time (days): the median of individual fish
#     tt_sdlog fish-to-fish SD of log travel time (Pro_sd mainstem, Pro_sdT tributary)
#     tt_mean  mean of individual fish = tt * exp(tt_sdlog^2 / 2)
#     tt_size_rule "telemetry" or the small_fish rule used for that row
#   Individual fish travel times: tt * exp(rnorm(n(), 0, tt_sdlog)).
#
# draw_re(pars, sites, months, mode, seed, tt_pars)
#   Release-group effects for a forecast season. One effect is drawn per:
#   "none"       no effect (the stm's _nore curves)
#   "season"     draw x re_group: one effect for the whole season (what the stm does)
#   "month"      draw x month x re_group: mainstem RSTs share a month's effect;
#                Butte and Feather have their own (recommended)
#   "month_site" draw x month x site: independent for every site
#   Returns draw, month, site, e1, e2, e3 (survival). If tt_pars is given, also
#   t1, t2, t3 (travel time), drawn independently of e1-e3 (the model has no
#   correlation between them). Adding tt_pars does not change e1-e3 for a seed.
#
# predict_surv(x, pars, sites)   core survival formula, kept for scripts 12 and 16.
#   predict_survival(..., small_fish = "extrapolate") returns the same S.
# predict_surv_fl()              old name of predict_survival() (default "lorenzen"),
#   kept so earlier code still runs. New code: predict_survival().
# ============================================================

predict_survival <- function(x, pars, sites, lz = NULL,
                             small_fish = c("extrapolate", "lorenzen", "clamp"),
                             L_ref = 70) {
  small_fish <- match.arg(small_fish)
  stopifnot(!".fl_orig" %in% names(x), !".c_lz" %in% names(x))
  small <- x$fl_mm < L_ref

  if (small_fish == "extrapolate") {
    return(predict_surv(x, pars, sites) |>
             mutate(size_rule = if_else(small, "extrapolate", "telemetry")))
  }

  # survival at max(fl, L_ref); for fish at or above L_ref this is predict_surv() exactly
  out <- x |>
    mutate(.fl_orig = fl_mm, fl_mm = pmax(fl_mm, L_ref)) |>
    predict_surv(pars, sites) |>
    mutate(fl_mm = .fl_orig, size_rule = if_else(fl_mm < L_ref, small_fish, "telemetry"))

  if (small_fish == "lorenzen") {
    stopifnot("lz (lorenzen_pars.csv.gz) is needed for small_fish = 'lorenzen'" = !is.null(lz),
              all(c("draw", "c") %in% names(lz)),
              all(unique(x$draw[small]) %in% lz$draw))
    out <- out |>
      left_join(select(lz, draw, .c_lz = c), by = "draw") |>
      mutate(S = if_else(fl_mm < L_ref, S^((L_ref / fl_mm)^.c_lz), S)) |>
      select(-.c_lz)
  }
  select(out, -.fl_orig)
}

predict_surv <- function(x, pars, sites) {
  stopifnot(all(x$site %in% sites$site))
  x |>
    # .curve so a 'curve' column already in x can't collide with the site table's
    left_join(select(sites, site, .curve = curve, r1, r2, r3, cfs_mult, mux, sdx,
                     cfs_lo, cfs_hi, musz, sdsz), by = "site") |>
    left_join(pars, by = "draw") |>
    mutate(
      cfs_site = cfs * cfs_mult,
      cfs_used = pmin(pmax(cfs_site, cfs_lo), cfs_hi),
      clamped  = cfs_used != cfs_site,
      z  = (cfs_used - mux) / sdx,
      zs = (fl_mm - musz) / sdsz,
      b1 = case_when(.curve == "sac"     ~ b_sac1,
                     .curve == "butte"   ~ b_trib_butte,
                     .curve == "feather" ~ b_trib_feather),
      bc = case_when(.curve == "sac"     ~ b_cov,
                     .curve == "butte"   ~ b_covT_butte,
                     .curve == "feather" ~ b_covT_feather),
      # tributary sites have r2 = r3 = 0, so those terms are 1
      S = plogis(b1     + bc * z + b_sz * zs + e1)^r1 *
          plogis(b_sac2 + bc * z + b_sz * zs + e2)^r2 *
          plogis(b_sac3 + bc * z + b_sz * zs + e3)^r3
    ) |>
    select(all_of(names(x)), cfs_used, clamped, S)
}

predict_surv_fl <- function(x, pars, sites, lz = NULL,
                            small_fish = c("lorenzen", "clamp", "extrapolate"), L_ref = 70) {
  predict_survival(x, pars, sites, lz = lz, small_fish = match.arg(small_fish), L_ref = L_ref)
}

predict_travel_time <- function(x, tt_pars, tt_sites,
                                small_fish = c("clamp", "extrapolate"), L_ref = 70) {
  small_fish <- match.arg(small_fish)
  stopifnot(all(x$site %in% tt_sites$site),
            "x needs t1, t2, t3 (draw_re(..., tt_pars = tt_pars))" = all(c("t1", "t2", "t3") %in% names(x)))
  x |>
    select(-any_of(c("cfs_used", "clamped"))) |>   # recomputed below (same values if from predict_survival)
    left_join(select(tt_sites, site, .curve = curve, .km1 = km1, .km2 = km2, .km3 = km3,
                     .mult = cfs_mult, .mux = mux, .sdx = sdx, .lo = cfs_lo, .hi = cfs_hi,
                     .musz = musz, .sdsz = sdsz), by = "site") |>
    left_join(rename_with(tt_pars, \(n) paste0(".", n), -draw), by = "draw") |>
    mutate(
      .cfs     = cfs * .mult,
      cfs_used = pmin(pmax(.cfs, .lo), .hi),
      clamped  = cfs_used != .cfs,
      .z  = (cfs_used - .mux) / .sdx,
      .fl = if (small_fish == "clamp") pmax(fl_mm, L_ref) else fl_mm,
      .zs = (.fl - .musz) / .sdsz,
      .a1 = case_when(.curve == "sac"     ~ .t_sac1,
                      .curve == "butte"   ~ .t_trib_butte,
                      .curve == "feather" ~ .t_trib_feather),
      .c1 = case_when(.curve == "sac"     ~ .t_cov,
                      .curve == "butte"   ~ .t_covT_butte,
                      .curve == "feather" ~ .t_covT_feather),
      # reach 1: RST to Woodson Bridge (mainstem) or RST to Sacramento (tributary);
      # reaches 2 and 3 (Woodson-Butte, Butte-Sacramento) are mainstem only (km2 = km3 = 0 otherwise)
      tt = exp(.a1 + .c1 * .z + .t_sz * .zs + t1) * .km1 / 100 +
        if_else(.km2 > 0, exp(.t_sac2 + .t_cov * .z + .t_sz * .zs + t2) * .km2 / 100, 0) +
        if_else(.km3 > 0, exp(.t_sac3 + .t_cov * .z + .t_sz * .zs + t3) * .km3 / 100, 0),
      tt_sdlog = if_else(.curve == "sac", .pro_sd, .pro_sdT),
      tt_mean  = tt * exp(tt_sdlog^2 / 2),
      tt_size_rule = if_else(fl_mm < L_ref, small_fish, "telemetry")
    ) |>
    select(-starts_with("."))
}

draw_re <- function(pars, sites, months,
                    mode = c("none", "season", "month", "month_site"), seed,
                    tt_pars = NULL) {
  mode <- match.arg(mode)
  grid <- expand_grid(draw = pars$draw, month = months, site = sites$site) |>
    left_join(select(sites, site, curve, re_group), by = "site")
  if (mode == "none") {
    out <- transmute(grid, draw, month, site, e1 = 0, e2 = 0, e3 = 0)
    if (!is.null(tt_pars)) out <- mutate(out, t1 = 0, t2 = 0, t3 = 0)
    return(out)
  }
  unit <- switch(mode,
                 season     = "re_group",
                 month      = c("month", "re_group"),
                 month_site = c("month", "site"))
  set.seed(seed)
  # u1-u3 first so e1-e3 are the same whether or not tt_pars is given
  keys <- grid |>
    distinct(across(all_of(c("draw", unit)))) |>
    mutate(u1 = rnorm(n()), u2 = rnorm(n()), u3 = rnorm(n()))
  if (!is.null(tt_pars)) {
    stopifnot("tt_pars and pars have different draws" = setequal(tt_pars$draw, pars$draw))
    keys <- mutate(keys, v1 = rnorm(n()), v2 = rnorm(n()), v3 = rnorm(n()))
  }
  out <- grid |>
    left_join(keys, by = c("draw", unit)) |>
    left_join(select(pars, draw, re_sd1, re_sd2, re_sd3, re_sdT), by = "draw")
  if (!is.null(tt_pars)) {
    out <- out |>
      left_join(select(tt_pars, draw, tt_re_sd1, tt_re_sd2, tt_re_sd3, tt_re_sdT), by = "draw") |>
      mutate(t1 = v1 * if_else(curve == "sac", tt_re_sd1, tt_re_sdT),
             t2 = if_else(curve == "sac", v2 * tt_re_sd2, 0),
             t3 = if_else(curve == "sac", v3 * tt_re_sd3, 0))
  }
  out |>
    mutate(e1 = u1 * if_else(curve == "sac", re_sd1, re_sdT),
           e2 = if_else(curve == "sac", u2 * re_sd2, 0),
           e3 = if_else(curve == "sac", u3 * re_sd3, 0)) |>
    select(draw, month, site, e1, e2, e3, any_of(c("t1", "t2", "t3")))
}

# ---- Example use in the Delta step ---------------------------------------------
# ex       <- "path/to/survival files"
# pars     <- readr::read_csv(file.path(ex, "survival_pars.csv.gz"))
# sites    <- readr::read_csv(file.path(ex, "survival_sites.csv"))
# tt_pars  <- readr::read_csv(file.path(ex, "travel_time_pars.csv.gz"))
# tt_sites <- readr::read_csv(file.path(ex, "travel_time_sites.csv"))
# lz       <- readr::read_csv(file.path(ex, "lorenzen_pars.csv.gz"))   # only for "lorenzen"
# re <- draw_re(pars, sites, months = c(11, 12, 1:5), mode = "month", seed = forecast_config$seed, tt_pars = tt_pars)
# wk: one row per site x week, with month, fl_mm (PLAD) and cfs (that month's max:
#     observed for past months, the sampled analog year for future ones; if the
#     analog year is sampled per draw, wk also has draw and you join by it)
# out <- wk |>
#   inner_join(re, by = c("site", "month"), relationship = "many-to-many") |>
#   predict_survival(pars, sites) |>                    # default: extrapolate
#   # predict_survival(pars, sites, lz = lz, small_fish = "lorenzen") |>   # Lorenzen instead
#   predict_travel_time(tt_pars, tt_sites)              # default: clamp (70 mm bound)
#   # predict_travel_time(tt_pars, tt_sites, small_fish = "extrapolate") # telemetry slope instead

# ════════════════════════════════════════════════════════════════════════════
# 3. DELTA STEP
#    Used by: run_jpe_forecast() step 6
# ════════════════════════════════════════════════════════════════════════════

# -----------------------------------------------------------------------------
# The Delta step of the forecast: survival from the trap to the Delta is
# applied after the JPE.stan fit, week by week and draw by draw.
#
# For one tributary and one posterior draw,
#
#   Delta JPE = fish passed so far  x  sum over weeks passed of (s_w x S_w)
#             + fish still to come  x  sum over weeks ahead  of (p_w x S_w)
#
#   s_w  share of the passage to date that fell in week w (from the catch)
#   p_w  share of the passage still to come that falls in week w (timing curve)
#   S_w  survival from the trap to the Delta for a fish leaving in week w, from
#        the survival model (data/survival/; section 2):
#        discharge, PLAD fork length, release-group effects, and the Lorenzen
#        rule below 70 mm (forecast_config$survival_small_fish)
#
# Discharge for the months ahead is dry, average or wet (the 0.16, 0.5 and
# 0.84 quantiles of each gauge's monthly maximum over past complete seasons),
# or a past season sampled per draw by its similarity to this season so far.
#
# Every tributary and week of one posterior draw uses the same survival draw,
# so the total keeps the correlation that shared survival parameters carry.
# Travel time moves when fish arrive at the Delta, never how many arrive
# (delta_arrivals()).
#
# Ported from production-2027's scripts/delta_step.R (e61ae5c), with Bill
# Pine's survival model of 2026-11-19 (Lorenzen survival below 70 mm, travel
# time). Dry / average / wet now use complete seasons only.
#
# Functions:
#   hdi_interval(x, mass)             highest-density interval of draws
#   season_table(run_year)            the season's 31 weeks
#   past_shares(), future_shares(), combine_shares()
#                                     the weekly shares s_w and p_w
#   read_survival_export(dir)         the survival model's draws and site tables
#   season_flows(), observed_flows(),
#   scenario_flows()                  monthly maximum discharge by gauge
#   analog_year_weights()             weights on past water years by similarity
#                                     of discharge to date
#   survival_by_week()                S_w and travel time by tributary, week and draw
#   delta_jpe()                       the formula above
#   delta_arrivals()                  the Delta JPE by week of arrival
#   summarise_delta(), summarise_arrivals(), survival_flags()
#
# Still missing: discharge observed so far in the month of the forecast (the
# complete month's maximum is used).
# -----------------------------------------------------------------------------

# ── Settings ────────────────────────────────────────────────────────────────
# The gauge whose monthly maximum discharge the survival model uses for each trap
gauge_series <- c(ucc = "knights landing", ubc = "knights landing", `mill creek` = "knights landing",
                  `deer creek` = "knights landing", `butte creek` = "butte creek",
                  hallwood = "feather river", lfc = "feather river")
season_months <- c(11, 12, 1:5)  # months of the season, November to May
telemetry_min_fl <- 70           # mm: the smallest tagged fish the survival model was fit to
# Discharge assumptions for the months ahead: these quantiles of each gauge's
# monthly maximum, by month, over past complete seasons
scenario_quantiles <- c(dry = 0.16, average = 0.5, wet = 0.84)

# Similar past years (analog years): settings of the similarity weights
analog_gauge_groups <- tribble(
  ~gauge            , ~site_group           ,
  "knights landing" , "knights landing"     ,
  "butte creek"     , "butte creek"         ,
  "feather river"   , "upper feather hfc"   ,
  "feather river"   , "upper feather lfc"   ,
  "feather river"   , "lower feather river"
)
analog_k <- 5             # the kernel's sd is the distance to the k-th nearest year
analog_min_cover <- 0.8   # share of weeks a year must have at every gauge
analog_first_year <- 1992 # first water year with all three weekly records

# ── Small helpers ───────────────────────────────────────────────────────────

# The narrowest interval holding `mass` of the draws x. Returns c(low, high).
hdi_interval <- function(x, mass = 0.8) {
  x <- sort(x)
  n <- length(x)
  n_inside <- max(1L, ceiling(mass * n))
  start <- which.min(x[n_inside:n] - x[seq_len(n - n_inside + 1L)])
  c(x[start], x[start + n_inside - 1L])
}

# The season's 31 weeks, Julian weeks 45 to 53 and then 1 to 22 (early
# November to late May). One row per week:
#   jweek  Julian week          sw     position in the season, 1 to 31
#   col    the week's column in a timing curve ([draw x 53], column 19 = Julian week 1)
#   date   last day of the week   month  month holding the week's midpoint
season_table <- function(run_year) {
  tibble(jweek = c(45:53, 1:22), sw = 1:31) |>
    mutate(
      col = if_else(jweek >= 45, jweek - 35L, jweek + 18L),
      year = if_else(jweek >= 36, run_year - 1L, as.integer(run_year)),
      date = pmin(as.Date(paste0(year, "-01-01")) + 7 * jweek - 1, as.Date(paste0(year, "-12-31"))),
      month = as.integer(format(date - 3, "%m"))
    ) |>
    select(-year)
}

# ── The weekly shares ───────────────────────────────────────────────────────

# s_w: the share of the passage through the forecast's data week that fell in
# each week up to it.
#   cumulative  tibble (trib, draw, jweek, cum): cumulative passage by week;
#               one draw per tributary gives point shares
#   data_week   last Julian week of trap data
# Returns (trib, draw, jweek, s_w). A tributary with no passage yet spreads its
# (empty) past term evenly, which changes nothing because that term is zero.
past_shares <- function(cumulative, data_week, season) {
  last_position <- season$sw[season$jweek == data_week]
  cumulative |>
    inner_join(select(season, jweek, sw), by = "jweek") |>
    filter(sw <= last_position) |>
    arrange(trib, draw, sw) |>
    mutate(
      in_week = cum - lag(cum, default = 0),
      to_date = cum[sw == last_position],
      .by = c(trib, draw)
    ) |>
    mutate(s_w = if_else(to_date > 0, in_week / to_date, 1 / n()), .by = c(trib, draw)) |>
    select(trib, draw, jweek, s_w)
}

# p_w: the timing curve's increments over the weeks after the data week,
# rescaled to sum to one, one curve draw per posterior draw.
#   curves       list by tributary of [draw x 53] cumulative-share matrices
#   curve_rows   list by tributary: which curve draw each posterior draw uses
# Returns (trib, draw, jweek, p_w). A curve draw that has already reached one
# leaves nothing to rescale; it spreads the remainder evenly.
future_shares <- function(curves, data_week, curve_rows, season) {
  ahead <- season[season$sw >= season$sw[season$jweek == data_week], ]
  map(names(curve_rows), function(trib) {
    share_passed <- curves[[trib]][curve_rows[[trib]], ahead$col, drop = FALSE]
    increments <- share_passed[, -1, drop = FALSE] - share_passed[, -ncol(share_passed), drop = FALSE]
    nothing_left <- rowSums(increments) <= 1e-12
    increments[nothing_left, ] <- 1
    p_w <- increments / rowSums(increments)
    tibble(trib = trib,
           draw = rep(seq_len(nrow(share_passed)), each = ncol(increments)),
           jweek = rep(ahead$jweek[-1], nrow(share_passed)),
           p_w = as.vector(t(p_w)))
  }) |>
    list_rbind()
}

# One table (draw, trib, jweek, s_w, p_w) over every week of the season, zero
# where a share does not apply. Point past shares (one draw) are repeated for
# every posterior draw.
combine_shares <- function(past, future, season) {
  draws <- sort(unique(future$draw))
  if (n_distinct(past$draw) == 1) {
    past <- past |>
      select(-draw) |>
      cross_join(tibble(draw = draws))
  } else if (!setequal(draws, unique(past$draw))) {
    stop("combine_shares(): the past shares and the posterior have different numbers of draws")
  }
  expand_grid(draw = draws, trib = unique(future$trib), jweek = season$jweek) |>
    left_join(past, by = c("draw", "trib", "jweek")) |>
    left_join(future, by = c("draw", "trib", "jweek")) |>
    mutate(s_w = coalesce(s_w, 0), p_w = coalesce(p_w, 0))
}

# ── Discharge ───────────────────────────────────────────────────────────────

# Monthly maximum discharge at the three gauge series, all seasons on record.
# Water year Y is the season from November Y-1 to May Y. SRJPEdata labels rows
# by calendar year, so November and December belong to the next water year.
monthly_max_flow <- function() {
  SRJPEdata::forecast_covariates |>
    filter(name == "monthly_max_flow", month %in% season_months) |>
    mutate(series = coalesce(site_group, stream)) |>
    filter(series %in% gauge_series) |>
    transmute(series, water_year = as.integer(year + (month >= 9)), month = as.integer(month), q = value)
}

# The same for the water years asked. Stops if any gauge, month and season
# asked is missing or not finite, so none can reach the survival model.
season_flows <- function(water_years) {
  flows <- monthly_max_flow() |>
    filter(water_year %in% water_years)
  complete <- nrow(flows) == n_distinct(water_years) * length(season_months) * n_distinct(gauge_series)
  if (!complete || any(!is.finite(flows$q))) {
    stop("season_flows(): monthly maximum discharge is missing or not finite for a gauge, month and season asked")
  }
  flows
}

# The run year's observed monthly maximum discharge, (series, month,
# q_observed), for the months SRJPEdata has. In a live season the later months
# are not there yet: only `months_before` (the months before the forecast
# month) must be there at every gauge. The forecast month itself may be
# missing, or a maximum so far.
observed_flows <- function(run_year, months_before) {
  observed <- monthly_max_flow() |>
    filter(water_year == run_year, is.finite(q)) |>
    select(series, month, q_observed = q)
  needed <- expand_grid(series = unique(unname(gauge_series)), month = as.integer(months_before))
  missing <- anti_join(needed, observed, by = c("series", "month"))
  if (nrow(missing)) {
    stop("observed_flows(): water year ", run_year, " has no monthly maximum discharge for ",
         paste(missing$series, month.abb[missing$month], collapse = ", "), "; update SRJPEdata")
  }
  observed
}

# Dry, average and wet discharge: for each gauge and month, the quantiles of
# that month's maximum over the water years before `before` that have all
# seven months (November to May) at that gauge. Returns (series, month, line, q).
scenario_flows <- function(before, quantiles = scenario_quantiles) {
  monthly_max_flow() |>
    filter(water_year < before, is.finite(q)) |>
    filter(n() == length(season_months), .by = c(series, water_year)) |>
    reframe(line = names(quantiles),
            q = quantile(q, quantiles, type = 7, names = FALSE),
            .by = c(series, month))
}

# Weights on past water years by how closely their discharge to date matches
# the run year's ("similar past years"), for the survival model to sample from.
#   as_of  date: discharge through the last complete Julian week before it is used
# Weekly mean log discharge at the three gauges from the start of the water
# year; one distance per past year (root mean square difference over gauges and
# weeks); a Gaussian kernel whose sd is the distance to the analog_k-th
# nearest year. Past years missing a monthly maximum at any gauge are left out.
# Returns (water_year, weight), weights summing to one.
analog_year_weights <- function(run_year, as_of) {
  weekly <- SRJPEdata::flow_data |>
    filter(parameter == "flow", statistic == "mean", site_group %in% analog_gauge_groups$site_group, value > 0) |>
    mutate(
      water_year = if_else(week >= 40, year + 1, year),
      wy_week = if_else(week >= 40, week - 39, week + 14) # Julian 40-53 -> 1-14, 1-39 -> 15-53
    ) |>
    inner_join(analog_gauge_groups, by = "site_group") |>
    summarise(flow = mean(value), .by = c(gauge, site_group, water_year, wy_week)) |>
    # a gauge with several site groups (the Feather River) takes the largest weekly mean
    summarise(log_flow = log(max(flow)), .by = c(gauge, water_year, wy_week))

  last_complete_week <- as.POSIXlt(as.Date(as_of))$yday %/% 7
  n_weeks <- if (last_complete_week >= 40) last_complete_week - 39 else last_complete_week + 14
  gauges <- unique(analog_gauge_groups$gauge)
  to_date <- filter(weekly, wy_week <= n_weeks)
  this_year <- filter(to_date, water_year == run_year)
  enough <- all(gauges %in% this_year$gauge) && all(count(this_year, gauge)$n >= analog_min_cover * n_weeks)
  if (!enough) stop("analog_year_weights(): water year ", run_year, " is short of weekly discharge through ", as_of)

  # only past years with every month's maximum at every gauge: season_flows()
  # needs them all (e.g. Knights Landing has none for February 1993)
  complete_years <- monthly_max_flow() |>
    filter(is.finite(q)) |>
    count(water_year) |>
    filter(n == length(season_months) * n_distinct(gauge_series)) |>
    pull(water_year)

  to_date |>
    filter(water_year %in% intersect(analog_first_year:(run_year - 1), complete_years)) |>
    inner_join(select(this_year, gauge, wy_week, now = log_flow), by = c("gauge", "wy_week")) |>
    group_by(water_year) |>
    filter(n_distinct(gauge) == length(gauges), all(table(gauge) >= analog_min_cover * n_weeks)) |>
    summarise(distance = sqrt(mean((log_flow - now)^2)), .groups = "drop") |>
    mutate(kernel_sd = max(sort(distance)[min(analog_k, n())], 1e-6),
           weight = exp(-0.5 * (distance / kernel_sd)^2),
           weight = weight / sum(weight)) |>
    select(water_year, weight)
}

# ── Survival and travel time ────────────────────────────────────────────────

# The survival model's files in `dir` (data/survival/): survival and travel-time
# parameter draws (same draw index), site tables, and the Lorenzen exponent per
# draw. The functions that use them are in section 2.
read_survival_export <- function(dir) {
  read <- \(file) read_csv(file.path(dir, file), show_col_types = FALSE)
  list(pars = read("survival_pars.csv.gz"), sites = read("survival_sites.csv"),
       tt_pars = read("travel_time_pars.csv.gz"), tt_sites = read("travel_time_sites.csv"),
       lz = read("lorenzen_pars.csv.gz"))
}

# Survival and travel time from the trap to the Delta by tributary, week of
# the season and draw.
#   export        read_survival_export()'s list
#   forecast_date the forecast date; months before its month take the run
#                 year's observed discharge (required), its own month the larger
#                 of the observed so far (if any) and the assumed discharge,
#                 later months the assumed
#   fork_length   (trib, jweek, fl_mm): the PLAD weekly median fork length
#   n_draws       number of survival draws (paired by index with posterior draws)
#   scenario      (series, month, q): one fixed discharge assumption for the
#                 months ahead (dry, average or wet); or NULL to sample a past
#                 season per draw by `year_weights` (water_year, weight)
#   small_fish    rule for survival below 70 mm: "lorenzen", "extrapolate" or "clamp"
#   tt_small_fish rule for travel time below 70 mm: "clamp" or "extrapolate"
#   re_mode       release-group effect mode for draw_re(): "month", "season",
#                 "month_site" or "none"
# Returns (sdraw, trib, jweek, S, tt, tt_sdlog, ...): tt is the median travel
# time in days, tt_sdlog the fish-to-fish sd of log travel time. Seeds are
# fixed, so every discharge assumption uses the same parameter draws and
# release-group effects.
survival_by_week <- function(export, forecast_date, tribs, season, fork_length, n_draws, run_year, seed,
                             scenario = NULL, year_weights = NULL, small_fish = "lorenzen",
                             tt_small_fish = "clamp", re_mode = "month") {
  months <- unique(season$month)
  forecast_month_position <- match(as.integer(format(as.Date(forecast_date), "%m")), months)
  if (is.na(forecast_month_position)) stop("survival_by_week(): the forecast date is outside the season's months")
  export_site <- function(trib) if_else(trib == "butte creek", "okie dam", trib) # the export's name for the Butte Creek trap
  sites <- filter(export$sites, site %in% export_site(tribs))

  set.seed(seed)
  parameter_draws <- export$pars[sample(nrow(export$pars), n_draws), ]
  tt_draws <- export$tt_pars[match(parameter_draws$draw, export$tt_pars$draw), ]
  if (is.null(scenario)) {
    # one past season per draw, sampled by the weights (inverse CDF on one uniform per draw)
    year_weights <- arrange(year_weights, water_year)
    stopifnot(abs(sum(year_weights$weight) - 1) < 1e-8)
    picked <- pmin(findInterval(runif(n_draws), cumsum(year_weights$weight)) + 1L, nrow(year_weights))
    flows <- season_flows(year_weights$water_year)
    assumed <- tibble(sdraw = seq_len(n_draws), draw = parameter_draws$draw,
                      water_year = year_weights$water_year[picked]) |>
      inner_join(flows, by = "water_year", relationship = "many-to-many")
  } else {
    assumed <- tibble(sdraw = seq_len(n_draws), draw = parameter_draws$draw, water_year = NA_integer_) |>
      cross_join(select(scenario, series, month, q))
  }
  # the run year's discharge so far: required before the forecast month, optional in it
  observed <- observed_flows(run_year, months[seq_len(forecast_month_position - 1L)])
  discharge <- assumed |>
    left_join(observed, by = c("series", "month")) |>
    mutate(month_position = match(month, months),
           cfs = case_when(month_position < forecast_month_position ~ q_observed,
                           month_position == forecast_month_position ~ pmax(q_observed, q, na.rm = TRUE),
                           TRUE ~ q)) |>
    select(sdraw, draw, water_year, series, month, cfs)

  survival <- tibble(trib = tribs, site = export_site(tribs), series = unname(gauge_series[tribs])) |>
    cross_join(select(season, jweek, month)) |>
    inner_join(fork_length, by = c("trib", "jweek")) |>
    inner_join(discharge, by = c("series", "month"), relationship = "many-to-many") |>
    inner_join(draw_re(parameter_draws, sites, months, re_mode, seed = seed + 1, tt_pars = tt_draws),
               by = c("draw", "site", "month")) |>
    predict_survival(parameter_draws, sites, lz = export$lz, small_fish = small_fish) |>
    predict_travel_time(tt_draws, filter(export$tt_sites, site %in% sites$site), small_fish = tt_small_fish)
  if (nrow(survival) != length(tribs) * nrow(season) * n_draws) {
    stop("survival_by_week(): not one row per tributary, week and draw; a fork length or discharge is missing")
  }
  survival |>
    transmute(sdraw, trib, jweek, month, S, tt, tt_sdlog, clamped, below_telemetry = fl_mm < telemetry_min_fl,
              fl_mm, cfs, cfs_used, water_year)
}

# ── The Delta JPE ───────────────────────────────────────────────────────────

# A [draw x week] matrix of one column of a long table, rows ordered by
# `draw_column` and columns by `weeks`.
as_draw_by_week <- function(table, value, draw_column, draws, weeks) {
  table <- table[order(table[[draw_column]], match(table$jweek, weeks)), ]
  if (nrow(table) != length(draws) * length(weeks)) stop(value, " is not one row per draw and week")
  matrix(table[[value]], length(draws), length(weeks), byrow = TRUE)
}

# abundance  (draw, trib, pred_Ntot, cp): posterior draws of the season total
#            and the share of the run passed
# shares     combine_shares()'s table
# survival   survival_by_week()'s table; survival draw i goes with posterior draw i
# Returns a list: `trib` (the Delta JPE by tributary and draw) and `total`
# (summed over tributaries, by draw).
delta_jpe <- function(abundance, shares, survival) {
  tribs <- unique(abundance$trib)
  draws <- sort(unique(abundance$draw))
  weeks <- unique(shares$jweek)
  map(tribs, function(trib) {
    shares_trib <- shares[shares$trib == trib, ]
    survival_matrix <- as_draw_by_week(survival[survival$trib == trib, ], "S", "sdraw", draws, weeks)
    abundance_trib <- abundance[abundance$trib == trib, ]
    abundance_trib <- abundance_trib[order(abundance_trib$draw), ]
    tibble(draw = draws, trib = trib,
           passed = abundance_trib$pred_Ntot * abundance_trib$cp,
           to_come = abundance_trib$pred_Ntot * (1 - abundance_trib$cp),
           survival_passed = rowSums(as_draw_by_week(shares_trib, "s_w", "draw", draws, weeks) * survival_matrix),
           survival_to_come = rowSums(as_draw_by_week(shares_trib, "p_w", "draw", draws, weeks) * survival_matrix)) |>
      mutate(JPE_trib = passed * survival_passed + to_come * survival_to_come)
  }) |>
    list_rbind() |>
    (\(by_trib) list(trib = by_trib, total = summarise(by_trib, JPE = sum(JPE_trib), .by = draw)))()
}

# The Delta JPE by week of arrival at the Sacramento station, by tributary and
# draw. Each trap week's term of delta_jpe()'s sum is spread over the weeks
# after it by that draw's travel time: fish leave mid-week and take
# lognormal(log(tt), tt_sdlog) days. The last arrival week holds the tail, so
# each tributary's arrivals sum to its Delta JPE. Arguments as delta_jpe().
# Returns (draw, trib, arrival_season_week, fish). arrival_season_week is the
# week of the season the fish reach the Delta, counted from 1 (Julian week 45,
# early November); it runs past week 31 (late May) as far as fish arrive.
delta_arrivals <- function(abundance, shares, survival, max_weeks = 10) {
  tribs <- unique(abundance$trib)
  draws <- sort(unique(abundance$draw))
  weeks <- unique(shares$jweek)
  W <- length(weeks)
  map(tribs, function(trib) {
    sh <- shares[shares$trib == trib, ]
    sv <- survival[survival$trib == trib, ]
    ab <- abundance[abundance$trib == trib, ]
    ab <- ab[order(ab$draw), ]
    by_week <- \(value) as_draw_by_week(sv, value, "sdraw", draws, weeks)
    contribution <- (ab$pred_Ntot * ab$cp * as_draw_by_week(sh, "s_w", "draw", draws, weeks) +
                       ab$pred_Ntot * (1 - ab$cp) * as_draw_by_week(sh, "p_w", "draw", draws, weeks)) * by_week("S")
    meanlog <- log(by_week("tt"))
    sdlog <- by_week("tt_sdlog")
    arrived_by <- \(days) plnorm(days, meanlog, sdlog) # share of fish arrived within `days` of leaving
    A <- matrix(0, length(draws), W + max_weeks)
    for (k in 0:max_weeks) {
      share <- if (k < max_weeks) arrived_by(7 * k + 3.5) - (if (k == 0) 0 else arrived_by(7 * k - 3.5))
               else 1 - arrived_by(7 * k - 3.5)
      A[, seq_len(W) + k] <- A[, seq_len(W) + k] + contribution * share
    }
    tibble(draw = rep(draws, ncol(A)), trib = trib, arrival_season_week = rep(seq_len(ncol(A)), each = length(draws)),
           fish = as.vector(A))
  }) |>
    list_rbind()
}

# Median and 80% highest-density interval of the Delta JPE, by tributary and
# for the total (fish).
summarise_delta <- function(delta) {
  bind_rows(
    delta$trib |>
      summarise(median = median(JPE_trib), lo80 = hdi_interval(JPE_trib)[1], hi80 = hdi_interval(JPE_trib)[2], .by = trib),
    delta$total |>
      summarise(trib = "total", median = median(JPE), lo80 = hdi_interval(JPE)[1], hi80 = hdi_interval(JPE)[2])
  )
}

# Julian week and last day of each arrival week. Weeks past the season's 31
# continue at 7-day steps (Julian week 23 onward).
arrival_week_label <- function(arrivals, season) {
  tibble(arrival_season_week = seq_len(max(arrivals$arrival_season_week))) |>
    mutate(beyond = pmax(arrival_season_week - nrow(season), 0),
           arrival_julian_week = if_else(beyond == 0, season$jweek[pmin(arrival_season_week, nrow(season))], 22L + beyond),
           arrival_week_end_date = season$date[pmin(arrival_season_week, nrow(season))] + 7 * beyond) |>
    select(-beyond)
}

# delta_arrivals() with a "total" tributary added: the sum over tributaries, by draw and week.
with_total_arrivals <- function(arrivals) {
  bind_rows(arrivals, summarise(arrivals, fish = sum(fish), trib = "total", .by = c(draw, arrival_season_week)))
}

# Fish arriving at the Delta each week: median and 80% interval, by
# tributary and for the total, with the week's Julian week and last day.
summarise_arrivals <- function(arrivals, season) {
  with_total_arrivals(arrivals) |>
    summarise(median = median(fish), lo80 = hdi_interval(fish)[1], hi80 = hdi_interval(fish)[2],
              .by = c(trib, arrival_season_week)) |>
    left_join(arrival_week_label(arrivals, season), by = "arrival_season_week") |>
    relocate(arrival_julian_week, arrival_week_end_date, .after = arrival_season_week)
}

# Fish arrived at the Delta by the end of each week: each draw's
# arrivals summed over weeks, then the median and 80% interval, by tributary
# and for the total. The last week's row is the Delta JPE (delta_jpe.csv).
summarise_cumulative_arrivals <- function(arrivals, season) {
  with_total_arrivals(arrivals) |>
    arrange(trib, draw, arrival_season_week) |>
    mutate(fish = cumsum(fish), .by = c(trib, draw)) |>
    summarise(median = median(fish), lo80 = hdi_interval(fish)[1], hi80 = hdi_interval(fish)[2],
              .by = c(trib, arrival_season_week)) |>
    left_join(arrival_week_label(arrivals, season), by = "arrival_season_week") |>
    relocate(arrival_julian_week, arrival_week_end_date, .after = arrival_season_week)
}

# When fish reach the Delta: the last day of the week by which a share
# (`shares_arrived`) of each draw's Delta JPE has arrived, by tributary and for
# the total. Median (a week's last day, not a midpoint between weeks) and 80%
# interval over draws; draws with no fish are left out.
summarise_arrival_timing <- function(arrivals, season, shares_arrived = c(0.1, 0.5, 0.9)) {
  week_label <- arrival_week_label(arrivals, season)
  by_draw <- with_total_arrivals(arrivals) |>
    arrange(trib, draw, arrival_season_week) |>
    mutate(share = cumsum(fish) / sum(fish), .by = c(trib, draw)) |>
    filter(is.finite(share))
  map(shares_arrived, function(p) {
    by_draw |>
      summarise(arrival_season_week = arrival_season_week[which(share >= p - 1e-9)[1]], .by = c(trib, draw)) |>
      mutate(date = week_label$arrival_week_end_date[arrival_season_week]) |>
      summarise(median = as.Date(unname(quantile(as.numeric(date), 0.5, type = 1))), lo80 = as.Date(hdi_interval(as.numeric(date))[1]),
                hi80 = as.Date(hdi_interval(as.numeric(date))[2]), .by = trib) |>
      mutate(share_arrived = p, .after = trib)
  }) |>
    list_rbind()
}

# Share of trap weeks x draws where the survival model's discharge was clamped
# to its fitted range, and where fish were below the tagged fish (70 mm), by tributary.
survival_flags <- function(survival) {
  summarise(survival, share_clamped = mean(clamped), share_below_70mm = mean(below_telemetry), .by = trib)
}

# ════════════════════════════════════════════════════════════════════════════
# 4. JPE.stan FIT
#    Used by: run_jpe_forecast() step 5
# ════════════════════════════════════════════════════════════════════════════

# -----------------------------------------------------------------------------
# Fits the integrated JPE model, scripts/forecast/stan/JPE.stan, with cmdstanr, and returns
# what every run saves: the posterior draws, a summary table and the sampler
# diagnostics (decided 2026-11-13).
#
# JPE.stan is given, for each tributary, the abundance to date on the log
# scale with its standard deviation, the stock-recruit prior on the season
# total and the timing prior on the share of the run passed.
#
# A tributary with no abundance to date (no catch yet, or no usable timing
# prior) is not sent to Stan: JPE.stan has an observation for every
# tributary it is given. Its forecast is its priors alone, drawn here directly
# (prior_only_draws()), as the hindcast did for a tributary with no trap data.
#
#   compile_jpe()              compile the model
#   fit_jpe(...)               one fit; returns list(draws, summary, diagnostics)
#   prior_only_draws(...)         draws of the priors for tributaries with no observation
#   summarise_jpe_draws(draws)    median, 80% interval, R-hat, effective sample size
#   label_cells(summary, ...)     adds the tributary and forecast date to a summary
# -----------------------------------------------------------------------------

# Parameters kept from each fit: the log season total and the logit share of
# the run passed, one of each per tributary
kept_parameters <- c("pred_lgNtot", "lt_cp")
# times a fit is tried before the run stops (see fit_jpe())
max_fit_attempts <- 3

# The compiled model is kept in the session's temporary folder, so no binary
# is written into scripts/.
compile_jpe <- function() {
  cmdstanr::cmdstan_model(here::here("scripts", "forecast", "stan", "JPE.stan"), dir = tempdir())
}

# Median, 80% highest-density interval, R-hat, and bulk and tail effective
# sample size, one row per parameter and tributary.
summarise_jpe_draws <- function(draws) {
  interval_low <- function(x) hdi_interval(x, 0.8)[1]   # hdi_interval() is in section 3, the Delta step
  interval_high <- function(x) hdi_interval(x, 0.8)[2]
  posterior::summarise_draws(draws, median, lo80 = interval_low, hi80 = interval_high,
                             posterior::rhat, posterior::ess_bulk, posterior::ess_tail)
}

# The number of chains of a fit that ran to the end and can be read.
chains_finished <- function(fit) {
  tryCatch(length(fit$diagnostic_summary(quiet = TRUE)$num_divergent), error = function(e) 0L)
}

# Fit the model to one data list.
#   stan_data  the data block of JPE.stan, as a list (tributaries with an
#              abundance to date only)
#   model      the compiled model from compile_jpe() (compiled once per run)
# Returns a list:
#   draws        posterior draws of the kept parameters (a posterior draws_df)
#   diagnostics  divergences, tree-depth hits and E-BFMI by chain
#   fit_diagnostics  one row: worst R-hat and ESS over every parameter, the
#                sampler checks, pass and flag_reasons
#   fit          the cmdstanr fit (run_jpe_forecast() uploads it to Google Drive)
fit_jpe <- function(stan_data, model, seed, chains = 4, iter_warmup = 1000,
                       iter_sampling = 2000, adapt_delta = 0.95) {
  # A chain's process can end early for reasons outside the model (seen once on
  # a busy Windows machine). The same call is then made again with the same
  # seed, so a successful fit is the same whether or not a retry was needed.
  for (attempt in seq_len(max_fit_attempts)) {
    fit <- model$sample(data = stan_data, chains = chains, parallel_chains = chains,
                        iter_warmup = iter_warmup, iter_sampling = iter_sampling, seed = seed,
                        adapt_delta = adapt_delta, refresh = 0, show_messages = FALSE,
                        # cmdstanr names its files with R's random numbers, so after a
                        # set.seed() two fits in one minute would share (and delete) files
                        output_basename = basename(tempfile("JPE-")))
    if (chains_finished(fit) == chains) break
    if (attempt == max_fit_attempts) stop("fit_jpe(): a chain did not finish in ", max_fit_attempts, " attempts")
    message("fit_jpe(): a chain did not finish; fitting again (attempt ", attempt + 1, ")")
  }
  list(
    draws = fit$draws(variables = kept_parameters, format = "draws_df"),
    diagnostics = bind_cols(chain = seq_len(chains), as_tibble(fit$diagnostic_summary(quiet = TRUE))),
    fit_diagnostics = SRJPEmodel::compute_diagnostics(fit, "stan")$fit,
    fit = fit
  )
}

# Draws of the priors for tributaries with no abundance to date: the log
# season total from the stock-recruit prior and the logit share passed from
# the timing prior, independent normals, as JPE.stan states them.
#   rows      positions of those tributaries among all tributaries of the run
#   n_draws   number of draws (the same as the Stan fit's, so they bind by row)
# Returns a tibble with one column per parameter and tributary, named as Stan
# names them ("pred_lgNtot[3,1]").
prior_only_draws <- function(rows, sr_mu, sr_sd, cp_mu, cp_sd, n_draws, seed) {
  set.seed(seed)
  columns <- list()
  for (row in rows) {
    columns[[sprintf("pred_lgNtot[%d,1]", row)]] <- rnorm(n_draws, sr_mu[row], sr_sd[row])
    columns[[sprintf("lt_cp[%d,1]", row)]] <- rnorm(n_draws, cp_mu[row], cp_sd[row])
  }
  as_tibble(columns)
}

# Replace Stan's names such as "pred_lgNtot[3,1]" with the parameter, the
# tributary (first index) and the forecast date (second index).
label_cells <- function(summary, tribs, dates) {
  index <- str_match(summary$variable, "\\[(\\d+),(\\d+)\\]")
  summary |>
    mutate(parameter = str_remove(variable, "\\[.*"),
           trib = tribs[as.integer(index[, 2])],
           forecast_date = dates[as.integer(index[, 3])],
           .before = 1) |>
    select(-variable)
}

# ════════════════════════════════════════════════════════════════════════════
# 5. THE FORECAST RUN: run_jpe_forecast()
#    Used by: forecast/run_forecast.R
# ════════════════════════════════════════════════════════════════════════════

# Abundance to date from the season's pCap + abundance fit (BT-SPAS-X x PLAD,
# btspasx_to_date()), by trap: the btspasx version, on every forecast date.
# Traps with no fit in fit_dir are left out (forecast from their priors alone
# in that version).
# Writes btspasx_weeks.csv (the fit's weeks, marked at the upper bound) and
# returns list(cells, cumulative).
inseason_fit_to_date <- function(fit_dir, tribs, run_year, data_week, catch_data, share_draws, weekly_catch, results_dir, seed) {
  bound_efficiency <- btspasx_upper_bound_efficiency(tribs, run_year, data_week, catch_data,
                                                     SRJPEdata::weekly_juvenile_abundance_efficiency_data)
  from_fit <- map(set_names(tribs), function(trib) {
    btspasx_to_date(trib, run_year, fit_dir, share_draws[[trib]], weekly_catch[[trib]], data_week, bound_efficiency[[trib]], seed)
  }) |>
    compact()
  if (!length(from_fit)) {
    stop("run_jpe_forecast(): no pCap + abundance fit of run year ", run_year, " in ", fit_dir,
         ". Run step 1 of scripts/forecast/run_forecast.R first, or set inseason_fit_dir in the config.")
  }
  write_csv(list_rbind(map(from_fit, "weeks")), file.path(results_dir, "btspasx_weeks.csv"))
  list(cells = list_rbind(map(from_fit, "cell")),
       cumulative = imap(from_fit, \(fit, trib) mutate(fit$cumulative, trib = trib, draw = 1L)) |> list_rbind())
}

# The row of the schedule for a forecast date (matched on month and day).
schedule_entry <- function(schedule, forecast_date) {
  entry <- filter(schedule, month_day == format(as.Date(forecast_date), "%m-%d"))
  if (nrow(entry) != 1) {
    stop("run_jpe_forecast(): ", forecast_date, " is not a forecast date of the schedule (",
         paste(schedule$month_day, collapse = ", "), ")")
  }
  entry
}

# The last data SRJPEdata holds, for the run's metadata: how far the data went
# when the forecast ran (the forecast itself uses catch only through the
# schedule's data week). Returns a list of three tables:
#   rst_catch         per tributary: the last catch date in SRJPEdata::rst_catch
#                     (daily, any run year), and the run year's last week with
#                     catch in weekly_juvenile_abundance_catch_data and the date
#                     that week ends
#   discharge_monthly per gauge series: the last month with a monthly maximum
#                     (forecast_covariates; used by the dry, average and wet
#                     lines and the observed months). The last month may be a
#                     maximum so far: SRJPEdata does not say through which day.
#   discharge_weekly  per gauge and site group: the last week with a weekly mean
#                     (flow_data; used by "similar past years") and the date it ends
data_through <- function(run_year, tribs) {
  daily <- SRJPEdata::rst_catch |>
    filter(site %in% trap_site[tribs]) |>
    summarise(last_catch_date = max(as.Date(date), na.rm = TRUE), .by = site)
  weekly <- SRJPEdata::weekly_juvenile_abundance_catch_data |>
    filter(site %in% trap_site[tribs], run_year == !!run_year, !is.na(count)) |>
    mutate(week_end = julian_week_end_date(week, !!run_year)) |>
    slice_max(week_end, n = 1, with_ties = FALSE, by = site) |>
    select(site, run_year_last_week = week, run_year_last_week_ends = week_end)
  rst_catch <- tibble(trib = tribs, site = unname(trap_site[tribs])) |>
    left_join(daily, by = "site") |>
    left_join(weekly, by = "site")

  discharge_monthly <- monthly_max_flow() |>
    filter(is.finite(q)) |>
    mutate(year = if_else(month >= 9L, water_year - 1L, water_year)) |>
    slice_max(year * 100L + month, n = 1, with_ties = FALSE, by = series) |>
    transmute(series, last_month = sprintf("%d-%02d", year, month))

  discharge_weekly <- SRJPEdata::flow_data |>
    filter(parameter == "flow", statistic == "mean", site_group %in% analog_gauge_groups$site_group, value > 0) |>
    slice_max(year * 100 + week, n = 1, with_ties = FALSE, by = site_group) |>
    mutate(week_ends = pmin(as.Date(paste0(year, "-01-01")) + 7 * week - 1, as.Date(paste0(year, "-12-31")))) |>
    inner_join(analog_gauge_groups, by = "site_group") |>
    transmute(gauge, site_group, last_week = as.integer(week), year = as.integer(year), week_ends)

  list(rst_catch = rst_catch, discharge_monthly = discharge_monthly, discharge_weekly = discharge_weekly)
}

# Stops if a config setting names a scenario that does not exist, or none.
check_scenarios <- function(chosen, allowed, setting) {
  if (!length(chosen)) stop("run_jpe_forecast(): forecast_config$", setting, " is empty")
  unknown <- setdiff(chosen, allowed)
  if (length(unknown)) {
    stop("run_jpe_forecast(): forecast_config$", setting, " has ", paste0('"', unknown, '"', collapse = ", "),
         "; choose from ", paste0('"', allowed, '"', collapse = ", "))
  }
}

#' Make the forecast of one forecast date
#'
#' @param forecast_config A forecast configuration (config/forecast_config.R).
#' @param results_dir Folder to write the run's outputs to.
#' @param drive_dir The forecast date's jpe/ folder on the model output Google
#'   Drive, e.g. gd_path("jan", "jpe") (scripts/gdrive_functions.R, sourced
#'   first). The fits go to <drive_dir>/<capture probability scenario>/ and
#'   the run's metadata to drive_dir, named by the forecast date. NULL (e.g. a
#'   hindcast or test) uploads nothing.
#' @return Invisibly, a list with the tables written.
run_jpe_forecast <- function(forecast_config, results_dir, drive_dir = NULL) {
  run_year <- as.integer(forecast_config$run_year)
  forecast_date <- as.Date(forecast_config$forecast_issue_date)
  tributaries <- forecast_config$tributaries
  tribs <- tributaries$trib
  cp_scenarios <- forecast_config$capture_probability_scenarios %||% c("low", "medium", "high", "btspasx")
  check_scenarios(cp_scenarios, c("low", "medium", "high", "btspasx"), "capture_probability_scenarios")
  check_scenarios(forecast_config$discharge_lines, c(names(scenario_quantiles), "similar past years"), "discharge_lines")
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

  # ── 1. The schedule ───────────────────────────────────────────────────────
  entry <- schedule_entry(forecast_config$schedule, forecast_date)
  data_week <- entry$data_week
  date_label <- format(forecast_date, "%b %d")
  message("Forecast of ", forecast_date, " for run year ", run_year, ": trap data through Julian week ", data_week,
          " (ends ", julian_week_end_date(data_week, run_year), ")")

  # ── 2. The stock-recruit prior ────────────────────────────────────────────
  spawners <- latest_spawner_counts(tributaries, brood_year = run_year - 1L, max_lag = forecast_config$spawner_max_lag,
                                    known_through = forecast_config$spawners_known_through)
  sr_prior <- stock_recruit_prior(forecast_config$stock_recruit_dir, spawners, seed = forecast_config$seed)

  # ── 3. The timing prior ───────────────────────────────────────────────────
  timing <- read_timing_curves(forecast_config$timing_file %||% here("data", "inseason", paste0("timing_", run_year, ".csv.gz")), tribs)
  cp_prior <- map(tribs, \(trib) timing_prior(timing$curves[[trib]], data_week)) |>
    list_rbind() |>
    mutate(trib = tribs, .before = 1)

  # ── 4. The abundance to date ──────────────────────────────────────────────
  catch_data <- SRJPEdata::weekly_juvenile_abundance_catch_data |>
    filter(site %in% trap_site[tribs])
  # efficiency trials of earlier run years only: the capture probability
  # scenarios never use the season's own trials (those enter through the
  # season's BT-SPAS-X fit, the btspasx version)
  trials <- SRJPEdata::weekly_juvenile_abundance_efficiency_data |>
    filter(number_released > 0, site %in% trap_site[tribs], run_year < !!run_year)
  weekly_catch <- map(set_names(tribs), \(trib) weekly_standard_catch(trap_site[[trib]], run_year, catch_data, through_week = data_week))
  share_draws <- map(set_names(tribs), \(trib) plad_share_draws(trib, run_year, forecast_config$plad_share_dir, seed = forecast_config$seed))
  catch_cells <- map(tribs, \(trib) catch_to_date(weekly_catch[[trib]], share_draws[[trib]], data_week)) |>
    list_rbind() |>
    mutate(trib = tribs, .before = 1)
  cells <- catch_cells |>
    left_join(cp_prior, by = "trib") |>
    left_join(sr_prior, by = "trib")

  # Versions 1-3: the catch divided by the trap's efficiency on the
  # BT-SPAS-X scale: low, medium (mean) and high
  ratio_history <- past_ratio_history(forecast_config$past_btspasx_dir, catch_data, trials, tribs, before_year = run_year)
  ratio <- past_ratio_by_week(ratio_history) |>
    filter(jweek == data_week)
  levels <- efficiency_levels(trials, forecast_config$efficiency_low_quantile, forecast_config$efficiency_high_quantile)
  cells <- cells |>
    left_join(levels, by = "trib") |>
    left_join(ratio, by = "trib")
  abundance_to_date <- abundance_to_date_levels(cells)
  # Version 4, btspasx: the season's pCap + abundance fit to date x PLAD
  # share, by trap (step 1 of scripts/forecast/run_forecast.R). It is purely
  # from the fit: a trap with no fit is forecast from its priors alone in
  # this version (decided 2026-11-30).
  fit_dir <- forecast_config$inseason_fit_dir %||% here("data", "btspasx", paste0("abundance_run_", forecast_date))
  from_fit <- inseason_fit_to_date(fit_dir, tribs, run_year, data_week, catch_data, share_draws, weekly_catch, results_dir,
                                   seed = forecast_config$seed)
  cells <- cells |>
    left_join(from_fit$cells, by = "trib") |>
    mutate(has_btspasx_fit = is.finite(btspasx_mu))
  no_fit <- cells$trib[!cells$has_btspasx_fit]
  if (length(no_fit)) message("No BT-SPAS-X fit; forecast from priors alone in the btspasx version: ", paste(no_fit, collapse = ", "))
  abundance_to_date$btspasx <- list(mu = cells$btspasx_mu, sd = cells$btspasx_sd)
  # fit only the capture probability scenarios the config names (all four
  # are still computed and written to model_inputs.csv)
  abundance_to_date <- abundance_to_date[cp_scenarios]
  # weekly cumulative passage to date by version, where it differs from the catch's (step 6)
  cumulative_by_version <- list(btspasx = from_fit$cumulative)
  # A trap is "observed" in a version if it has an abundance to date in that
  # version and a usable timing prior: catch for low, medium and high, a
  # BT-SPAS-X fit for btspasx. The others are forecast from their priors alone.
  cells <- mutate(cells, observed = has_catch & cp_usable, btspasx_observed = has_btspasx_fit & cp_usable)
  observed_by_version <- map(set_names(names(abundance_to_date)),
                             \(version) if (version == "btspasx") cells$btspasx_observed else cells$observed)
  write_csv(cells, file.path(results_dir, "model_inputs.csv"))

  # ── 5. Fit the model, once per version ────────────────────────────────────
  n_posterior_draws <- forecast_config$chains * forecast_config$iter_sampling
  # Drive folders: one per capture probability scenario (made if missing;
  # checked before fitting)
  if (!is.null(drive_dir)) {
    gd_ensure_folder(drive_dir)
    walk(names(abundance_to_date), \(version) gd_ensure_folder(file.path(drive_dir, version)))
  }
  drive_name <- \(component, scenario) gd_file_name(forecast_date, "jpe", component, run_year = run_year, scenario = scenario)
  model <- compile_jpe()
  fits <- map(set_names(names(abundance_to_date)), function(version) {
    observed_rows <- which(observed_by_version[[version]])
    prior_only_rows <- which(!observed_by_version[[version]])
    # JPE.stan is given the observed tributaries only, one forecast date
    stan_data <- list(
      Ntribs = length(observed_rows), Nfor = 1L,
      obs_Nx_mu = matrix(abundance_to_date[[version]]$mu[observed_rows], ncol = 1),
      obs_Nx_sd = matrix(abundance_to_date[[version]]$sd[observed_rows], ncol = 1),
      srNtot_mu = as.array(cells$srNtot_mu[observed_rows]), srNtot_sd = as.array(cells$srNtot_sd[observed_rows]),
      cp_mu = matrix(cells$cp_mu[observed_rows], ncol = 1), cp_sd = matrix(cells$cp_sd[observed_rows], ncol = 1))
    fit <- fit_jpe(stan_data, model, seed = forecast_config$seed, chains = forecast_config$chains,
                      iter_warmup = forecast_config$iter_warmup, iter_sampling = forecast_config$iter_sampling)
    # Stan numbers the tributaries it was given 1, 2, ...; rename to their
    # position among all tributaries of the run
    draws <- fit$draws
    for (parameter in kept_parameters) {
      old_names <- sprintf("%s[%d,1]", parameter, seq_along(observed_rows))
      new_names <- sprintf("%s[%d,1]", parameter, observed_rows)
      names(draws)[match(old_names, names(draws))] <- new_names
    }
    # tributaries with no abundance to date: draws of their priors
    if (length(prior_only_rows)) {
      draws <- bind_cols(draws, prior_only_draws(prior_only_rows, cells$srNtot_mu, cells$srNtot_sd,
                                                 cells$cp_mu, cells$cp_sd, n_posterior_draws,
                                                 seed = forecast_config$seed))
    }
    draws <- posterior::as_draws_df(draws)
    write_csv(as_tibble(draws), file.path(results_dir, paste0("draws_", version, ".csv.gz")))
    cmdstanr::write_stan_json(stan_data, file.path(results_dir, paste0("stan_data_", version, ".json")))
    # Drive: the JPE.stan fit, the data it was given, and the draws above
    # (with the prior-only tributaries)
    if (!is.null(drive_dir)) {
      gd_upload(list(fit = gd_load_cmdstan(fit$fit), stan_data = stan_data, draws = draws),
                file.path(drive_dir, version, drive_name("fit", version)))
    }
    list(draws = draws, summary = summarise_jpe_draws(draws), diagnostics = fit$diagnostics,
         fit_diagnostics = fit$fit_diagnostics)
  })
  summary <- imap(fits, \(fit, version) mutate(label_cells(fit$summary, tribs, date_label), capture_probability_scenario = version,
                                               observed = observed_by_version[[version]][match(trib, tribs)], .before = 1)) |>
    list_rbind() |>
    relocate(observed, .after = last_col())
  diagnostics <- imap(fits, \(fit, version) mutate(fit$diagnostics, capture_probability_scenario = version, .before = 1)) |>
    list_rbind()
  write_csv(summary, file.path(results_dir, "summary.csv"))
  write_csv(diagnostics, file.path(results_dir, "diagnostics.csv"))
  # one row per scenario: pass and flag_reasons. A flagged fit does not stop the run
  fit_diagnostics <- map(fits, "fit_diagnostics") |>
    list_rbind(names_to = "capture_probability_scenario")
  write_csv(fit_diagnostics, file.path(results_dir, "fit_diagnostics.csv"))

  # season total at the trap, spring-run juveniles
  trap_forecasts <- summary |>
    filter(parameter == "pred_lgNtot") |>
    transmute(capture_probability_scenario, trib, forecast_date, median = exp(median), lo80 = exp(lo80), hi80 = exp(hi80),
              has_catch = cells$has_catch[match(trib, cells$trib)], observed)
  # the btspasx version carries whether the trap had a fit and the share of its abundance to date in marked weeks
  trap_forecasts <- trap_forecasts |>
    left_join(select(cells, trib, has_btspasx_fit, marked_weeks, marked_share), by = "trib") |>
    mutate(across(c(has_btspasx_fit, marked_weeks, marked_share), \(x) replace(x, capture_probability_scenario != "btspasx", NA)))
  write_csv(trap_forecasts, file.path(results_dir, "trap_forecasts.csv"))

  # ── 6. The Delta step ─────────────────────────────────────────────────────
  delta_tribs <- forecast_config$delta_tributaries %||% tribs
  n_draws <- forecast_config$n_delta_draws
  season <- season_table(run_year)
  discharge_as_of <- as.Date(forecast_config$discharge_as_of %||% forecast_date)
  cumulative <- map(delta_tribs, \(trib) mutate(cumulative_spring_catch(weekly_catch[[trib]], share_draws[[trib]]),
                                                trib = trib, draw = 1L)) |>
    list_rbind()
  set.seed(forecast_config$seed) # which timing-curve draw goes with each posterior draw
  curve_rows <- map(set_names(delta_tribs), \(trib) sample(nrow(timing$curves[[trib]]), n_draws))
  shares_ahead <- future_shares(timing$curves, data_week, curve_rows, season)
  shares <- combine_shares(past_shares(cumulative, data_week, season), shares_ahead, season)
  # The BT-SPAS-X number's weeks to date are BT-SPAS-X's own, where a trap has a fit
  shares_by_version <- map(cumulative_by_version, function(from_fit) {
    with_fit <- bind_rows(from_fit, filter(cumulative, !trib %in% from_fit$trib)) |>
      filter(trib %in% delta_tribs)
    combine_shares(past_shares(with_fit, data_week, season), shares_ahead, season)
  })
  survival_export <- read_survival_export(forecast_config$survival_export_dir)
  fork_length <- .read_plad_fork_length(forecast_config$fork_length_dir, delta_tribs) |>
    transmute(trib = site, jweek = week, fl_mm = plad_0.5)
  scenarios <- scenario_flows(before = run_year)
  survival <- map(set_names(forecast_config$discharge_lines), function(line) {
    if (line == "similar past years") {
      survival_by_week(survival_export, discharge_as_of, delta_tribs, season, fork_length, n_draws, run_year, seed = forecast_config$seed,
                       year_weights = analog_year_weights(run_year, discharge_as_of),
                       small_fish = forecast_config$survival_small_fish,
                       tt_small_fish = forecast_config$travel_time_small_fish,
                       re_mode = forecast_config$release_group_effect)
    } else {
      survival_by_week(survival_export, discharge_as_of, delta_tribs, season, fork_length, n_draws, run_year, seed = forecast_config$seed,
                       scenario = filter(scenarios, line == !!line), small_fish = forecast_config$survival_small_fish,
                       tt_small_fish = forecast_config$travel_time_small_fish,
                       re_mode = forecast_config$release_group_effect)
    }
  })
  # n_draws posterior draws of each tributary's season total and share passed,
  # evenly spaced over all draws (every fourth of 4 x 2000), so every chain is used:
  # the draws are stacked chain by chain, and the first n_draws would be chain 1 only
  abundance_by_version <- map(fits, function(fit) {
    n_total <- nrow(fit$draws)
    if (n_draws > n_total) stop("run_jpe_forecast(): n_delta_draws (", n_draws, ") is more than the fit's ", n_total, " draws")
    rows <- seq(1L, by = n_total %/% n_draws, length.out = n_draws)
    map(delta_tribs, function(trib) {
      i <- match(trib, tribs)
      tibble(trib = trib, draw = seq_len(n_draws),
             pred_Ntot = exp(fit$draws[[sprintf("pred_lgNtot[%d,1]", i)]][rows]),
             cp = plogis(fit$draws[[sprintf("lt_cp[%d,1]", i)]][rows]))
    }) |>
      list_rbind()
  })
  delta_by_version <- imap(abundance_by_version, function(abundance, version) {
    map(set_names(forecast_config$discharge_lines), \(line) delta_jpe(abundance, shares_by_version[[version]] %||% shares, survival[[line]]))
  })
  # the Delta JPE by week of arrival, from the survival model's travel time:
  # weekly, cumulative, and the dates by which 10%, 50% and 90% have arrived
  arrival_summaries <- imap(abundance_by_version, function(abundance, version) {
    imap(survival, function(survival_line, line) {
      arrivals <- delta_arrivals(abundance, shares_by_version[[version]] %||% shares, survival_line)
      label <- \(x) mutate(x, capture_probability_scenario = version, discharge_scenario = line,
                           forecast_date = date_label, .before = 1)
      list(weekly = label(summarise_arrivals(arrivals, season)),
           cumulative = label(summarise_cumulative_arrivals(arrivals, season)),
           timing = label(summarise_arrival_timing(arrivals, season)))
    })
  }) |>
    list_flatten()
  arrival_summary <- list_rbind(map(arrival_summaries, "weekly"))
  arrival_cumulative <- list_rbind(map(arrival_summaries, "cumulative"))
  arrival_timing <- list_rbind(map(arrival_summaries, "timing"))
  write_csv(arrival_summary, file.path(results_dir, "delta_arrivals.csv"))
  write_csv(arrival_cumulative, file.path(results_dir, "delta_arrivals_cumulative.csv"))
  write_csv(arrival_timing, file.path(results_dir, "delta_arrival_timing.csv"))
  # how often the survival model was outside its data: discharge clamped, fish under 70 mm
  survival_flag_table <- imap(survival, \(survival_line, line) mutate(survival_flags(survival_line), discharge_scenario = line, .before = 1)) |>
    list_rbind()
  write_csv(survival_flag_table, file.path(results_dir, "survival_flags.csv"))
  delta_summary <- imap(delta_by_version, function(by_line, version) {
    imap(by_line, \(delta, line) mutate(summarise_delta(delta), capture_probability_scenario = version,
                                        discharge_scenario = line, forecast_date = date_label, .before = 1)) |>
      list_rbind()
  }) |>
    list_rbind()
  delta_draws <- imap(delta_by_version, function(by_line, version) {
    imap(by_line, \(delta, line) mutate(delta$total, capture_probability_scenario = version, discharge_scenario = line, .before = 1)) |>
      list_rbind()
  }) |>
    list_rbind()
  write_csv(delta_summary, file.path(results_dir, "delta_jpe.csv"))
  write_csv(delta_draws, file.path(results_dir, "delta_draws.csv.gz"))
  # Drive: each scenario pair's Delta JPE draws, by tributary and total (delta_jpe())
  if (!is.null(drive_dir)) {
    iwalk(delta_by_version, function(by_line, version) {
      iwalk(by_line, \(delta, line) gd_upload(delta, file.path(drive_dir, version, drive_name("delta", c(version, line)))))
    })
  }
  # one row per capture probability scenario x discharge scenario: the Delta JPE summed over tributaries and
  # the date by which half of it has reached the Delta
  delta_headline <- delta_summary |>
    filter(trib == "total") |>
    select(capture_probability_scenario, discharge_scenario, forecast_date, jpe_median = median, jpe_lo80 = lo80, jpe_hi80 = hi80) |>
    left_join(arrival_timing |>
                filter(trib == "total", share_arrived == 0.5) |>
                select(capture_probability_scenario, discharge_scenario, half_arrived_median = median, half_arrived_lo80 = lo80, half_arrived_hi80 = hi80),
              by = c("capture_probability_scenario", "discharge_scenario"))
  write_csv(delta_headline, file.path(results_dir, "delta_headline.csv"))

  # ── 7. A record of what produced the run ──────────────────────────────────
  run_metadata <- list(
    run_year = run_year, forecast_date = forecast_date, data_week = data_week,
    versions = names(abundance_to_date), discharge_lines = forecast_config$discharge_lines,
    inseason_fit_dir = repo_path(fit_dir), # paths are relative to the repository
    tributaries = tribs, delta_tributaries = delta_tribs,
    prior_only_tributaries = map(observed_by_version, \(observed) tribs[!observed]),
    spawners = spawners, timing_source = repo_path(timing$source), discharge_as_of = discharge_as_of,
    plad_share_dir = repo_path(forecast_config$plad_share_dir), past_btspasx_dir = repo_path(forecast_config$past_btspasx_dir),
    stock_recruit_dir = repo_path(forecast_config$stock_recruit_dir), survival_export_dir = repo_path(forecast_config$survival_export_dir),
    survival_small_fish = forecast_config$survival_small_fish,
    travel_time_small_fish = forecast_config$travel_time_small_fish,
    release_group_effect = forecast_config$release_group_effect, discharge_scenarios = scenarios,
    data_through = data_through(run_year, tribs),
    seed = forecast_config$seed, chains = forecast_config$chains, iter_warmup = forecast_config$iter_warmup, iter_sampling = forecast_config$iter_sampling,
    fit_diagnostics = select(fit_diagnostics, capture_probability_scenario, pass, flag_reasons),
    run_at = Sys.time(), r_version = as.character(getRversion()),
    package_versions = map(c(cmdstanr = "cmdstanr", SRJPEdata = "SRJPEdata", SRJPEmodel = "SRJPEmodel"), \(p) as.character(utils::packageVersion(p))),
    cmdstan_version = cmdstanr::cmdstan_version(),
    runsrjpe_git_commit = tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) NA_character_),
    jpe_version = forecast_config$jpe_version, drive_dir = drive_dir %||% NA_character_)
  jsonlite::write_json(run_metadata, file.path(results_dir, "run_metadata.json"), auto_unbox = TRUE, pretty = TRUE,
                       digits = NA, POSIXt = "ISO8601", Date = "ISO8601", null = "null", na = "null")
  message("Wrote ", results_dir)
  if (!is.null(drive_dir)) {
    gd_upload(run_metadata, file.path(drive_dir, drive_name("metadata", NULL)))
    message("Uploaded the fits to ", drive_dir)
    gd_report_failures()
  }
  invisible(list(cells = cells, summary = summary, diagnostics = diagnostics, fit_diagnostics = fit_diagnostics,
                 trap_forecasts = trap_forecasts, delta = delta_summary, headline = delta_headline,
                 arrivals = arrival_summary, arrivals_cumulative = arrival_cumulative, arrival_timing = arrival_timing))
}
