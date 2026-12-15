# checkpoint_functions.R
# -----------------------------------------------------------------------------
# The in-season timing model ("checkpoint"): for each tributary and each issue
# week, the share of the run passed by that week in past complete seasons, one
# normal across years on the logit (stan/model_checkpoint_uni_wy.stan). It
# uses nothing from the season being forecast. Its draws are JPE.stan's timing
# prior and the Delta step's weekly shares.
#
# Ported from SRJPE/in-season (main, 4c48404; the code that made the 2027
# hand-off, 3ec41bc): scripts/03_inseason/jpe_handoff.R (timing step),
# scripts/01_data_prep/paired_draws.R and prop_checkpoint_moment.R. Same
# censoring, retries and convergence gate; the seeds are the config's. Not ported: fit caching,
# discharge scenarios, pace updates, shadow fits, and the Tisdale and Knights
# Landing curves, which V1 does not use.
#
# Weeks: model week k is Julian week julian_weeks[k] (scripts/shared_functions.R);
# the season is model weeks 10-40 (Julian 45-53, 1-22). Issue weeks are 10-39.
#
# Functions:
#   season_inputs()     each past season's logit share passed by each issue week
#   fit_issue_week()    one issue week's fit (cmdstanr), with retries
#   timing_curves()     a tributary's [draw x 53] cumulative-share curves
# check_timing_curve(), the contract the forecast reads, is in scripts/shared_functions.R.
# -----------------------------------------------------------------------------

library(dplyr)
library(purrr)
library(readr)

# ── Settings ────────────────────────────────────────────────────────────────
# runSRJPE tributary -> the trap(s) whose BT-SPAS-X fits and PLAD folder it
# uses. The Feather River (lfc) is one of three riffles in any year.
checkpoint_traps <- list(ucc = "ucc", ubc = "ubc", `mill creek` = "mill creek", `deer creek` = "deer creek",
                         `butte creek` = "okie dam", hallwood = "hallwood",
                         lfc = c("eye riffle", "steep riffle", "gateway riffle"))
all_spring_run <- "ucc"                       # no PLAD file: every fish is spring run
excluded_seasons <- c("mill creek 2025" = "median total 0.5 fish, its shares are noise (decided 2026-11-06)")
issue_weeks <- 10:39                          # model weeks; 40 closes the window
pairing_seed <- forecast_config$seed          # BT-SPAS-X x PLAD draw pairing; source the config first
share_eps <- 1e-4                             # shares clamped to [eps, 1 - eps] before the logit
share_sd_floor <- 0.05                        # floor on a season's logit sd
min_years <- 3                                # seasons a week needs
timing_gate <- list(max_rhat = 1.01, divergences = 0)   # a fit that misses it is retried
sampler <- list(chains = 4L, iter_warmup = 1000L, iter_sampling = 1000L,
                adapt_delta = 0.95, max_treedepth = 10L, seed = forecast_config$seed)

# ── Season inputs: paired BT-SPAS-X x PLAD draws ────────────────────────────

# A trap-year's BT-SPAS-X weekly abundance draws file, from the run's
# fit_index.csv (the Butte Creek trap may be under either name); NA if none
fit_file <- function(fit_dir, trap, year) {
  index <- read_btspasx_index(fit_dir)
  row <- index[index$btspas_site %in% c(trap, if (trap == "okie dam") "butte creek") & index$run_year == year, ]
  if (!nrow(row)) return(NA_character_)
  f <- file.path(fit_dir, row$file[1])
  if (file.exists(f)) f else NA_character_
}

# PLAD spring-run share draws [weeks x draws] for a trap-year: the year's own
# file if it holds the weeks, else every year's file that does, pooled
# (col_year names each column's year)
plad_share <- function(trap, year, weeks, plad_dir) {
  rows <- function(y) {
    file <- plad_share_file(plad_dir, trap, y)
    if (!file.exists(file)) return(NULL)
    d <- read_plad_share(file)                  # weeks x draws
    r <- match(weeks, as.integer(rownames(d)))
    if (anyNA(r)) return(NULL)
    unname(d[r, , drop = FALSE])
  }
  own <- rows(year)
  if (!is.null(own)) return(list(p = own, col_year = NULL, years = as.integer(year)))
  years <- setdiff(plad_share_years(plad_dir, trap), year)
  ps <- map(years, rows)
  ok <- !map_lgl(ps, is.null)
  if (!any(ok)) return(NULL)
  list(p = do.call(cbind, ps[ok]), col_year = rep(years[ok], map_int(ps[ok], ncol)), years = years[ok])
}

# n columns from the equal-weight mixture over years: a year, then one of its draws
pool_columns <- function(col_year, n) {
  by_year <- split(seq_along(col_year), col_year)
  picked <- sample(length(by_year), n, replace = TRUE)
  map_int(picked, \(j) by_year[[j]][sample.int(length(by_year[[j]]), 1)])
}

# One complete season's spring-run passage draws [draws x 31 weeks]: each
# BT-SPAS-X draw times one PLAD draw. NULL if it cannot be paired.
paired_spring_run <- function(trap, year, fit_dir, plad_dir) {
  f <- fit_file(fit_dir, trap, year)
  if (is.na(f)) return(NULL)
  N <- read_btspasx_draws(f)                    # draws x weeks, all runs
  if (!identical(btspasx_draw_weeks(N), plad_weeks)) return(NULL)   # not a complete 31-week season
  N <- unname(N)
  if (trap %in% all_spring_run) {
    share <- matrix(1, nrow(N), ncol(N)); psr_years <- as.integer(year)
  } else {
    pl <- plad_share(trap, year, plad_weeks, plad_dir)
    if (is.null(pl)) return(NULL)
    set.seed(pairing_seed)
    k <- if (is.null(pl$col_year)) sample(ncol(pl$p), nrow(N), replace = TRUE) else pool_columns(pl$col_year, nrow(N))
    share <- t(pl$p[, k, drop = FALSE]); psr_years <- pl$years
  }
  Nsr <- N * share
  list(Nsr = Nsr, Ntot = rowSums(Nsr), psr_years = psr_years, file = basename(f))
}

# Every complete season before run_year: per issue week, the median and sd of
# the logit share passed across paired draws, and whether most draws sit at the
# floor (-1) or ceiling (+1). Returns one row per season and issue week.
season_inputs <- function(trib, run_year, fit_dir, plad_dir) {
  traps <- checkpoint_traps[[trib]]
  years <- sort(unique(as.integer(read_btspasx_index(fit_dir)$run_year)))
  years <- years[years < run_year]
  map(years, function(year) {
    seasons <- map(set_names(traps), \(trap) {
      if (paste(trap, year) %in% names(excluded_seasons)) return(NULL)
      paired_spring_run(trap, year, fit_dir, plad_dir)
    }) |>
      compact()
    if (!length(seasons)) return(NULL)
    if (length(seasons) > 1) stop(trib, " ", year, ": complete seasons at ", paste(names(seasons), collapse = " and "),
                                  "; adding them would count the same fish twice")
    pd <- seasons[[1]]
    if (any(pd$Ntot <= 0)) stop(trib, " ", year, ": ", sum(pd$Ntot <= 0), " paired draws have no passage")
    map(issue_weeks, function(week) {
      share <- rowSums(pd$Nsr[, seq_len(week - 9), drop = FALSE]) / pd$Ntot   # model week 10 = column 1
      lg <- qlogis(pmin(pmax(share, share_eps), 1 - share_eps))
      tibble(trib = trib, trap = names(seasons), run_year = year, model_week = week, julian_week = julian_weeks[week],
             ybar = median(lg), sd_up = max(sd(lg), share_sd_floor),
             cens = if (mean(share <= share_eps) > 0.5) -1L else if (mean(share >= 1 - share_eps) > 0.5) 1L else 0L,
             psr_years = paste(pd$psr_years, collapse = ";"), n_draws = length(pd$Ntot), fit_file = pd$file)
    }) |>
      list_rbind()
  }) |>
    list_rbind()
}

# ── The fit ─────────────────────────────────────────────────────────────────

# One issue week's fit from its seasons (season_inputs() rows for one trib and
# week). A divergent fit is retried at adapt_delta 0.99, then with censored
# seasons taken at the bound; a chain that dies is rerun up to twice. Returns
# the draws of a new season's share passed, one row of diagnostics, and the
# fit (cmdstanr; 02_fit_checkpoint.R uploads it to Google Drive).
fit_issue_week <- function(week_inputs, model) {
  week <- week_inputs$model_week[1]
  if (nrow(week_inputs) < min_years) stop(week_inputs$trib[1], ": ", nrow(week_inputs), " seasons at model week ", week,
                                          "; the checkpoint needs ", min_years)
  data <- list(D = 1L, ckpt_wk = array(week), Nyrs = nrow(week_inputs),
               ybar = map(week_inputs$ybar, array), sd_up = map(week_inputs$sd_up, array),
               cens = matrix(week_inputs$cens, ncol = 1), bound = qlogis(share_eps),
               use_cov = 0L, NS_bCov = 0L, wy_index = rep(0L, nrow(week_inputs)), wy_index_new = 0L)
  # inits near an even run keep a censored season's tail away from underflow
  set.seed(sampler$seed + week)
  inits <- map(seq_len(sampler$chains), \(i) list(mu = array(qlogis((week - 9) / 31) + runif(1, -0.5, 0.5)),
                                                  tau = array(runif(1, 0.5, 1.5))))
  # thin: the chains run thin times as long and keep every thin-th draw, so
  # every fit has the same number of draws (an R-hat over the gate is retried this way)
  for (try in list(list(adapt_delta = sampler$adapt_delta, clip = FALSE, thin = 1L),
                   list(adapt_delta = 0.99, clip = FALSE, thin = 1L),
                   list(adapt_delta = 0.99, clip = FALSE, thin = 2L),
                   list(adapt_delta = 0.99, clip = TRUE, thin = 2L))) {
    if (try$clip) data$cens[] <- 0L
    for (crash in 0:2) {
      fit <- tryCatch(model$sample(data = data, chains = sampler$chains, parallel_chains = sampler$chains,
                                   iter_warmup = sampler$iter_warmup * try$thin, iter_sampling = sampler$iter_sampling * try$thin,
                                   thin = try$thin, adapt_delta = try$adapt_delta, max_treedepth = sampler$max_treedepth,
                                   seed = sampler$seed + crash, init = inits, refresh = 0, show_messages = FALSE,
                                   # cmdstanr names its files with R's random numbers, so after a
                                   # set.seed() two fits in one minute would share (and delete) files
                                   output_basename = basename(tempfile("checkpoint-"))),
                      error = function(e) NULL)
      chains <- tryCatch(posterior::nchains(fit$draws("prop_forecast")), error = function(e) 0L)
      if (chains == sampler$chains) break
    }
    if (chains < sampler$chains) next
    diagnostics <- SRJPEmodel::compute_diagnostics(fit, "stan")$fit
    if (diagnostics$n_divergent <= timing_gate$divergences && isTRUE(diagnostics$max_rhat <= timing_gate$max_rhat)) break
  }
  if (chains < sampler$chains) stop(week_inputs$trib[1], " model week ", week, ": ", chains, " of ",
                                    sampler$chains, " chains finished after every retry")
  list(fit = fit,
       draws = as.numeric(fit$draws("prop_forecast", format = "draws_matrix")[, 1]),
       diagnostics = tibble(trib = week_inputs$trib[1], model_week = week, n_years = nrow(week_inputs),
                            n_censored = sum(week_inputs$cens != 0), adapt_delta = try$adapt_delta,
                            censoring_clipped = try$clip, thin = try$thin, chains = chains, max_rhat = diagnostics$max_rhat,
                            divergences = diagnostics$n_divergent,
                            select(diagnostics, min_ess_per_chain, n_max_treedepth, min_ebfmi, pass, flag_reasons)))
}

# ── Timing curves ───────────────────────────────────────────────────────────

# A tributary's [draw x 53] cumulative-share curves from its issue-week draws
# (draws x issue_weeks). Curve i takes every week's i-th quantile, held
# non-decreasing; 0 before model week 10 and 1 from week 40. Rows are shuffled
# so a reader taking the first n gets the whole range.
timing_curves <- function(week_draws, seed) {
  sorted <- apply(week_draws, 2, sort)
  sorted <- pmin(t(apply(sorted, 1, cummax)), 1)
  set.seed(seed)
  sorted <- sorted[sample.int(nrow(sorted)), , drop = FALSE]
  curves <- cbind(matrix(0, nrow(sorted), min(issue_weeks) - 1), sorted,
                  matrix(1, nrow(sorted), length(calendar_weeks) - max(issue_weeks)))
  dimnames(curves) <- list(NULL, calendar_weeks)
  curves
}
