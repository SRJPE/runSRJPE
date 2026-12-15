# stock_recruit_functions.R
# -----------------------------------------------------------------------------
# The stock-recruit model: a Bayesian Ricker fit of log recruits per spawner,
# no covariates (stan/Ricker_mu.stan, Ricker_null.stan):
#
#   mu:   lgRS = alpha + dev
#   null: lgRS = alpha + beta x spawners + dev        (beta <= 0)
#   dev ~ normal(0, sd_pro); observed lgRS ~ normal(lgRS, its sd)
#
# Ported from SRJPE/stock-recruit (main, d06b9e2): R/workflow_helpers.R
# (observation moments, Stan data and inits, the diagnostic screen and the
# sampler tiers) and config/settings.R, for the mu and null models only, with
# cmdstanr in place of rstan.
#
# Functions:
#   series_data()          one series' stock-recruit pairs
#   build_model_spec()     Stan data and inits for mu or null
#   assess_fit()           the diagnostic screen: is a fit clean?
#   fit_with_escalation()  sample through the tiers until a fit is clean
# -----------------------------------------------------------------------------

library(dplyr)
library(purrr)
library(readr)
library(tibble)

# ── Settings (stock-recruit config/settings.R) ──────────────────────────────
min_years <- 4               # brood years a series needs
n_chains <- 4
seed_base <- forecast_config$seed   # source the config first
# Sampler tiers, tried in order until a fit is clean
fit_tiers <- list(
  moderate    = list(iter = 2000L, warmup = 1000L, adapt_delta = 0.95,  max_treedepth = 12L),
  strict      = list(iter = 4000L, warmup = 2000L, adapt_delta = 0.99,  max_treedepth = 15L),
  very_strict = list(iter = 4000L, warmup = 2000L, adapt_delta = 0.995, max_treedepth = 15L),
  diagnostic  = list(iter = 6000L, warmup = 3000L, adapt_delta = 0.999, max_treedepth = 15L)
)
# A clean fit: R-hat <= 1.01, min(bulk, tail ESS) >= 100 per chain, no
# divergences, no chain with E-BFMI < 0.3, no max-treedepth hits
rhat_threshold <- 1.01
min_ess_per_chain <- 100
bfmi_threshold <- 0.30

# annual_adult data_type -> the series' adult-method code
adult_method_codes <- c(redd = "rd", holding = "hd", carcass_estimate = "cs",
                        upstream_estimate = "us", broodstock_tag = "bt")

# Deterministic seed from text keys, so a one-series rerun reproduces the full run
seed_from_key <- function(..., base = seed_base) {
  ints <- as.double(utf8ToInt(paste(..., sep = "|")))
  as.integer((as.double(base) + sum(ints * seq_along(ints))) %% 2147483000)
}

# ── Data ────────────────────────────────────────────────────────────────────

# One series' brood years with both a juvenile estimate (juv: site, brood_year,
# muJuv, cvJuv, meanLogJuv, sdLogJuv) and a spawner count (SRJPEdata::annual_adult).
series_data <- function(trib, adult_stream, adult_data_type, juv, adult = SRJPEdata::annual_adult) {
  stock <- adult |>
    filter(stream == adult_stream, data_type == adult_data_type) |>
    transmute(brood_year = year, stock = count)
  juv |>
    filter(site == trib) |>
    inner_join(stock, by = "brood_year") |>
    filter(is.finite(stock)) |>
    arrange(brood_year)
}

# Log recruits per spawner and its sd, from the juveniles' log moments (fish)
# where given, else a lognormal from muJuv (fish) and cvJuv
observed_lgRS <- function(d) {
  SP <- if_else(d$stock == 0, 1, d$stock)   # no zero spawners on the log scale
  direct <- is.finite(d$meanLogJuv) & is.finite(d$sdLogJuv)
  sd_lognormal <- sqrt(log1p(d$cvJuv^2))
  mean_lognormal <- log(d$muJuv) - 0.5 * sd_lognormal^2
  list(SP = SP,
       mu_obslgRS = if_else(direct, d$meanLogJuv, mean_lognormal) - log(SP),
       sd_obslgRS = if_else(direct, d$sdLogJuv, sd_lognormal))
}

# Per-chain init multipliers
init_scales <- list(c(alpha = 1.00, beta = 1.00, sd_pro = 1.00), c(alpha = 1.50, beta = 0.75, sd_pro = 1.25),
                    c(alpha = 0.75, beta = 1.25, sd_pro = 0.75), c(alpha = 1.10, beta = 0.90, sd_pro = 0.90))

# Stan data and inits for model "mu" or "null"; inits centred on a regression
# of the observed lgRS on spawners
build_model_spec <- function(d, model) {
  obs <- observed_lgRS(d)
  if (any(!is.finite(obs$mu_obslgRS)) || any(!is.finite(obs$sd_obslgRS)) || any(obs$sd_obslgRS <= 0)) {
    stop("invalid observation log moments for ", d$site[1])
  }
  mu <- obs$mu_obslgRS
  reg <- if (model == "null") stats::lm(mu ~ obs$SP)
  ini_alpha <- if (is.null(reg)) mean(mu) else unname(stats::coef(reg)[1])
  ini_beta <- if (is.null(reg)) NA_real_ else unname(stats::coef(reg)[2])
  if (!is.finite(ini_beta) || ini_beta > 0) ini_beta <- -0.0001
  inits <- map(rep_len(init_scales, n_chains), \(s) compact(list(
    alpha = ini_alpha * s[["alpha"]],
    beta = if (model == "null") ini_beta * s[["beta"]],
    sd_pro = s[["sd_pro"]]
  )))
  list(stan_file = here::here("scripts", "preseason", "stockrecruit", "stan", paste0("Ricker_", model, ".stan")),
       data = list(Nyrs = nrow(d), SP = obs$SP, mu_obslgRS = mu, sd_obslgRS = obs$sd_obslgRS),
       inits = inits)
}

# ── The diagnostic screen ───────────────────────────────────────────────────

# One row: R-hat and ESS over every variable, divergences, max-treedepth hits,
# E-BFMI by chain, and whether the fit is clean
assess_fit <- function(fit) {
  s <- fit$summary(NULL, "rhat", "ess_bulk", "ess_tail")
  d <- fit$diagnostic_summary(quiet = TRUE)
  max_rhat <- max(s$rhat, na.rm = TRUE)
  ess_per_chain <- min(c(s$ess_bulk, s$ess_tail), na.rm = TRUE) / fit$num_chains()
  n_divergent <- sum(d$num_divergent)
  n_max_treedepth <- sum(d$num_max_treedepth)
  n_low_bfmi <- sum(d$ebfmi < bfmi_threshold, na.rm = TRUE)
  reasons <- c(
    if (!is.finite(max_rhat) || max_rhat > rhat_threshold) sprintf("R-hat %.3f > %.2f", max_rhat, rhat_threshold),
    if (!is.finite(ess_per_chain) || ess_per_chain < min_ess_per_chain) sprintf("min ESS/chain %.0f < %d", ess_per_chain, min_ess_per_chain),
    if (n_divergent > 0) paste(n_divergent, "divergences"),
    if (n_low_bfmi > 0) paste(n_low_bfmi, "chain(s) with E-BFMI <", bfmi_threshold),
    if (n_max_treedepth > 0) paste(n_max_treedepth, "max-treedepth hits")
  )
  tibble(max_rhat = max_rhat, min_ess_per_chain = ess_per_chain, n_divergent = n_divergent,
         n_max_treedepth = n_max_treedepth, min_bfmi = min(d$ebfmi, na.rm = TRUE),
         clean = !length(reasons), flag_reasons = paste(reasons, collapse = "; "))
}

# Sample through the tiers, stopping at the first clean fit. Returns
# list(fit, clean, tier, attempts): the accepted fit, or the last one.
fit_with_escalation <- function(spec, seed, label) {
  model <- cmdstanr::cmdstan_model(spec$stan_file)
  attempts <- NULL; fit <- NULL
  for (tier in names(fit_tiers)) {
    t <- fit_tiers[[tier]]
    this <- tryCatch(model$sample(data = spec$data, init = spec$inits, chains = n_chains, parallel_chains = n_chains,
                                  iter_warmup = t$warmup, iter_sampling = t$iter - t$warmup, seed = seed,
                                  adapt_delta = t$adapt_delta, max_treedepth = t$max_treedepth,
                                  refresh = 0, show_messages = FALSE),
                     error = identity)
    diag <- if (inherits(this, "error")) {
      tibble(clean = FALSE, flag_reasons = paste("sampling error:", conditionMessage(this)))
    } else {
      fit <- this
      assess_fit(this)
    }
    attempts <- bind_rows(attempts, bind_cols(tibble(tier = tier, adapt_delta = t$adapt_delta, iter = t$iter), diag))
    message("  ", label, " | ", tier, ": ", if (diag$clean) "clean" else paste("not clean:", diag$flag_reasons))
    if (diag$clean) break
  }
  list(fit = fit, clean = isTRUE(diag$clean), tier = tier, attempts = attempts)
}
