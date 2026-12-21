# 02_fit_stock_recruit.R
# -----------------------------------------------------------------------------
# Fits the stock-recruit model (mu or null, data/stockrecruit/model_choice.csv)
# for each tributary in the config, with cmdstanr, escalating the sampler until
# the fit is clean (stock_recruit_functions.R). A series that never gets a clean
# fit uses its last one and is flagged in stock_recruit_fits.csv. Stops if any
# series has fewer than 4 brood years.
#
# Reads:  data/stockrecruit/juvenile_estimates/juv_estimates.csv (step 01)
#         data/stockrecruit/model_choice.csv; SRJPEdata::annual_adult;
#         config/forecast_config.R (tributaries and their adult series)
# Writes (data/stockrecruit/), the files the forecast reads (stock_recruit_prior()):
#   stock_recruit_draws.csv        trib, am, model, draw, alpha, beta (NA for mu), sd_pro
#   stock_recruit_fits.csv         one row per series: model, adult series, years, sampler tier, pass and flag_reasons
#   stock_recruit_diagnostics.csv  every sampler tier tried, with the diagnostic screen
#   stock_recruit_data.csv         the stock-recruit pairs each fit used
# Uploads each fit (.rds) to the model output Google Drive, stockrecruit/,
# named by the fit date, e.g.
#   11182026-stockrecruit-rickermu-deer_creek-deer_creek-v0.0.0.rds
# (stream = the tributary's adult_stream); stock_recruit_fits.csv names it
# (drive_file).
#
#   Rscript scripts/preseason/stockrecruit/02_fit_stock_recruit.R
# -----------------------------------------------------------------------------

library(here)
source(here("config", "forecast_config.R"))
source(here("scripts", "preseason", "stockrecruit", "stock_recruit_functions.R"))
source(here("scripts", "gdrive_functions.R"))
gd_auth()
gd_sr_dir <- gd_path("stockrecruit")
gd_folder(gd_sr_dir) # stops now if the folder can't be reached

out <- \(...) here("data", "stockrecruit", ...)
juv <- read_csv(out("juvenile_estimates", "juv_estimates.csv"), show_col_types = FALSE)
choice <- read_csv(out("model_choice.csv"), show_col_types = FALSE)

# The config's adult series must be the ones in model_choice.csv
series <- forecast_config$tributaries |>
  select(trib, adult_stream, adult_data_type) |>
  mutate(am = unname(adult_method_codes[adult_data_type])) |>
  left_join(select(choice, trib, am, model, choice_stream = adult_stream, choice_type = adult_data_type), by = c("trib", "am"))
mismatch <- filter(series, is.na(model) | adult_stream != choice_stream | adult_data_type != choice_type)
if (nrow(mismatch)) {
  print(mismatch)
  stop("the config's tributaries and adult series above have no matching row in model_choice.csv")
}

fits <- pmap(select(series, trib, am, adult_stream, adult_data_type, model), function(trib, am, adult_stream, adult_data_type, model) {
  d <- series_data(trib, adult_stream, adult_data_type, juv)
  if (nrow(d) < min_years) stop(trib, ": ", nrow(d), " brood years, fewer than ", min_years)
  label <- paste0(trib, "_", am, " (", model, ", ", nrow(d), " brood years)")
  message(label)
  res <- fit_with_escalation(build_model_spec(d, model), seed_from_key(trib, am, model, "v1"), label)
  if (is.null(res$fit)) stop(label, ": every sampler tier failed to sample")
  if (!res$clean) message("  ", label, " FLAGGED, using the ", res$tier, " fit: ", res$flag_reasons)
  drive_file <- gd_file_name(Sys.Date(), "stockrecruit", paste0("ricker", model), stream = adult_stream, site = trib)
  gd_upload(res$fit, file.path(gd_sr_dir, drive_file))
  pars <- c("alpha", if (model == "null") "beta", "sd_pro")
  draws <- posterior::as_draws_df(res$fit$draws(pars)) |>
    as_tibble()
  # before tibble(): inside it, `model` would be the model column made just before
  beta <- if (model == "null") signif(draws$beta, 10) else NA_real_
  list(
    draws = tibble(trib = trib, am = am, model = model, draw = seq_len(nrow(draws)),
                   alpha = signif(draws$alpha, 10),
                   beta = beta,
                   sd_pro = signif(draws$sd_pro, 10)),
    fit = tibble(trib = trib, am = am, adult_stream = adult_stream, adult_data_type = adult_data_type, model = model,
                 n_draws = nrow(draws), n_years = nrow(d), brood_years = paste0(min(d$brood_year), "-", max(d$brood_year)),
                 sampler_tier = res$tier, pass = res$clean, flag_reasons = res$flag_reasons, drive_file = drive_file),
    attempts = mutate(res$attempts, trib = trib, am = am, model = model, .before = 1),
    data = mutate(d, am = am, .after = site)
  )
})

provenance <- paste0("runSRJPE scripts/preseason/stockrecruit/02_fit_stock_recruit.R; SRJPEdata ",
                     packageVersion("SRJPEdata"), "; CmdStan ", cmdstanr::cmdstan_version())
write_csv(list_rbind(map(fits, "draws")), out("stock_recruit_draws.csv"), na = "NA")
write_csv(mutate(list_rbind(map(fits, "fit")), source = provenance, created_on = as.character(Sys.Date())),
          out("stock_recruit_fits.csv"))
write_csv(list_rbind(map(fits, "attempts")), out("stock_recruit_diagnostics.csv"))
write_csv(list_rbind(map(fits, "data")), out("stock_recruit_data.csv"))
gd_report_failures()

print(list_rbind(map(fits, "fit")))
# The forecast needs brood year run_year - 1 spawners (Yuba: up to two years back)
# TODO: Yuba spawner assumption. SRJPEdata::annual_adult (v1.1.0) has no 2025
#   count for yuba river / upstream_estimate, the hallwood series. Until one is
#   added, the forecast uses Yuba's latest count from up to
#   forecast_config$spawner_max_lag["hallwood"] (2) brood years back; see
#   latest_spawner_counts() in section 1 of scripts/forecast/forecast_functions.R.
#   Check whether hallwood shows up in the message below, and confirm the lagged
#   count is still acceptable for WY 2027. (The dev-run WY 2026 test used 1776,
#   the 2004-2024 mean, as a placeholder instead.)
latest <- map_int(seq_len(nrow(series)), \(i) {
  y <- SRJPEdata::annual_adult |>
    filter(stream == series$adult_stream[i], data_type == series$adult_data_type[i], is.finite(count)) |>
    pull(year)
  if (length(y)) as.integer(max(y)) else NA_integer_
})
short <- series$trib[is.na(latest) | latest < forecast_config$run_year - 1]
if (length(short)) message("annual_adult has no brood year ", forecast_config$run_year - 1, " spawners yet for: ",
                           paste(short, collapse = ", "))
message("Wrote ", out())
