# 01_prepare_juvenile_estimates.R  (was scripts/prepare_sr_input_data.R)
# -----------------------------------------------------------------------------
# Purpose
# -----------------------------------------------------------------------------
# Step 01 of the stock-recruit model: annual spring-run juvenile abundance by
# site and brood year, the response 02_fit_stock_recruit.R fits:
#
#   data/stockrecruit/juvenile_estimates/juv_estimates.csv
#     site, brood_year, muJuv, cvJuv, meanLogJuv, sdLogJuv
#
# Run once before the season on the all-history BT-SPAS-X run
# (forecast_config$past_btspasx_dir); it reads the fits' saved draws, it does
# not refit.
#
# It does the following:
#   1. Read BT-SPAS-X weekly abundance draws from past_btspasx_dir (the
#      files fit_index.csv lists).
#   2. Read PLAD spring-run proportion draws from data/plad/<site>/.
#   3. Multiply weekly BT-SPAS-X abundance draws by weekly PLAD spring-run
#      proportion draws.
#   4. Sum weekly spring-run abundance across the 31-week model window.
#   5. Write juv_estimates.csv plus QA files.
#
# -----------------------------------------------------------------------------
# Biological/statistical bridge
# -----------------------------------------------------------------------------
# BTSPAS-X abundance fits estimate total juvenile Chinook abundance by week.
# PLAD estimates the weekly proportion that are spring-run.
#
# For each BTSPAS-X posterior draw, this script randomly samples one PLAD draw
# for the same site and run year, then calculates:
#
#   spring-run weekly abundance = total weekly abundance * spring-run proportion
#
# It then sums across weeks to produce an annual spring-run juvenile abundance
# draw. The SR input uses:
#
#   muJuv = mean(annual spring-run abundance draws), individual fish
#   cvJuv = sd(annual spring-run abundance draws) / mean(annual spring-run abundance draws)
#   meanLogJuv, sdLogJuv = mean and sd of log(annual draws), individual fish
#     (the SR model's observation moments; as the stock-recruit repo's bridge)
#
# The stock-recruit team's file gives muJuv in thousands of fish; here it is
# in fish, like every other abundance in this repo.
#
# -----------------------------------------------------------------------------
# Outputs (data/stockrecruit/juvenile_estimates/)
# -----------------------------------------------------------------------------
#   juv_estimates.csv                  input to the SR model
#   bridge_file_index.csv              QA: every abundance fit found
#   spring_run_abundance_annual.csv    QA
#   spring_run_abundance_weekly.csv    QA
#   bridge_summary_by_site.csv         QA
#   bridge_skipped_site_years.csv      QA: site/years skipped, and why
#   bridge_skipped_summary.csv         QA
# -----------------------------------------------------------------------------

library(tidyverse)
library(here)

source(here("scripts", "shared_functions.R")) # repo_path(), plad_weeks, plad_share_file(), read_plad_share()
source(here("config", "forecast_config.R"))   # past_btspasx_dir, seed

# ── User settings ─────────────────────────────────────────────────────────────

# Abundance run folder.
# The all-history run in the config. Set to NULL to auto-detect the most recently modified abundance_run_* folder,
# written by scripts/preseason/btspasx/01_fit_btspasx.R.
# The auto-detect function searches:
#   data/btspasx/
#
# Set this manually if you want to lock the bridge to a specific BTSPAS-X run.
abundance_run_filepath <- forecast_config$past_btspasx_dir
# Example:
# abundance_run_filepath <- here("data", "btspasx", "abundance_run_2026-06-10")

# PLAD prediction folder.
# This must be the folder that contains one subfolder per site, for example:
#   data/plad/ubc/propSR_1999.csv.gz
#   data/plad/deer creek/propSR_1996.csv.gz
plad_dir <- here("data", "plad")

# All bridge outputs go here, alongside the BTSPAS-X abundance run folders.
bridge_output_dir <- here("data", "stockrecruit", "juvenile_estimates")

# Use PLAD posterior draws.
# TRUE is the correct setting for the current workflow because the BTSPAS-X fits
# are total juvenile Chinook abundance, and PLAD supplies spring-run proportions.
use_plad_draws <- TRUE

# PLAD life stage: the share files hold only PrSRtotal (fry + smolt combined),
# the SR juvenile response. PLAD's fry-only and smolt-only shares were dropped
# when the files were converted to CSV (data-raw/convert_plad_share_to_csv.R).

# UCC is treated as entirely spring-run, so no PLAD propSR file is required.
# This follows the previous PLAD integration logic.
sites_all_spring_run <- c("ucc")

# BTSPAS-X and PLAD 31-week model window (plad_weeks, from
# shared_functions.R): model weeks 1:31 are Julian weeks 45:53, then 1:22.
expected_n_weeks <- length(plad_weeks)

# RST run year spans fall-spring. For SR, juveniles in run_year 2005 generally
# correspond to brood_year 2004.
brood_year_offset <- -1L

# Reproducible random pairing of BTSPAS-X and PLAD draws.
# Leave TRUE so that rerunning the bridge produces identical juv_estimates.csv.
set_seed_for_plad_pairing <- TRUE
plad_pairing_seed <- forecast_config$seed

# Summary quantiles used only for review/QA files.
lo_prob <- 0.025
hi_prob <- 0.975

# Expected SR sites for QA reporting.
# lfc is included here as an expected stock-recruit site, but this BTSPAS-X/PLAD
# bridge may not produce lfc unless an lfc abundance fit exists in the abundance
# run folder.
expected_sr_sites_for_qa <- c(
  "ubc",
  "ucc",
  "mill creek",
  "deer creek",
  "butte creek",
  "hallwood",
  "knights landing",
  "lfc"
)

# ── Helper functions ─────────────────────────────────────────────────────────

# Null-coalescing helper: use y when x is NULL.
`%||%` <- function(x, y) if (is.null(x)) y else x

# Find the newest abundance_run_* folder if abundance_run_filepath is NULL.
find_latest_abundance_run <- function(
  search_dirs = c(
    here("data", "btspasx")
  )
) {
  existing_dirs <- search_dirs[dir.exists(search_dirs)]

  if (length(existing_dirs) == 0) {
    stop(
      "None of the abundance search directories exist: ",
      paste(search_dirs, collapse = ", "),
      "\nSet abundance_run_filepath manually."
    )
  }

  dirs <- existing_dirs |>
    purrr::map(~ list.dirs(.x, recursive = FALSE, full.names = TRUE)) |>
    unlist(use.names = FALSE)

  dirs <- dirs[grepl("abundance_run_", basename(dirs))]

  if (length(dirs) == 0) {
    stop(
      "No abundance_run_* folders found under: ",
      paste(existing_dirs, collapse = ", "),
      "\nSet abundance_run_filepath manually."
    )
  }

  info <- file.info(dirs)
  dirs[which.max(info$mtime)]
}

# Map BTSPAS-X site names into the site codes expected by the SR model.
# Sites not listed here are intentionally skipped because they are not SR sites.
map_btspas_site_to_sr_site <- function(site) {
  site_clean <- stringr::str_to_lower(stringr::str_squish(site))

  case_when(
    site_clean %in% c("ubc", "battle creek", "upper battle creek") ~ "ubc",
    site_clean %in% c("ucc", "clear creek", "upper clear creek") ~ "ucc",
    site_clean %in% c("mill creek") ~ "mill creek",
    site_clean %in% c("deer creek") ~ "deer creek",
    site_clean %in%
      c("okie dam", "butte creek", "butte creek okie dam") ~ "butte creek",
    site_clean %in% c("hallwood", "yuba river") ~ "hallwood",
    # "lfc" = Feather River's Low Flow Channel - canonical definition in
    # SRJPEdata::vignette("site_overview"): eye riffle, steep riffle, and
    # gateway riffle are three sequential, non-overlapping LFC monitoring
    # efforts (never run concurrently), relabeled under this one site code
    # (bt-spas-x's 07_bridge_to_SR_v2.R implements the same grouping under
    # the name "feather - combined"). herringer riffle/live oak/sunset
    # pumps are High Flow Channel sites, not part of this SR JPE site. No
    # BTSPAS-X fit is ever literally named "lfc".
    site_clean %in%
      c(
        "lfc", "lower feather river", "feather river",
        "eye riffle", "steep riffle", "gateway riffle"
      ) ~ "lfc",
    site_clean %in%
      c("knights landing", "sacramento river") ~ "knights landing",
    TRUE ~ NA_character_
  )
}

# Read weekly BTSPAS-X abundance posterior draws (sims.list$N) from the draws
# CSV 01_fit_btspasx.R writes: rows are MCMC draws and columns are the Julian
# weeks fit (read_btspasx_draws(), scripts/shared_functions.R).
read_abundance_draws <- function(path) {
  unname(read_btspasx_draws(path)) # the 31-week check below works on the column count
}

# Optional annual fallback used only if use_plad_draws = FALSE.
# This is not the preferred current workflow, but keeping it here makes the
# script useful for troubleshooting abundance fits.
extract_annual_from_fit <- function(path) {
  Ntot <- rowSums(read_btspasx_draws(path)) # the BUGS model's Ntot <- sum(N[])
  tibble(
    Ntot_mean = mean(Ntot),
    Ntot_sd = sd(Ntot),
    Ntot_cv = sd(Ntot) / mean(Ntot)
  )
}

# PLAD file for a site and run year (plad_share_file() and read_plad_share()
# are in scripts/shared_functions.R), or NA if there is none.
find_plad_file <- function(plad_dir, site, run_year) {
  file <- plad_share_file(plad_dir, site, run_year)
  if (file.exists(file)) file else NA_character_
}

# Validate the final SR input file before it is written.
validate_juv_estimates <- function(x) {
  required_cols <- c("site", "brood_year", "muJuv", "cvJuv", "meanLogJuv", "sdLogJuv")
  missing_cols <- setdiff(required_cols, names(x))

  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  if (any(is.na(x$site))) {
    stop("Some site values are missing after mapping.")
  }
  if (any(is.na(x$brood_year))) {
    stop("Missing brood_year values.")
  }
  if (any(is.na(x$muJuv)) || any(x$muJuv <= 0)) {
    stop("muJuv has missing, zero, or negative values.")
  }
  if (any(is.na(x$cvJuv)) || any(x$cvJuv <= 0)) {
    stop("cvJuv has missing, zero, or negative values.")
  }
  if (any(!is.finite(x$meanLogJuv)) || any(!is.finite(x$sdLogJuv)) || any(x$sdLogJuv <= 0)) {
    stop("meanLogJuv / sdLogJuv are not finite (a draw with no spring-run fish?) or sdLogJuv is not positive.")
  }

  if (max(x$cvJuv, na.rm = TRUE) > 5) {
    warning(
      "Some cvJuv values are greater than 5. Check whether CVs are ",
      "percentages instead of proportions."
    )
  }

  dupes <- x |>
    count(site, brood_year) |>
    filter(n > 1)

  if (nrow(dupes) > 0) {
    print(dupes)
    stop("Duplicate site/brood_year rows detected.")
  }

  invisible(TRUE)
}

# Summarize a vector of annual abundance draws.
summarise_draws <- function(x) {
  draw_mean <- mean(x, na.rm = TRUE)
  draw_sd <- sd(x, na.rm = TRUE)

  tibble(
    mean = draw_mean,
    sd = draw_sd,
    cv = draw_sd / draw_mean,
    lo = as.numeric(quantile(x, probs = lo_prob, na.rm = TRUE)),
    median = median(x, na.rm = TRUE),
    hi = as.numeric(quantile(x, probs = hi_prob, na.rm = TRUE))
  )
}

# ── Up-front folder checks ───────────────────────────────────────────────────

# Fail early if the PLAD path is wrong. This avoids the confusing situation where
# only UCC is produced because UCC does not require PLAD.
if (use_plad_draws && !dir.exists(plad_dir)) {
  stop(
    "PLAD directory does not exist: ",
    plad_dir,
    "\n",
    "Set plad_dir to the inner PLAD_Predictions folder that contains site folders."
  )
}

if (is.null(abundance_run_filepath)) {
  abundance_run_filepath <- find_latest_abundance_run()
}

if (!dir.exists(abundance_run_filepath)) {
  stop("Abundance run folder does not exist: ", abundance_run_filepath)
}

message("Using abundance run folder: ", abundance_run_filepath)
message("Using PLAD folder: ", plad_dir)
message("Writing bridge outputs to: ", bridge_output_dir)

dir.create(bridge_output_dir, recursive = TRUE, showWarnings = FALSE)

# ── Build file index ─────────────────────────────────────────────────────────

# The run's fits, from its fit_index.csv (read_btspasx_index(),
# shared_functions.R): each fit's draws file, site and run year. Only
# completed seasons: the preseason models use no data from the season being
# forecast (forecast_config$run_year), even if the run folder holds a fit of it
file_index <- read_btspasx_index(abundance_run_filepath) |>
  transmute(
    source_file = file.path(abundance_run_filepath, file),
    model = sub("[.]csv[.]gz$", "", file),
    btspas_site,
    run_year = as.integer(run_year)
  ) |>
  filter(run_year < forecast_config$run_year)

if (nrow(file_index) == 0) {
  stop("No BT-SPAS-X fits in ", file.path(abundance_run_filepath, "fit_index.csv"))
}

# file_index is useful QA: it shows every abundance fit found, its site/year,
# the mapped SR site, and whether it is eligible for the SR bridge.
file_index <- file_index |>
  mutate(
    sr_site = map_btspas_site_to_sr_site(btspas_site),
    brood_year = run_year + brood_year_offset,
    mapped_to_sr = !is.na(sr_site)
  ) |>
  arrange(btspas_site, run_year)

readr::write_csv(
  mutate(file_index, source_file = repo_path(source_file)),
  file.path(bridge_output_dir, "bridge_file_index.csv")
)

# ── Main bridge loop ─────────────────────────────────────────────────────────

if (set_seed_for_plad_pairing) {
  set.seed(plad_pairing_seed)
}

weekly_results <- list()
annual_results <- list()
skipped_results <- list()

for (i in seq_len(nrow(file_index))) {
  row <- file_index[i, ]

  # Skip BTSPAS-X sites that are not stock-recruit sites.
  # These are expected to appear in bridge_skipped_site_years.csv.
  if (!row$mapped_to_sr) {
    skipped_results[[length(skipped_results) + 1]] <- row |>
      mutate(skip_reason = "site_not_mapped_to_stock_recruit_model")
    next
  }

  if (use_plad_draws) {
    # Read weekly BTSPAS-X abundance draws.
    N_all <- tryCatch(
      read_abundance_draws(row$source_file),
      error = function(e) e
    )

    if (inherits(N_all, "error")) {
      skipped_results[[length(skipped_results) + 1]] <- row |>
        mutate(skip_reason = conditionMessage(N_all))
      next
    }

    n_bt_draws <- nrow(N_all)
    n_weeks <- ncol(N_all)

    # Require the expected 31-week model window so the weekly PLAD proportions
    # align with the BTSPAS-X abundance columns.
    if (n_weeks != expected_n_weeks) {
      skipped_results[[length(skipped_results) + 1]] <- row |>
        mutate(
          skip_reason = paste0(
            "expected_",
            expected_n_weeks,
            "_weekly_abundance_columns_but_found_",
            n_weeks
          )
        )
      next
    }

    # UCC is all spring-run: p_sr = 1 for every draw/week.
    if (row$btspas_site %in% sites_all_spring_run) {
      p_sr <- matrix(1, nrow = n_bt_draws, ncol = n_weeks)
      week_values <- plad_weeks
      plad_file <- NA_character_
      n_plad_draws <- NA_integer_
    } else {
      # Find the PLAD file for the same site and run year.
      # Butte Creek's fits are "butte creek" from SRJPEdata 1.1.0; its PLAD folder is "okie dam"
      plad_site <- if (row$btspas_site == "butte creek") "okie dam" else row$btspas_site
      plad_file <- find_plad_file(plad_dir, plad_site, row$run_year)

      if (is.na(plad_file) || !file.exists(plad_file)) {
        skipped_results[[length(skipped_results) + 1]] <- row |>
          mutate(
            skip_reason = paste0(
              "missing_PLAD_file: ",
              file.path(
                plad_dir,
                plad_site,
                paste0("propSR_", row$run_year, ".csv.gz")
              )
            )
          )
        next
      }

      # Expected PLAD object structure: [31 weeks x N PLAD draws] of PrSRtotal
      dpl <- read_plad_share(plad_file)

      if (dim(dpl)[1] != expected_n_weeks) {
        skipped_results[[length(skipped_results) + 1]] <- row |>
          mutate(
            skip_reason = paste0(
              "unexpected_PLAD_dimensions: ",
              paste(dim(dpl), collapse = " x ")
            )
          )
        next
      }

      # Pair each BTSPAS-X draw with one randomly selected PLAD draw.
      # Sampling with replacement is intentional because BTSPAS-X and PLAD may
      # have different numbers of posterior draws.
      n_plad_draws <- dim(dpl)[2]
      plad_draw_ids <- sample(seq_len(n_plad_draws), n_bt_draws, replace = TRUE)

      # Extract selected PLAD draws and transpose so dimensions match N_all:
      #   N_all: rows = BTSPAS draws, columns = weeks
      #   p_sr:  rows = BTSPAS draws, columns = weeks
      p_sr <- t(dpl[, plad_draw_ids, drop = FALSE])

      # PLAD row names should be calendar weeks. If absent or malformed, fall
      # back to the expected 31-week sequence.
      week_values <- suppressWarnings(as.integer(rownames(dpl) %||% plad_weeks))
      if (length(week_values) != expected_n_weeks || any(is.na(week_values))) {
        week_values <- plad_weeks
      }

      if (!all(dim(p_sr) == dim(N_all))) {
        skipped_results[[length(skipped_results) + 1]] <- row |>
          mutate(
            skip_reason = paste0(
              "BTSPAS_and_PLAD_draw_matrices_do_not_match: BTSPAS=",
              paste(dim(N_all), collapse = " x "),
              "; PLAD=",
              paste(dim(p_sr), collapse = " x ")
            )
          )
        next
      }

      if (any(p_sr < 0 | p_sr > 1, na.rm = TRUE)) {
        skipped_results[[length(skipped_results) + 1]] <- row |>
          mutate(skip_reason = "PLAD_spring_run_proportions_outside_0_1")
        next
      }
    }

    # Core bridge calculation.
    N_sr <- N_all * p_sr
    N_sr_total <- rowSums(N_sr)

    if (mean(N_sr_total, na.rm = TRUE) <= 0) {
      skipped_results[[length(skipped_results) + 1]] <- row |>
        mutate(
          skip_reason = "annual_spring_run_abundance_mean_is_zero_or_negative"
        )
      next
    }

    # Weekly output is for review/QA only. The SR model uses annual output.
    weekly_results[[length(weekly_results) + 1]] <- tibble(
      btspas_site = row$btspas_site,
      site = row$sr_site,
      run_year = row$run_year,
      brood_year = row$brood_year,
      model_week = seq_len(n_weeks),
      week = week_values,
      Nsr_mean = colMeans(N_sr, na.rm = TRUE),
      Nsr_lo = apply(N_sr, 2, quantile, probs = lo_prob, na.rm = TRUE),
      Nsr_med = apply(N_sr, 2, median, na.rm = TRUE),
      Nsr_hi = apply(N_sr, 2, quantile, probs = hi_prob, na.rm = TRUE),
      N_all_med = apply(N_all, 2, median, na.rm = TRUE)
    )

    total_summary <- summarise_draws(N_sr_total)

    annual_results[[length(annual_results) + 1]] <- tibble(
      btspas_site = row$btspas_site,
      site = row$sr_site,
      run_year = row$run_year,
      brood_year = row$brood_year,
      bridge_mode = "weekly_BTSPAS-X_draws_x_weekly_PLAD_draws",
      abundance_file = row$source_file,
      plad_file = plad_file,
      n_btspas_draws = n_bt_draws,
      n_plad_draws = n_plad_draws,
      Ntot_mean = total_summary$mean,
      Ntot_sd = total_summary$sd,
      Ntot_cv = total_summary$cv,
      Ntot_lo = total_summary$lo,
      Ntot_med = total_summary$median,
      Ntot_hi = total_summary$hi,
      log_mean = mean(log(N_sr_total)),
      log_sd = sd(log(N_sr_total))
    )
  } else {
    # Annual fallback: not recommended for final SR input if abundance fits are
    # all-run/all-origin Chinook. Use only for debugging.
    annual <- tryCatch(
      extract_annual_from_fit(row$source_file),
      error = function(e) e
    )

    if (inherits(annual, "error")) {
      skipped_results[[length(skipped_results) + 1]] <- row |>
        mutate(skip_reason = conditionMessage(annual))
      next
    }

    annual_results[[length(annual_results) + 1]] <- tibble(
      btspas_site = row$btspas_site,
      site = row$sr_site,
      run_year = row$run_year,
      brood_year = row$brood_year,
      bridge_mode = "annual_BTSPAS-X_Ntot_used_directly_no_PLAD",
      abundance_file = row$source_file,
      plad_file = NA_character_,
      n_btspas_draws = NA_integer_,
      n_plad_draws = NA_integer_,
      Ntot_mean = annual$Ntot_mean,
      Ntot_sd = annual$Ntot_sd,
      Ntot_cv = annual$Ntot_cv,
      Ntot_lo = NA_real_,
      Ntot_med = NA_real_,
      Ntot_hi = NA_real_
    )
  }
}

# ── Assemble final tables ────────────────────────────────────────────────────

sr_weekly <- bind_rows(weekly_results)
sr_annual <- bind_rows(annual_results)
skipped_site_years <- bind_rows(skipped_results)

# File paths are written relative to the repository
sr_annual <- mutate(sr_annual, across(any_of(c("abundance_file", "plad_file")), repo_path))
skipped_site_years <- mutate(skipped_site_years, across(any_of(c("source_file", "skip_reason")), repo_path))

if (nrow(sr_annual) == 0) {
  readr::write_csv(
    skipped_site_years,
    file.path(bridge_output_dir, "bridge_skipped_site_years.csv")
  )
  stop(
    "No annual SR bridge rows were produced. See data/btspasx/bridge_skipped_site_years.csv."
  )
}

# This is the file the stock-recruit submodel needs. Keep it intentionally minimal.
juv_estimates <- sr_annual |>
  transmute(
    site,
    brood_year,
    muJuv = Ntot_mean,
    cvJuv = Ntot_cv,
    meanLogJuv = log_mean,
    sdLogJuv = log_sd
  ) |>
  arrange(site, brood_year)

validate_juv_estimates(juv_estimates)

bridge_summary_by_site <- juv_estimates |>
  group_by(site) |>
  summarise(
    n_years = n(),
    min_brood_year = min(brood_year),
    max_brood_year = max(brood_year),
    min_muJuv = min(muJuv),
    median_muJuv = median(muJuv),
    max_muJuv = max(muJuv),
    mean_cvJuv = mean(cvJuv),
    max_cvJuv = max(cvJuv),
    .groups = "drop"
  ) |>
  arrange(site)

missing_expected_sites <- setdiff(
  expected_sr_sites_for_qa,
  unique(juv_estimates$site)
)

skipped_summary <- skipped_site_years |>
  count(mapped_to_sr, btspas_site, sr_site, skip_reason, name = "n") |>
  arrange(mapped_to_sr, btspas_site, sr_site, skip_reason)

# ── Write outputs ────────────────────────────────────────────────────────────

readr::write_csv(
  juv_estimates,
  file.path(bridge_output_dir, "juv_estimates.csv")
)
readr::write_csv(
  sr_annual,
  file.path(bridge_output_dir, "spring_run_abundance_annual.csv")
)
readr::write_csv(
  bridge_summary_by_site,
  file.path(bridge_output_dir, "bridge_summary_by_site.csv")
)
readr::write_csv(
  skipped_summary,
  file.path(bridge_output_dir, "bridge_skipped_summary.csv")
)

if (nrow(sr_weekly) > 0) {
  readr::write_csv(
    sr_weekly,
    file.path(bridge_output_dir, "spring_run_abundance_weekly.csv")
  )
}

if (nrow(skipped_site_years) > 0) {
  readr::write_csv(
    skipped_site_years,
    file.path(bridge_output_dir, "bridge_skipped_site_years.csv")
  )
} else {
  # Remove stale skipped files from previous runs if this run has no skips.
  unlink(
    file.path(bridge_output_dir, "bridge_skipped_site_years.csv"),
    force = TRUE
  )
  unlink(
    file.path(bridge_output_dir, "bridge_skipped_summary.csv"),
    force = TRUE
  )
}

# ── Console summary ──────────────────────────────────────────────────────────

print(bridge_summary_by_site, n = Inf)

if (length(missing_expected_sites) > 0) {
  warning(
    "These expected SR sites are not present in juv_estimates.csv: ",
    paste(missing_expected_sites, collapse = ", "),
    ". This may be fine if they do not have BTSPAS-X/PLAD juvenile estimates."
  )
}

message("Bridge complete.")
message("Wrote all bridge outputs under: ", bridge_output_dir)
message(
  "Primary output file (input to stock-recruit submodel): ",
  file.path(bridge_output_dir, "juv_estimates.csv")
)
