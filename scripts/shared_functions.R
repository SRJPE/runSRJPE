# shared_functions.R
# -----------------------------------------------------------------------------
# Week lookups, the BT-SPAS-X draws reader/writer, the timing-curve reader and
# the PLAD readers (spring-run share and fork length), shared by several scripts:
#   01_fit_btspasx.R                            plad_weeks, write_btspasx_draws()
#   02_export_btspasx_summaries.R               read_btspasx_draws(), btspasx_draw_weeks()
#   preseason/stockrecruit/                     repo_path(), plad_weeks, plad_share_file(),
#                                               read_plad_share(), read_btspasx_draws(),
#                                               btspasx_draw_weeks(), read_btspasx_index()
#   forecast_functions.R                        repo_path(), calendar_weeks, julian_weeks,
#                                               julian_week_end_date(),
#                                               .read_plad_fork_length(), read_timing_curves(),
#                                               plad_share_file(), plad_share_years(),
#                                               read_plad_share(), read_btspasx_draws(),
#                                               btspasx_draw_weeks()
#   preseason/inseason/                         repo_path(), calendar_weeks, julian_weeks,
#                                               plad_weeks, check_timing_curve(),
#                                               plad_share_file(), plad_share_years(),
#                                               read_plad_share(), read_btspasx_draws(),
#                                               btspasx_draw_weeks(), read_btspasx_index()
# -----------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(readr)
library(purrr)

# ── Paths ────────────────────────────────────────────────────────────────────

# Paths as written to an output file: relative to the repository, never the
# absolute path on the machine that ran it. Also takes the repository folder
# out of longer text (e.g. an error message). A path outside the repository is
# reduced to its file or folder name.
repo_path <- function(x) {
  x <- gsub(paste0(here::here(), "/"), "", x, fixed = TRUE)
  outside <- grepl("^(/|~|[A-Za-z]:)", x)
  x[outside] <- paste("(outside the repository)", basename(x[outside]))
  x
}

# ── Weeks ────────────────────────────────────────────────────────────────────

# Calendar-week labels (the week's end date) for a Sep-Aug season:
# calendar_weeks[i] is Julian week julian_weeks[i]. Same lookup as Josh's
# original Model.R. The timing curves (data/inseason/) use these columns.
calendar_weeks <- c(
  "Sep-07", "Sep-14", "Sep-21", "Sep-28", "Oct-05", "Oct-12", "Oct-19",
  "Oct-26", "Nov-02", "Nov-09", "Nov-16", "Nov-23", "Nov-30", "Dec-07",
  "Dec-14", "Dec-21", "Dec-28", "Jan-04", "Jan-11", "Jan-18", "Jan-25",
  "Feb-01", "Feb-08", "Feb-15", "Feb-22", "Mar-01", "Mar-08", "Mar-15",
  "Mar-22", "Mar-29", "Apr-05", "Apr-12", "Apr-19", "Apr-26", "May-03",
  "May-10", "May-17", "May-24", "May-31", "Jun-07", "Jun-14", "Jun-21",
  "Jun-28", "Jul-05", "Jul-12", "Jul-19", "Jul-26", "Aug-02", "Aug-09",
  "Aug-16", "Aug-23", "Aug-30", "Aug-31"
)
julian_weeks <- c(36:53, 1:35)

# The 31-week BT-SPAS-X/PLAD window: Julian weeks 45-53, then 1-22 (Nov-May).
plad_weeks <- c(45:53, 1:22)

# The last day of Julian week `week` in the season of `run_year`. Week k is
# days 7(k - 1) + 1 to 7k of its calendar year (week 53 is the last day or
# two), and weeks 36-53 fall in the calendar year before run_year.
julian_week_end_date <- function(week, run_year) {
  year <- ifelse(week >= 36, run_year - 1, run_year)
  pmin(
    as.Date(paste0(year, "-01-01")) + 7 * week - 1,
    as.Date(paste0(year, "-12-31"))
  )
}

# ── BT-SPAS-X abundance draws ────────────────────────────────────────────────

# scripts/preseason/btspasx/01_fit_btspasx.R writes each abundance fit's
# weekly abundance draws (sims.list$N: all runs, fish) as
# <site>_<run_year>.csv.gz in its abundance_run_<date>/ folder: one row per
# draw, one column per Julian week fit, named by the week ("45", ..., "22").
# The season total is rowSums() of it (the BUGS model's Ntot <- sum(N[])).
write_btspasx_draws <- function(N, weeks, path) {
  N <- as.matrix(N)
  if (ncol(N) != length(weeks)) stop(path, ": ", ncol(N), " columns of N but ", length(weeks), " weeks fit")
  colnames(N) <- weeks
  write_csv(as_tibble(N), path)
}

# A [draw x week] matrix, colnames the Julian weeks fit
read_btspasx_draws <- function(path) {
  d <- read_csv(path, col_types = cols(.default = col_double()), progress = FALSE)
  if (!all(grepl("^[0-9]+$", names(d)))) stop(path, " is not BT-SPAS-X draws (columns are not Julian weeks)")
  as.matrix(d)
}

# The Julian week of each column of read_btspasx_draws()'s matrix
btspasx_draw_weeks <- function(N) as.integer(colnames(N))

# A BT-SPAS-X run folder's fit_index.csv (one row per fit: btspas_site, trib,
# run_year, file, weeks_fit, ...), all columns character. Readers find a
# fit's draws file through it, never by parsing file names.
read_btspasx_index <- function(fit_dir) {
  index_file <- file.path(fit_dir, "fit_index.csv")
  if (!file.exists(index_file)) stop("no fit_index.csv in ", fit_dir, "; run scripts/preseason/btspasx/01_fit_btspasx.R")
  read.csv(index_file, colClasses = "character")
}

# ── Timing curves ────────────────────────────────────────────────────────────

# The in-season timing curves (scripts/preseason/inseason/, step 03): one
# [draw x 53] matrix of cumulative share passed per tributary, columns
# calendar_weeks. Stops unless every curve meets check_timing_curve().
read_timing_curves <- function(timing_file, tribs) {
  if (!file.exists(timing_file)) stop("no timing curves at ", timing_file, "; run scripts/preseason/inseason/")
  d <- read_csv(timing_file, show_col_types = FALSE)
  if (!identical(names(d), c("trib", "draw", calendar_weeks))) stop(timing_file, " is not trib, draw and the 53 calendar weeks")
  missing <- setdiff(tribs, d$trib)
  if (length(missing)) stop(timing_file, " has no curves for ", paste(missing, collapse = ", "))
  curves <- map(set_names(tribs), \(trib) check_timing_curve(as.matrix(d[d$trib == trib, calendar_weeks]), trib))
  list(curves = curves, source = timing_file)
}

# A tributary's curves: at least 1,000 draws, shares in [0, 1] that never fall
# within a draw, 0 before model week 10 (Julian 45) and 1 from model week 40.
check_timing_curve <- function(m, trib, tol = 1e-8, min_draws = 1000) {
  bad <- if (!is.matrix(m) || !is.numeric(m) || ncol(m) != length(calendar_weeks)) "is not a numeric [draw x 53] matrix"
    else if (nrow(m) < min_draws) paste(nrow(m), "draws, under", min_draws)
    else if (any(!is.finite(m))) "has non-finite values"
    else if (any(m < -tol | m > 1 + tol)) "leaves [0, 1]"
    else if (any(m[, -1] - m[, -ncol(m)] < -tol)) "decreases within a draw"
    else if (any(abs(m[, 1:9]) > tol)) "has passage before model week 10"
    else if (any(abs(m[, 40:ncol(m)] - 1) > tol)) "is not 1 from model week 40"
  if (!is.null(bad)) stop("the timing curve for ", trib, " ", bad)
  unname(m)
}

# ── PLAD spring-run share ────────────────────────────────────────────────────

# PLAD's weekly spring-run share draws for one trap-year, in
# data/plad/<site>/propSR_<year>.csv.gz (week, draw, PrSRtotal: fry + smolt).
# data-raw/convert_plad_share_to_csv.R made these from PLAD's .rds files.
plad_share_file <- function(plad_dir, site, year) {
  file.path(plad_dir, site, paste0("propSR_", year, ".csv.gz"))
}

# The years with a share file in a site's folder
plad_share_years <- function(plad_dir, site) {
  files <- list.files(file.path(plad_dir, site), "^propSR_[0-9]{4}[.]csv[.]gz$")
  sort(as.integer(sub("^propSR_([0-9]{4})[.]csv[.]gz$", "\\1", files)))
}

# One file as a [week x draw] matrix of PrSRtotal, with the Julian weeks as
# row names in the file's order.
read_plad_share <- function(file) {
  d <- read_csv(file, col_types = cols(week = "i", draw = "i", PrSRtotal = "d"))
  draws <- unique(d$draw)
  weeks <- d$week[d$draw == draws[1]]
  if (!identical(d$week, rep(weeks, length(draws))) ||
      !identical(d$draw, rep(draws, each = length(weeks)))) {
    stop("read_plad_share(): ", file, " is not one row per week within each draw")
  }
  matrix(d$PrSRtotal, nrow = length(weeks), dimnames = list(weeks, NULL))
}

# ── PLAD fork length ─────────────────────────────────────────────────────────

# Weekly median fork length by site, from data/plad/SRforklength_<site>.csv.
# Returns (site, week, plad_0.5).
#
# The CSVs are malformed as delivered: the header has no name for the leading
# week column, so read_csv() shifts every header left by one and glues the
# last two fields of each row together under "0.975". separate_wider_delim()
# splits them again.
.read_plad_fork_length <- function(plad_dir, sites) {
  map(sites, function(site) {
    filepath <- file.path(plad_dir, paste0("SRforklength_", site, ".csv"))
    plad_results <- suppressMessages(suppressWarnings(read_csv(filepath, show_col_types = FALSE))) |>
      mutate(site = site) |>
      tidyr::separate_wider_delim("0.975", names = c("0.975", "extra"), delim = ",")
    colnames(plad_results) <- c(
      "week", "plad_0.5", "plad_0.025", "plad_0.25", "plad_0.75", "plad_0.975", "site"
    )
    plad_results |>
      mutate(week = as.integer(week), plad_0.5 = as.numeric(plad_0.5)) |>
      select(site, week, plad_0.5)
  }) |>
    bind_rows()
}
