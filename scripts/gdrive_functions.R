# gdrive_functions.R
# -----------------------------------------------------------------------------
# Push and pull model fits (.rds) to and from the WY 2027 model output Google
# Drive (model_output_storage_wy2027.md). Fits are too large for git: a script
# that fits a model pushes the fit here, then writes the CSVs the next step
# reads (committed to git).
#
# Drive layout (under gd_root):
#   preseason-btspasx/        all-history BT-SPAS-X fits
#   inseason/                 in-season timing model fits
#   survivaltt/, stockrecruit/, plad/
#   jan/ feb/ mar/ apr/ may/  btspasx/ (the season's fits) and jpe/
#
# File names: date-modelname-modelcomponent[-runyear][-stream-site][-scenario]-version,
# fields separated by "-", spaces within a field written as "_"
# (gd_file_name()).
#
# Access: the jpe-model-output-storage folder is shared by its owner; add a
# shortcut to it in your "My Drive". gd_auth() signs in (a browser the first
# time; googledrive caches the token). Set GDRIVE_EMAIL in ~/.Renviron to
# skip the account prompt.
#
# The gd_* helpers below are from model-output-storage-helpers.R, unchanged.
# -----------------------------------------------------------------------------

library(googledrive)

# The JPE model code version these outputs belong to: jpe_version in
# config/forecast_config.R (read here if the calling script hasn't)
if (!exists("forecast_config")) source(here::here("config", "forecast_config.R"))
jpe_version <- forecast_config$jpe_version
if (is.null(jpe_version)) stop("config/forecast_config.R has no jpe_version")
gd_root <- file.path("jpe-model-output-storage", jpe_version)

# A Drive path under gd_root, e.g. gd_path("survivaltt", name)
gd_path <- function(...) file.path(gd_root, ...)

# A file name under the convention, e.g.
#   gd_file_name("2027-01-15", "btspasx", "abundance", run_year = 2027,
#                stream = "deer creek", site = "deer creek")
#   -> "01152027-btspasx-abundance-2027-deer_creek-deer_creek-v0.0.0.rds"
# date: the forecast date for season fits (btspasx in the month folders, jpe);
# the fit date for preseason models (preseason-btspasx, inseason, survivaltt,
# stockrecruit).
# scenario: jpe only, the capture probability version (btspasx, low, medium,
# high), plus the discharge line for delta files, e.g. c("btspasx", "dry").
gd_file_name <- function(date, model, component, run_year = NULL, stream = NULL, site = NULL,
                         scenario = NULL, version = jpe_version, ext = ".rds") {
  if (xor(is.null(stream), is.null(site))) stop("gd_file_name(): give both stream and site, or neither")
  field <- function(x) gsub(" ", "_", tolower(trimws(x)))
  parts <- c(format(as.Date(date), "%m%d%Y"), model, component, run_year, stream, site, scenario,
             paste0("v", version))
  paste0(paste(vapply(parts, field, ""), collapse = "-"), ext)
}

# The month folder of a forecast date: jan, feb, mar, apr or may
gd_month_folder <- function(forecast_date) {
  month <- tolower(format(as.Date(forecast_date), "%b"))
  if (!month %in% c("jan", "feb", "mar", "apr", "may")) {
    stop("no Google Drive month folder for forecast date ", forecast_date, " (jan-may only)")
  }
  month
}

# The stream of an SRJPEdata site (SRJPEdata::site_lookup), for file names.
# The Butte Creek RST may still be named "okie dam".
gd_stream <- function(site) {
  lookup <- dplyr::distinct(SRJPEdata::site_lookup, stream, site)
  stream <- lookup$stream[match(site, lookup$site)]
  stream[site == "okie dam"] <- "butte creek"
  if (anyNA(stream)) stop("no stream in SRJPEdata::site_lookup for site ", paste(site[is.na(stream)], collapse = ", "))
  stream
}

# Sign in to Google Drive. Set GDRIVE_EMAIL in ~/.Renviron to pick the account
# without a prompt (needed when running with Rscript).
gd_auth <- function() {
  email <- Sys.getenv("GDRIVE_EMAIL")
  if (nzchar(email)) drive_auth(email = email) else drive_auth()
}

# Uploads that failed this session (gd_upload())
gd_failed <- character()

# Upload a fit as .rds. A cmdstanr fit is saved with $save_object(), which
# reads its draws in from CmdStan's CSVs first. A failed upload warns and is
# recorded in gd_failed instead of stopping the run, so hours of fitting
# aren't lost to a network error. Call gd_report_failures() at the end.
gd_upload <- function(obj, remote_path) {
  ok <- tryCatch({
    if (inherits(obj, "CmdStanFit")) {
      tmp <- tempfile(fileext = ".rds")
      on.exit(unlink(tmp))
      obj$save_object(tmp)
      gd_push(tmp, remote_path)
    } else {
      gd_write_rds(obj, remote_path)
    }
    TRUE
  }, error = function(e) {
    warning("Google Drive upload failed: ", remote_path, ": ", conditionMessage(e), call. = FALSE)
    FALSE
  })
  if (!ok) gd_failed <<- c(gd_failed, remote_path)
  invisible(ok)
}

# A cmdstanr fit with its draws read in, so saveRDS() of a list of fits keeps
# them (what $save_object() does for one fit)
gd_load_cmdstan <- function(fit) {
  fit$draws()
  try(fit$sampler_diagnostics(), silent = TRUE)
  try(fit$init(), silent = TRUE)
  fit
}

# Stop if any upload this session failed, naming them
gd_report_failures <- function() {
  if (length(gd_failed)) {
    stop(length(gd_failed), " Google Drive upload(s) failed; the CSVs were written, the fits were not uploaded:\n  ",
         paste(gd_failed, collapse = "\n  "), call. = FALSE)
  }
  invisible(TRUE)
}

# ---- Internal helpers --------------------------------------------------------

is_root <- function(folder) folder %in% c("", ".", "~", "~/", "/")

# Resolve a folder path to exactly one Drive folder
gd_folder <- function(folder) {
  if (is_root(folder)) {
    return(drive_get("~/"))
  }
  d <- drive_get(sub("/?$", "/", folder)) # trailing "/" = must be a folder
  if (nrow(d) != 1) {
    stop(sprintf("Expected 1 folder at '%s', found %d", folder, nrow(d)))
  }
  d
}

# Get a folder, creating it if it doesn't exist (parent must already exist)
gd_ensure_folder <- function(folder) {
  if (is_root(folder)) {
    return(drive_get("~/"))
  }
  d <- drive_get(sub("/?$", "/", folder))
  if (nrow(d) == 0) {
    d <- drive_mkdir(basename(folder), path = gd_folder(dirname(folder)))
  }
  if (nrow(d) != 1) {
    stop(sprintf("Expected 1 folder at '%s', found %d", folder, nrow(d)))
  }
  d
}

# ---- Helpers -----------------------------------------------------------------

# List contents of a Drive folder ("" = My Drive root)
gd_list <- function(folder = "") {
  drive_ls(gd_folder(folder))
}

# Pull one file from Drive to a local path
gd_pull <- function(
  remote_path,
  local_path = basename(remote_path),
  overwrite = TRUE
) {
  f <- drive_get(remote_path)
  if (nrow(f) != 1) {
    stop(sprintf("Expected 1 file at '%s', found %d", remote_path, nrow(f)))
  }
  dir.create(dirname(local_path), recursive = TRUE, showWarnings = FALSE)
  drive_download(f, path = local_path, overwrite = overwrite)
  invisible(local_path)
}

# Push one local file to Drive. drive_put() updates the file if it already
# exists at that path, so this won't create duplicates.
gd_push <- function(local_path, remote_path = basename(local_path)) {
  drive_put(
    media = local_path,
    path = gd_folder(dirname(remote_path)),
    name = basename(remote_path)
  )
  invisible(remote_path)
}

# Pull every file in a Drive folder (non-recursive) to a local folder
gd_pull_folder <- function(
  remote_folder,
  local_folder = basename(remote_folder)
) {
  files <- drive_ls(gd_folder(remote_folder))
  files <- files[!is_folder(files), ]
  dir.create(local_folder, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(files))) {
    drive_download(
      files[i, ],
      path = file.path(local_folder, files$name[i]),
      overwrite = TRUE
    )
  }
  invisible(file.path(local_folder, files$name))
}

# Push every file in a local folder to a Drive folder (creates it if needed)
gd_push_folder <- function(
  local_folder,
  remote_folder = basename(local_folder)
) {
  target <- gd_ensure_folder(remote_folder)
  for (f in list.files(local_folder, full.names = TRUE)) {
    if (!dir.exists(f)) drive_put(media = f, path = target, name = basename(f))
  }
}

# ---- Read/write straight into R (no manual temp files) -----------------------
gd_read_csv <- function(remote_path, ...) {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp))
  gd_pull(remote_path, tmp)
  read.csv(tmp, ...)
}

gd_write_csv <- function(df, remote_path, ...) {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp))
  write.csv(df, tmp, row.names = FALSE, ...)
  gd_push(tmp, remote_path)
}

gd_read_rds <- function(remote_path) {
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp))
  gd_pull(remote_path, tmp)
  readRDS(tmp)
}

gd_write_rds <- function(obj, remote_path) {
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp))
  saveRDS(obj, tmp)
  gd_push(tmp, remote_path)
}

# Download all .rds files in a Drive folder to a local folder
gd_pull_rds_folder <- function(
  remote_folder,
  local_folder = basename(remote_folder)
) {
  files <- drive_ls(gd_folder(remote_folder), pattern = "\\.rds$")
  dir.create(local_folder, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(files))) {
    drive_download(
      files[i, ],
      path = file.path(local_folder, files$name[i]),
      overwrite = TRUE
    )
  }
  invisible(file.path(local_folder, files$name))
}

# Read all .rds files in a Drive folder into a named list
gd_read_rds_folder <- function(remote_folder) {
  files <- drive_ls(gd_folder(remote_folder), pattern = "\\.rds$")
  out <- lapply(seq_len(nrow(files)), function(i) {
    tmp <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp))
    drive_download(files[i, ], path = tmp, overwrite = TRUE)
    readRDS(tmp)
  })
  names(out) <- sub("\\.rds$", "", files$name)
  out
}
