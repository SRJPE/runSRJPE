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
# scripts/export/09_check_fits.R      (new, 18 Nov 2026)
#
# Run first in the export tier. Checks that the fit files in results/ are the
# ones the current forecast inputs were made from, so a wrong or stale copy (for example
# downloaded from Google Drive) stops here instead of silently giving different
# numbers downstream.
#
# Reference checksums: data/survival/fit_checksums.csv (in git).
#   - If it does not exist, this script writes it from the fits present now
#     (do this once, on the machine with the production fits).
#   - After a deliberate refit (03 or 07), delete it and run this again to
#     record the new fits; commit it with the new forecast inputs (step 19).
#
# About a minute (md5 of the 6.5 GB telemetry fit).
# ============================================================

library(tidyverse)
library(here)

# TODO (Google Drive): download the telemetry and CWT gamma fits into results/survival/ from the WY 2027 model fits Google Drive here, before reading it.
ref_file <- here("data", "survival", "fit_checksums.csv")
fits <- tribble(
  ~fit,           ~file,                                                    ~used_by,
  "telemetry",    "fit_CovIndCont_studymonth_ncRE_KLdelta_MaxFlow_FL.Rdata", "10, 11",
  "cwt_gamma_G1", "fit_CWT_gamma_G1.Rdata",                                 "13"
) |>
  mutate(path = here("results", "survival", file), present = file.exists(path))

if (!all(fits$present)) {
  print(select(filter(fits, !present), fit, file, used_by))
  stop("Fit files missing from results/survival/ (above). Download them from the WY 2027 model fits Google Drive.")
}

cat("Checksumming fits...\n")
now <- fits |> mutate(bytes = file.size(path), md5 = unname(tools::md5sum(path)))

if (!file.exists(ref_file)) {
  write_csv(select(now, fit, file, bytes, md5), ref_file)
  cat("No reference yet: wrote", ref_file, "from the fits present now. Commit it.\n")
} else {
  ref <- read_csv(ref_file, show_col_types = FALSE)
  cmp <- now |>
    left_join(select(ref, fit, md5_ref = md5), by = "fit") |>
    mutate(match = !is.na(md5_ref) & md5 == md5_ref)
  print(select(cmp, fit, file, match) |> as.data.frame(), right = FALSE, row.names = FALSE)
  if (!all(cmp$match))
    stop("Fit file(s) differ from data/fit_checksums.csv. Wrong download, or a refit: ",
         "if you refit on purpose, delete data/fit_checksums.csv and run this again.")
  cat("Fits match data/fit_checksums.csv.\n")
}
