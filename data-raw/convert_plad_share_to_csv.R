# convert_plad_share_to_csv.R
# -----------------------------------------------------------------------------
# One-off: converts PLAD's spring-run share draws (June 2026 release) from R's
# format to CSV so they can be kept in git.
#
# Reads:  data/plad/<site>/propSR_<year>.gz, as delivered by PLAD: a gzipped
#         .rds array [31 weeks x 3000 draws x 3 life stages]
#         (PrSRtotal, PrSRfry, PrSRsmolt), with the Julian weeks as row names.
# Writes: data/plad/<site>/propSR_<year>.csv.gz, long format, one row per
#         week and draw: week, draw, PrSRtotal. Rows are in the array's order
#         (weeks 45-53, 1-22 within each draw), which read_plad_share() in
#         scripts/shared_functions.R relies on.
#
# Only PrSRtotal (fry + smolt) is kept: it is the only stage V1 reads. Only
# the sites V1 reads are converted (see data/data.md). The delivered .gz files
# are git-ignored; they are on the WY 2027 Google Drive.
#
# Run from the repo root. It checks that every converted file reads back
# equal to the original, to a relative error of 1e-14 at most.
# -----------------------------------------------------------------------------

library(here)
source(here("scripts", "shared_functions.R")) # read_plad_share()

plad_dir <- here("data", "plad")

# The trap folders V1 reads: forecast and in-season (ubc, mill creek,
# deer creek, okie dam = Butte Creek, hallwood, the three Feather River LFC
# riffles) and stock-recruit step 01 (the same, plus knights landing).
v1_sites <- c("ubc", "mill creek", "deer creek", "okie dam", "hallwood",
              "eye riffle", "steep riffle", "gateway riffle", "knights landing")

convert_one <- function(from) {
  shares <- readRDS(from)
  stopifnot(length(dim(shares)) == 3, "PrSRtotal" %in% dimnames(shares)[[3]])
  weeks <- as.integer(rownames(shares))
  stopifnot(!anyNA(weeks))
  total <- shares[, , "PrSRtotal"]
  out <- tibble(
    week = rep(weeks, times = ncol(total)),
    draw = rep(seq_len(ncol(total)), each = nrow(total)),
    PrSRtotal = as.vector(total)
  )
  to <- sub("[.]gz$", ".csv.gz", from)
  write_csv(out, to)

  # A CSV round trip is not always bit-exact: R's decimal parsers are not
  # exact on every platform (e.g. Apple silicon), so a value can come back a
  # few units in the last place off (relative error around 1e-16).
  back <- read_plad_share(to)
  rel_off <- abs(unname(back) - unname(total)) / pmax(abs(unname(total)), 1e-300)
  if (!identical(dim(back), dim(total)) || !identical(as.integer(rownames(back)), weeks) ||
      max(rel_off) > 1e-14) {
    stop("Converted file does not match the original: ", to)
  }
  tibble(site = basename(dirname(from)), file = basename(to), n_weeks = nrow(total),
         n_draws = ncol(total), bytes = file.size(to), max_rel_off = max(rel_off))
}

files <- unlist(lapply(v1_sites, \(site) {
  list.files(file.path(plad_dir, site), "^propSR_[0-9]{4}[.]gz$", full.names = TRUE)
}))
converted <- bind_rows(lapply(files, convert_one))

print(converted |> group_by(site) |> summarise(files = n(), MB = round(sum(bytes) / 1e6, 1)), n = Inf)
message("Converted ", nrow(converted), " files; largest relative difference ",
        signif(max(converted$max_rel_off), 2), "; largest file ",
        round(max(converted$bytes) / 1e6, 2), " MB; total ",
        round(sum(converted$bytes) / 1e6, 1), " MB.")
