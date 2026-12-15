# create_grunid_plad_site_lookup.R

# writes a data object, data/plad_site_lookup.csv, that maps the genetics/PLAD site codes
# (BTC, DEL, ...) to site names (battle creek, delta entry, etc.)

# uses the grunID repo for site names (grunID/R/sample-events.R (valid_locations))
# and the site names already existing in data/plad/ from the 2024/2025 run from Noble

library(here)
library(readr)

# One row per grunID code and PLAD share folder. Each column below lists its
# values in the same row order: BTC, BUT, CLR (ucc), CLR (lcc), DER, MIL, YUR,
# F61 x3 riffles, FTH_RM61 x3 riffles, F17, FTH_RM17, KNL, TIS, DEL.
lookup <- data.frame(
  genetics_code = c("BTC", "BUT", "CLR", "CLR", "DER", "MIL", "YUR",
                  "F61", "F61", "F61",
                  "FTH_RM61", "FTH_RM61", "FTH_RM61",
                  "F17", "FTH_RM17", "KNL", "TIS", "DEL"),
  genetics_location = c("Battle", "Butte", "Clear", "Clear", "Deer", "Mill", "Yuba",
                      "Feather-RM61", "Feather-RM61", "Feather-RM61",
                      "Feather-RM61", "Feather-RM61", "Feather-RM61",
                      "Feather-RM17", "Feather-RM17", "Sac-KNL", "Sac-Tisdale", "Sac-Delta Entry"),
  stream = c("battle creek", "butte creek", "clear creek", "clear creek",
             "deer creek", "mill creek", "yuba river",
             "feather river", "feather river", "feather river",
             "feather river", "feather river", "feather river",
             "feather river", "feather river",
             "sacramento river", "sacramento river", "sacramento river"),
  plad_site = c("ubc", "butte creek", "ucc", "lcc", "deer creek", "mill creek", "hallwood",
                "lfc", "lfc", "lfc",
                "lfc", "lfc", "lfc",
                NA, NA, "knights landing", "tisdale", "delta entry"),
  plad_share_folder = c("ubc", "okie dam", NA, NA, "deer creek", "mill creek", "hallwood",
                        "eye riffle", "steep riffle", "gateway riffle",
                        "eye riffle", "steep riffle", "gateway riffle",
                        NA, NA, "knights landing", NA, NA),
  notes = c("Upper Battle Creek RST",
            "PLAD share folder is named for the trap (Okie Dam)",
            "grunID has one code for both Clear Creek RSTs; upper trap RM 8.4",
            "grunID has one code for both Clear Creek RSTs; lower trap RM 1.7",
            NA,
            NA,
            "Yuba River RST at Hallwood",
            "Feather low flow channel; PLAD shares are by riffle",
            "Feather low flow channel; PLAD shares are by riffle",
            "Feather low flow channel; PLAD shares are by riffle",
            "Older code for F61",
            "Older code for F61",
            "Older code for F61",
            "Lower Feather RST (RM 17); no PLAD site",
            "Older code for F17; no PLAD site",
            "Knights Landing RM 88.5",
            "Tisdale RM 119.5",
            "Delta Entry RM 75")
)

write_csv(lookup, here("data", "genetics_plad_site_lookup.csv"), na = "")
