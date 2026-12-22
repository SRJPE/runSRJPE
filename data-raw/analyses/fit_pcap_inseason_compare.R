library(tidyverse)
library(SRJPEdata)
library(SRJPEmodel)

# WinBUGS folder: WINBUGS_DIR in ~/.Renviron, or data-raw/WinBUGS14 (see Setup in README.md)
winbugs_dir <- normalizePath(Sys.getenv("WINBUGS_DIR", unset = here::here("data-raw", "WinBUGS14")), winslash = "/")

some_catch <- SRJPEdata::weekly_juvenile_abundance_catch_data |>
  filter(!(site == "ubc" & run_year == 2026 & week %in% 3:44))

some_efficiency <- SRJPEdata::weekly_juvenile_abundance_efficiency_data |>
  filter(!(site == "ubc" & run_year == 2026 & week %in% 3:44))

no_efficiency <- SRJPEdata::weekly_juvenile_abundance_efficiency_data |> 
  filter(!(site == "ubc" & run_year == 2026))

# some catch, some pcap --------------------------------------------------
pcap_inputs_1 <- prepare_pCap_inputs(model_type = "all_sites",
                                   input_catch_data = some_catch,
                                   input_efficiency_data = some_efficiency)
pcap_1 <- fit_pCap_model(pcap_inputs_1)

abundance_inputs_1 <- prepare_abundance_inputs(site = "ubc",
run_year = 2026,
pCap_model_type = "all_sites",
pCap_model_object = pcap_1,
input_catch_data = some_catch,
input_efficiency_data = some_efficiency)

abundance_1 <- fit_abundance_model_BUGS(abundance_inputs_1, winbugs_dir)

# some catch, no pcap ----------------------------------------------------
pcap_inputs_2 <- prepare_pCap_inputs(model_type = "all_sites",
                                   input_catch_data = some_catch,
                                   input_efficiency_data = no_efficiency)
pcap_2 <- fit_pCap_model(pcap_inputs_2)

abundance_inputs_2 <- prepare_abundance_inputs(site = "ubc",
run_year = 2026,
pCap_model_type = "all_sites",
pCap_model_object = pcap_2,
input_catch_data = some_catch,
input_efficiency_data = no_efficiency)

abundance_2 <- fit_abundance_model_BUGS(abundance_inputs_2, winbugs_dir)


# all catch, all pcap ----------------------------------------------------
pcap_inputs_3 <- prepare_pCap_inputs(model_type = "all_sites")
pcap_3 <- fit_pCap_model(pcap_inputs_3)

abundance_inputs_3 <- prepare_abundance_inputs(site = "ubc",
run_year = 2026,
pCap_model_type = "all_sites",
pCap_model_object = pcap_3)

abundance_3 <- fit_abundance_model_BUGS(abundance_inputs_3, winbugs_dir)


# compare ----------------------------------------------------------------

# compare ----------------------------------------------------------------
scenarios <- c("some catch, some trials", "some catch, no trials", "all catch, all trials (truth)")

# pcap 1-3, abundance 1-3 are stored in liz's OneDrive folder pcap_compare_10-28-2026
estimates <- bind_rows(
  extract_abundance_estimates(abundance_inputs_1, abundance_1) |> mutate(scenario = scenarios[1]),
  extract_abundance_estimates(abundance_inputs_2, abundance_2) |> mutate(scenario = scenarios[2]),
  extract_abundance_estimates(abundance_inputs_3, abundance_3) |> mutate(scenario = scenarios[3])
) |>
  filter(parameter %in% c("pCap_U", "N"),
         statistic %in% c("mean", "50", "2.5", "97.5")) |>
  pivot_wider(names_from = statistic, values_from = value) |>
  rename(median = `50`, lcl = `2.5`, ucl = `97.5`)

# keep only weeks fit in all three scenarios
common_weeks <- Reduce(intersect, list(abundance_inputs_1$weeks_fit,
                                       abundance_inputs_2$weeks_fit,
                                       abundance_inputs_3$weeks_fit))

# mark which weeks had a mark-recap trial
mark_recap_weeks <- bind_rows(
  abundance_inputs_1$lp_data |> mutate(scenario = scenarios[1]),
  abundance_inputs_2$lp_data |> mutate(scenario = scenarios[2]),
  abundance_inputs_3$lp_data |> mutate(scenario = scenarios[3])
) |>
  filter(efficiency_trial) |>
  distinct(scenario, week_fit = week) |>
  mutate(mark_recap = TRUE)

estimates <- estimates |>
  left_join(mark_recap_weeks, by = c("scenario", "week_fit")) |>
  mutate(mark_recap = replace_na(mark_recap, FALSE)) |> 
  filter(week_fit %in% common_weeks) |>
  mutate(scenario = factor(scenario, levels = scenarios),
         week_fit = factor(week_fit, levels = common_weeks))

plot_compare <- function(param, y_lab) {
  estimates |>
    filter(parameter == param) |>
    ggplot(aes(x = week_fit, color = scenario, group = scenario)) +
    geom_pointrange(aes(y = median, ymin = lcl, ymax = ucl, shape = mark_recap),
                    position = position_dodge(width = 0.6), size = 0.5) +
    geom_point(aes(y = mean), shape = 4, size = 4, position = position_dodge(width = 0.6)) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                       labels = c(`TRUE` = "mark-recap trial", `FALSE` = "no trial (predicted pCap)"),
                       name = NULL) +
    labs(x = "Week", y = y_lab,
         title = paste0("ubc run year 2026: ", y_lab),
         subtitle = "point = median (filled = mark-recap trial), x = mean, bars = 95% CI") +
    theme_minimal() +
    theme(legend.position = "bottom", legend.box = "vertical")
}

pcap_plot <- plot_compare("pCap_U", "Weekly pCap")
weekly_n_plot <- plot_compare("N", "Weekly abundance (N)")
