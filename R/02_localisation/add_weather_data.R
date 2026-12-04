# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Add weather data in panel_loc -------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

here::i_am("R/02_localisation/add_weather_data.R")
library(dplyr); library(here)

# Import processed data
weather_controls <- readRDS(here::here("data", "working", "weather_controls.rds"))

# With excluded major cities and DOM-TOM
panel_loc <- readRDS(here::here("data", "processed", "panel_loc_constant_tier.rds"))

# No exclusion
panel_all <- readRDS(here::here("data", "processed", "panel_all_constant_tier.rds"))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Merge tables ------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

panel_loc <- panel_loc |>
  left_join(weather_controls, by = c("zone_stable", "annee"))

panel_all <- panel_all |>
  left_join(weather_controls, by = c("zone_stable", "annee"))
cat("Add weather data per year and season!")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Save --------------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

dir_processed <- here::here("data", "processed")

saveRDS(panel_loc, file.path(dir_processed, "panel_loc_constant_tier.rds"))
cat("SAVING : panel with localisation - constant tier\n")

saveRDS(panel_all, file.path(dir_processed, "panel_all_constant_tier.rds"))
cat("SAVING : panel with localisation - constant tier\n")
