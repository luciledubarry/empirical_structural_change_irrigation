# ////////////////////////////////////////////////////////////////////////
# Prepare weather data (SAFRAN) for regression controls
# ////////////////////////////////////////////////////////////////////////

here::i_am("R/01_preparation/prepare_weather_data.R")

library(dplyr); library(stringr); library(readr); library(purrr); library(here)
library(lubridate); library(sf); library(tidyr)
conflicted::conflicts_prefer(lubridate::year)
conflicted::conflicts_prefer(lubridate::month)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ----- BUILD Weather controls ---------------------------------
## ---- Import and merge METEO FRANCE - SAFRAN datasets --------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

years_panel <- c(1968, 1975, 1982, 1990, 1999, 2006, 2011, 2016, 2022)
paths <- here("data", "raw", "SAFRAN", paste0("QUOT_SIM2_", years_panel, ".csv"))

df_weather <- map_dfr(
  paths, 
  ~ read_csv2(.x, 
              col_types = cols(.default = col_character()), # enregistre les colonnes en texte
              show_col_types = FALSE)
  ) |> 
  type_convert(
    locale = locale(decimal_mark = ",", grouping_mark = ".") # reconvertit les nombres
  )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Reduce the size of the dataset -------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### ---- Compute aggregated variables --------------------------

df_weather_agg <- df_weather |>
  mutate(
    date_reelle = ymd(DATE),
    annee = year(date_reelle),
    mois = month(date_reelle)
  ) |>
  group_by(LAMBX, LAMBY, annee, mois) |>
  summarise(
    precip_cumul = sum(as.numeric(PRELIQ), na.rm = TRUE),
    precip_av_day = mean(as.numeric(PRELIQ), na.rm = TRUE),
    drainage_cumul = sum(as.numeric(DRAINC), na.rm = TRUE),
    swi_mean = mean(as.numeric(SWI), na.rm = TRUE), # en %
    .groups = "drop"
  )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Merge spatial data -------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Extract unique points in FAO data (Lambert II étendu - EPSG 27572) 
points_uniques <- df_weather_agg |>
  distinct(LAMBX, LAMBY) |>
  mutate(
    # Conversion des hectomètres (hm) en mètres (m)
    X_m = LAMBX * 100,
    Y_m = LAMBY * 100
  ) |>
  st_as_sf(coords = c("X_m", "Y_m"), crs = 27572, remove = FALSE)

# Load zonal-map (IGN: Lambert 93 - EPSG 2154)
zonal_map <- st_read(here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)
# Tranform Lambert II into Lambert 93
points_uniques <- st_transform(points_uniques, st_crs(zonal_map))
# Find the closest spatial point
index_proches <- st_nearest_feature(zonal_map, points_uniques)

# Merge both spatial data
dico_spatial <- zonal_map |>
  select(zone_stable) |>
  # st_join trouve le point_unique le plus proche pour chaque polygone zonal_map
  st_join(points_uniques, join = st_nearest_feature) |>
  st_drop_geometry() |>
  distinct(zone_stable, LAMBX, LAMBY)

# Add the variable stable_zone to the weather data
df_weather_agg <- df_weather_agg |>
  inner_join(
    dico_spatial, 
    by = c("LAMBX", "LAMBY"),
    relationship = "many-to-many"
    )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Compute variables --------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1. Compute the mean of variables in each stable zone
df_weather_zone <- df_weather_agg |>
  group_by(zone_stable, annee, mois) |>
  summarise(
    precip_cumul = mean(precip_cumul, na.rm = TRUE),
    precip_av_day = mean(precip_av_day, na.rm = TRUE),
    drainage_cumul = mean(drainage_cumul, na.rm = TRUE),
    swi_mean = mean(swi_mean, na.rm = TRUE),
    .groups = "drop"
  )

# 2. Compute the sum/mean for the year
df_annual <- df_weather_zone |>
  group_by(zone_stable, annee) |>
  summarise(
    precip_cumul_year = sum(precip_cumul, na.rm = TRUE),
    precip_av_day_year = mean(precip_av_day, na.rm = TRUE),
    drainage_cumul_year = sum(drainage_cumul, na.rm = TRUE),
    swi_mean_year = mean(swi_mean, na.rm = TRUE),
    .groups = "drop"
  )

# 3. Compute the sum/mean for the agricultural season (from April to September)
df_season <- df_weather_zone |>
  filter(mois >= 4 & mois <= 9) |> # April = 4; September = 9 (included)
  group_by(zone_stable, annee) |>
  summarise(
    precip_cumul_season = sum(precip_cumul, na.rm = TRUE),
    precip_mean_jour_season = mean(precip_av_day, na.rm = TRUE),
    drainage_cumul_season = sum(drainage_cumul, na.rm = TRUE),
    swi_mean_season = mean(swi_mean, na.rm = TRUE),
    .groups = "drop"
  )

# df_monthly_wide <- df_weather_zone |>
#   pivot_wider(
#     names_from = mois,
#     values_from = c(precip_cumul, precip_av_day, drainage_cumul, swi_mean),
#     names_prefix = "month_"
#   )

# Merge into one panel
df_weather_panel <- df_annual |>
  left_join(df_season, by = c("zone_stable", "annee"))
  # left_join(df_monthly_wide, by = c("zone_stable", "annee"))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ----- SAVE Weather controls ----------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(df_weather_panel, here("data", "processed", "weather_controls.rds"))
cat("SAVED: df_weather_panel with annual and seasonal weather variables")
