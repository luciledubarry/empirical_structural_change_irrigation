# =============================================================
# prelev_data.R — Prélèvements agrégés par zones stables
# =============================================================

setwd("C:/Users/emili/Desktop/Thèse/Chap1/R_clean")

library(dplyr); library(readr); library(data.table); library(lubridate)
conflicted::conflicts_prefer(lubridate::year)
source("utils_shared.R")

DATA_DIR  <- "raw_data/"
annees_obs <- c(1968, 1970, 1975, 1979, 1982, 1988, 1990, 1999,
                2000, 2006, 2010, 2011, 2016, 2020, 2022)

# ---- Zones stables ------------------------------------------

table_zone <- readRDS("correspondance_longue.rds")

# ---- Prélèvements -------------------------------------------

mapping_insee_prelev <- c(
  "91222" = "91390", "27416" = "27198",
  "77028" = "77433", "27270" = "27070", "27491" = "27198"
)

df_prelev <- read_csv(paste0(DATA_DIR, "prelevements.csv"),
                      na = c("", "NA", "null"),
                      show_col_types = FALSE,
                      locale = locale(encoding = "UTF-8")) |>
  process_exploitation_dates() |>
  remove_insee_codes() |>
  mutate(`Code INSEE` = ifelse(
    `Code INSEE` %in% names(mapping_insee_prelev),
    mapping_insee_prelev[`Code INSEE`],
    `Code INSEE`
  ))

# ---- Agrégation commune × année ----------------------------

com_treated <- aggregate_water_data(df_prelev, annees_obs)
saveRDS(com_treated, "com_treated_raw.rds")
# ---- Agrégation zones stables × année ----------------------

com_treated_panel <- aggregate_water_to_zones(com_treated, table_zone, annees_obs)

# --- Rename ANNREF and zone_id ----
com_treated_panel <- com_treated_panel |>
  rename(annee = ANNREF) 

com_treated_panel <- com_treated_panel |>
  rename(zone_stable = zone_id) 

# -- remove insee code ----

saveRDS(com_treated_panel, "prelev_zone_stable_1968_2022.rds")
