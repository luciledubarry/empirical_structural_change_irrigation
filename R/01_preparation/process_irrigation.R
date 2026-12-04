# =============================================================
# Pipeline to process: Irrigation data (prélèvements BNPE) 
# =============================================================

here::i_am("R/01_preparation/process_irrigation.R")
library(dplyr); library(readr); library(data.table); library(lubridate); library(conflicted)
conflicts_prefer(lubridate::year)
conflicts_prefer(dplyr::filter)

source(here::here("R", "01_preparation", "functions_to_process.R"))
source(here::here("R", "general_functions.R"))

# ---- Parameters ---------------------------------------------
DATA_DIR  <- "data/raw/"
YEARS     <- c(1968, 1970, 1975, 1979, 1982, 1988, 1990, 1999,
                2000, 2006, 2010, 2011, 2016, 2020, 2022)

# =============================================================
# 1. Import with cleaning functions
# =============================================================

# ---- Zones stables ------------------------------------------
table_zone <- readRDS(here::here("data", "working", "correspondance_longue.rds"))

# ---- Prélèvements -------------------------------------------
mapping_insee_prelev <- c(
  "91222" = "91390", "27416" = "27198",
  "77028" = "77433", "27270" = "27070", "27491" = "27198"
)

df_prelev <- read_csv(paste0(DATA_DIR, "prelevements.csv"),
                      na = c("", "NA", "null"),
                      show_col_types = FALSE,
                      locale = locale(encoding = "UTF-8")) |>
  clean_exploitation_dates() |>
  #remove_areas() |>
  mutate(`Code INSEE` = ifelse(
    `Code INSEE` %in% names(mapping_insee_prelev),
    mapping_insee_prelev[`Code INSEE`],
    `Code INSEE`
  ))

# =============================================================
# 2. Create stable geographic zones and sum data
# =============================================================

# ---- Agrégation commune × année ----------------------------

com_treated <- aggregate_water_data(df_prelev, YEARS)

dir_working <- here::here("data", "working")
dir.create(dir_working, recursive = TRUE, showWarnings = FALSE)
write_rds(com_treated, file.path(dir_working, "com_treated_raw.rds"))

# ---- Agrégation zones stables × année ----------------------

com_treated_panel <- aggregate_water_to_zones(com_treated, table_zone, YEARS)

# --- Rename zone_id ----

com_treated_panel <- com_treated_panel |>
  rename(zone_stable = zone_id) 

# =============================================================
# 3. Save
# =============================================================

dir_working <- here::here("data", "working")
write_rds(com_treated_panel, file.path(dir_working, "prelev_zone_stable_1968_2022.rds"))

cat("SAVING : Irrigation table\n")
