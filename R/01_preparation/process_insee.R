# =============================================================
# Pipeline to process: Socioeconomic data (INSEE)
# =============================================================
  
here::i_am("R/01_preparation/process_insee.R")
library(dplyr); library(readxl); library(readr); library(tidyverse); library(purrr); library(conflicted); library(janitor)

conflict_prefer("first", "dplyr")
conflict_prefer("filter", "dplyr")

source(here::here("R", "01_preparation", "functions_to_process.R"))
source(here::here("R", "general_functions.R"))

# ---- Parameters ---------------------------------------------
DATA_DIR     <- "data/raw/"
YEARS        <- c(1968, 1975, 1982, 1990, 1999, 2006, 2011, 2016, 2022)

# =============================================================
# 1. Import with cleaning
# =============================================================

# ---- Labor data ---------------------------------------------
data_labor <- import_and_clean_insee(
  file_name  = "pop-act2554-empl-sa-sexe-cd-6822.xlsx",
  years      = YEARS,
  skip_lines = 14
)

# ---- Population data ---------------------------------------
meta_pop <- c("geographie", "stabilite", "libelle", "region", "departement", "commune")

data_pop <- import_and_clean_insee(
  file_name     = "pop-sexe-age-quinquennal6822.xlsx",
  years         = YEARS,
  skip_lines    = 12,
  meta_patterns = meta_pop
)

# ---- Education --------------------------------------------
years_educ        <- c(1968, 1975, 1982, 1990, 1999, 2006, 2011, 2022)

data_educ <- import_and_clean_insee(
  file_name  = "pop-16ans-dipl6822.xlsx",
  years      = years_educ,
  skip_lines = 15
)

# Remove specific areas: DOM-TOM, Corse and major cities
#data_labor <- map(data_labor, remove_areas) 
#data_pop   <- map(data_pop, remove_areas)
#data_educ  <- map(data_educ, remove_areas)

cat("IMPORT and CLEAN : Population, labor and education data from INSEE\n")

# =============================================================
# 2. Create a panel structure: merge by stable zone
# =============================================================

table_zone <- readRDS(here::here("data", "working", "correspondance_longue.rds"))

cols_meta <- c("region_en_geographie_courante", "departement_en_geographie_courante", 
               "commune_en_geographie_courante", "indicateur_de_stabilite_de_la_commune",
               "departement_en_geographie_2024", "libelle_de_commune", "COM")

cols_exclure <- c(cols_meta, "annee", "zone_stable")

# Format numérique
data_labor <- map(data_labor, ~ .x |> mutate(across(!all_of(cols_meta), as.numeric)))
data_pop   <- map(data_pop,   ~ .x |> mutate(across(!all_of(cols_meta), as.numeric)))
data_educ  <- map(data_educ,  ~ .x |> mutate(across(!all_of(cols_meta), as.numeric)))

# Grouping arrondissements of Paris (with COM = 75056 as in table_zone)
data_labor <- aggregate_paris_in_list(data_labor, cols_meta)
data_pop   <- aggregate_paris_in_list(data_pop,   cols_meta)
data_educ  <- aggregate_paris_in_list(data_educ,  cols_meta)

# Apply merging function
df_labor_agrege <- merge_stable_zones(data_labor, table_zone, cols_exclure)
df_pop_agrege   <- merge_stable_zones(data_pop,   table_zone, cols_exclure)
df_educ_agrege  <- merge_stable_zones(data_educ,  table_zone, cols_exclure)

# Final merging
df_insee <- df_labor_agrege |>
  full_join(df_pop_agrege,   by = c("annee", "zone_stable")) |>
  full_join(df_educ_agrege,  by = c("annee", "zone_stable")) |>
  mutate(dummy_paris = if_else(zone_stable == "75056", 1, 0))

cat("MERGING by stable geographic zones population, labor and education data\n")

# ---- ADDING COLUMS -----------------------------

df_insee <- df_insee |>
  mutate(
    agriculture_total = agriculture_hommes + agriculture_femmes,
    industrie_total   = industrie_hommes   + industrie_femmes,
    BTP_total         = batiment_et_travaux_publics_hommes + batiment_et_travaux_publics_femmes,
    tertiaire_total   = tertiaire_hommes   + tertiaire_femmes,
    emploi_total      = agriculture_total  + industrie_total + BTP_total + tertiaire_total
  )

# =============================================================
# 3. Save processed files
# =============================================================

dir_processed <- here::here("data", "processed")

write_rds(df_labor_agrege,  file.path(dir_processed, "df_labor_agrege.rds"))
write_rds(df_pop_agrege,    file.path(dir_processed, "df_pop_agrege.rds"))
write_rds(df_educ_agrege,   file.path(dir_processed, "df_educ_agrege.rds"))

write_rds(df_insee, file.path(dir_processed, "df_insee.rds"))
write_csv(df_insee, file.path(dir_processed, "df_insee_13_05_26.csv"))

cat("SAVING : full INSEE table\n")

