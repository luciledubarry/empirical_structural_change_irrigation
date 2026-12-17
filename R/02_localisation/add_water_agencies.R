# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Add water agency (SANDRE) in panel_loc and panel_all --------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Database : SANDRE "Communes administratives au 1er janvier 2025"
# Objectif : Associer chaque commune à sonagence de l'eau pour ajouter année-agence comme contrôle

here::i_am("R/02_localisation/add_water_agencies.R")
library(dplyr); library(readr); library(here)

# Import processed panels
dir_processed <- here::here("data", "processed")
panel_loc <- readRDS(file.path(dir_processed, "panel_loc_constant_tier.rds"))
panel_all <- readRDS(file.path(dir_processed, "panel_all_constant_tier.rds"))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Download & clean SANDRE commune -> water agency table -------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

url_sandre_com <- "https://api.sandre.eaufrance.fr/referentiels/v1/commune.csv"

com_sandre_raw <- read_csv2(
  url_sandre_com,
  locale = locale(encoding = "UTF-8"),
  show_col_types = FALSE
)

sandre_agence <- com_sandre_raw |>
  # Supprimer la 2e ligne d'en-tête descriptive du SANDRE
  filter(NumCircAdminBassin %in% sprintf("%02d", 1:12)) |>
  arrange(desc(StCommune == "Validé")) |>
  distinct(CdCommune, .keep_all = TRUE) |>
  mutate(
    agence_eau = case_when(
      NumCircAdminBassin == "01" ~ "Artois-Picardie",
      NumCircAdminBassin == "02" ~ "Rhin-Meuse",
      NumCircAdminBassin == "03" ~ "Seine-Normandie",
      NumCircAdminBassin == "04" ~ "Loire-Bretagne",
      NumCircAdminBassin == "05" ~ "Adour-Garonne",
      NumCircAdminBassin %in% c("06", "12") ~ "Rhone-Mediterranee-Corse",
      TRUE ~ "Outre-Mer"
    )
  ) |>
  select(zone_stable = CdCommune, code_bassin = NumCircAdminBassin, agence_eau)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Merge tables ------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Suppression préventive pour permettre de relancer le script sans doublons (.x/.y)
panel_loc <- panel_loc |>
  select(-any_of(c("code_bassin", "agence_eau"))) |>
  left_join(sandre_agence, by = "zone_stable")

panel_all <- panel_all |>
  select(-any_of(c("code_bassin", "agence_eau"))) |>
  left_join(sandre_agence, by = "zone_stable")

cat("Add water agency (SANDRE) per stable zone!\n")
cat("Missing agence_eau in panel_loc:", sum(is.na(panel_loc$agence_eau)), "\n")
cat("Missing agence_eau in panel_all:", sum(is.na(panel_all$agence_eau)), "\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Deal with missing values ------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# For stable zones without water agencies, add the water agency 
# most commun in the department. 

panel_loc |>
  filter(is.na(agence_eau)) |>
  distinct(zone_stable, DEP)

dep_agence <- panel_loc |>
  filter(!is.na(agence_eau)) |>
  count(DEP, agence_eau, code_bassin) |>
  slice_max(n, by = DEP, with_ties = FALSE) |>
  select(DEP, agence_dep = agence_eau, bassin_dep = code_bassin)

panel_loc <- panel_loc |>
  left_join(dep_agence, by = "DEP") |>
  mutate(
    agence_eau  = coalesce(agence_eau, agence_dep),
    code_bassin = coalesce(code_bassin, bassin_dep)
  ) |>
  select(-agence_dep, -bassin_dep)

panel_all <- panel_all |>
  left_join(dep_agence, by = "DEP") |>
  mutate(
    agence_eau  = coalesce(agence_eau, agence_dep),
    code_bassin = coalesce(code_bassin, bassin_dep)
  ) |>
  select(-agence_dep, -bassin_dep)

cat("Missing agence_eau in panel_loc:", sum(is.na(panel_loc$agence_eau)), "\n")
cat("Missing agence_eau in panel_all:", sum(is.na(panel_all$agence_eau)), "\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Save -------------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(panel_loc, file.path(dir_processed, "panel_loc_constant_tier.rds"))
cat("SAVING : panel_loc with water agency\n")

saveRDS(panel_all, file.path(dir_processed, "panel_all_constant_tier.rds"))
cat("SAVING : panel_all with water agency\n")