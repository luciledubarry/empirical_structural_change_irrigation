# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Administrative borders of French municipalities: Build stable zones ----------
#                                                + Compute distance rings
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1st approach: Tiers are constant across years (based on 1968 or 2022 population)
# Therefore, catchment areas and distance rings do not change across years. 

here::i_am("R/02_localisation/build_panel_loc_constant.R")

library(sf); library(dplyr); library(tidyr); library(conflicted)

conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::first)
conflicts_prefer(dplyr::rename_with)
conflicts_prefer(tidylog::ungroup)
source(here::here("R", "general_functions.R"))
source(here::here("R", "02_localisation", "functions_loc_constant.R"))


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## IGN data ---------------------------------------------------
### Merge municipalities in IGN data --------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Import IGN shapefile at the municipality level
# Data: IGN - ADMIN-EXPRESS-COG - 2022 -> COMMUNE.shp

raw_map <- st_read(here::here("data", "raw", "IGN-ADMIN-EXPRESS-2022-COMMUNE", "COMMUNE.shp"))
head(raw_map)

# Merge areas by stable geographic zones
table_zone <- readRDS(here::here("data", "working", "correspondance_longue.rds"))

zonal_map <- merge_stable_zones_sf(
  map_sf = raw_map, 
  yr = 2022, 
  corresp_longue = table_zone
)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Define urban network ---------------------------------------
### Add city tiers for 1968 and 2022 --------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

panel <- readRDS(here::here("data", "processed", "panel_insee_bnpe.rds")) 

# Define tiers for 2022 and 1968 population
tiers_1968 <- get_tiers_for_year(panel, 1968)
tiers_2022 <- get_tiers_for_year(panel, 2022)

# Add tiers and population
zonal_map <- zonal_map |>
  left_join(tiers_1968, by = "zone_stable") |>
  left_join(tiers_2022, by = "zone_stable")

# Compute surface (in km2) and density
zonal_map <- zonal_map |>
  mutate(
    surf_m2 = st_area(geometry),
    surf_km2 = as.numeric(surf_m2) / 1000000,
    density_1968 = population_totale_1968 / surf_km2,
    density_2022 = population_totale_2022 / surf_km2
  )

# Attention: la population provient de l'INSEE (dataset panel), un peu différente de celle de l'IGN (dataset raw_map)
# population seulement de la commune, pas de l'aire urbaine !!


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Compute distance to tiers ---------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

base_tiers <- c("tier1", "tier2", "tier3")
tiers_list_1968 <- paste0(base_tiers, "_1968")
tiers_list_2022 <- paste0(base_tiers, "_2022")
all_tiers <- c(tiers_list_1968, tiers_list_2022)

# Define population thresholds for cumulative tiers
pop_thresholds <- c(5000, 10000, 20000, 50000, 100000, 250000, 300000, 500000, 800000, 1000000)

# Define distance rings (in m) for catchment areas
#distance_rings <- list(ring1 = 20000, ring2 = 60000, ring3 = 150000)

zonal_map <- zonal_map |>
  
  # Distance (in km) to the nearest tier
  distance_to_nearest_tier(tiers_list = all_tiers) |>
  
  # Distance to the nearest city over a given population
  distance_to_nearest_city(pop_col = "population_totale_1968", thresholds = pop_thresholds, year_suffix = "_1968") |>
  distance_to_nearest_city(pop_col = "population_totale_2022", thresholds = pop_thresholds, year_suffix = "_2022")
  
  # Catchment areas to tiers (not used for the moment!)
  #def_catchment_area(tiers_list = all_tiers, distance_rings = distance_rings)

# Define city-region patches?


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Create panel_loc -------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Delete geometry 
zonal_df <- st_drop_geometry(zonal_map)

panel_loc <- zonal_df |> 
  left_join(
    panel |> select(annee, NB_REF, zone_stable, region, pct_communes_irr_dep, nb_points_IRR, premiere_annee_IRR,
                    dummy_paris, agriculture_share, secondary_share, tertiaire_share, 
                    agriculture_total, secondary_total, tertiaire_total, emploi_total,
                    log_employment, log_agriculture, log_industry, log_services, presence_IRR), 
    by = "zone_stable"
  )

cat("BUILT: panel with localisation\n")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Verifications ----------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1. Count of city tiers (1968 and 2022)
tier_counts <- panel_loc |> 
  filter(annee == 1968) |> 
  summarise(across(matches("tier[1-3]_(1968|2022)"), ~ sum(.x == 1, na.rm = TRUE))) |> 
  pivot_longer(cols = everything(), names_to = "Tier_Year", values_to = "Count")

cat("--- Répartition des Tiers (Comparaison 1968 vs 2022) ---\n")
print(tier_counts)

# 2. Count population thresholds (city over...)
city_counts <- panel_loc |> 
  filter(annee == 1968) |> 
  summarise(across(starts_with("city_over_"), ~ sum(.x == 1, na.rm = TRUE))) |> 
  pivot_longer(cols = everything(), names_to = "Category", values_to = "Count")

cat("--- Villes dépassant les seuils (Population 1968) ---\n")
print(city_counts)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Modifications ----------------------------------------------
### Controls (1968) -------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Controls required for examining local labor markets in France between 1968 and 2020
# Baseline controls (in the year 1968):
# - Education: % of the population with high school diploma or more
# - Age structure: ratio of the active population (15-64 years old) over retirees
# - Gender: % of women in the active population
# - Pre-shock employment baseline: sectoral employment shares in 1968

#### ---- Economic controls (1968) ----------------------------

df_controls_1968 <- panel |>
  filter(annee == 1968) |>
  select(
    zone_stable, 
    share_femmes_actifs, 
    ratio_actifs_retraites, 
    share_bac_or_more_25, 
    share_bac_or_more_16_24,
    agriculture_share,
    secondary_share,
    tertiaire_share
  ) |>
  rename_with(~ paste0(., "_1968"), .cols = -zone_stable)

panel_loc <- panel_loc |>
  left_join(df_controls_1968, by = "zone_stable")

cat("Freeze controls for 1968!")

#### ---- Weather controls ------------------------------------

weather_controls <- readRDS(here::here("data", "working", "weather_controls.rds"))
panel_loc <- panel_loc |>
  left_join(weather_controls, by = c("zone_stable", "annee"))
cat("Add weather data per year and season!")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Exclude major cities --------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Save panel before excluding major cities
dir_processed <- here::here("data", "processed")
saveRDS(panel_loc, file.path(dir_processed, "panel_all_constant_tier.rds"))
cat("SAVING : panel with cities - constant tier\n")

panel_loc <- remove_areas(panel_loc, insee_column = "zone_stable")
cat("EXCLUDED : Major cities, DOM-TOM, and Corse from the final panel\n")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Save -------------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(panel_loc, file.path(dir_processed, "panel_loc_constant_tier.rds"))
cat("SAVING : panel with localisation - constant tier\n")

dir_working <- here::here("data", "working")
saveRDS(zonal_df, file.path(dir_working, "zonal_df_constant_tier.rds"))
st_write(zonal_map, file.path(dir_working, "zonal_map_constant_tier.gpkg"), append = FALSE)
cat("SAVING : map with and without geometry - constant tier\n")
