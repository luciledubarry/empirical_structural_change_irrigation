# =============================================================
# Administrative borders of French municipalities: Build stable zones
#                                                + Compute distance rings
# =============================================================

here::i_am("R/OLD/changing/borders_cities_change.R")

library(sf); library(dplyr); library(tidyr); library(conflicted)

conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::first)
conflicts_prefer(tidylog::ungroup)
source(here::here("R", "OLD", "changing", "functions_loc_change.R"))

# ---- Import IGN shapefile at the municipality level ---------
# Data: IGN - ADMIN-EXPRESS-COG - 2022 -> COMMUNE.shp

raw_map <- st_read(here::here("data", "raw", "IGN-ADMIN-EXPRESS-2022-COMMUNE", "COMMUNE.shp"))
head(raw_map)

# =============================================================
# Build panel with localisation data at the stable zone level
# =============================================================

# ---- Merge by stable zone -----------------------------------
table_zone <- readRDS(here::here("data", "working", "correspondance_longue.rds"))

zonal_map <- merge_stable_zones_sf(raw_map, yr = 2022, table_zone) |>
  # Compute surface (in km2)
  mutate(
    surf_m2 = st_area(geometry),
    surf_km2 = as.numeric(surf_m2) / 1000000
    )

# Find the center of each city (to gain time)
centroids_lookup <- zonal_map |>
  suppressWarnings(st_centroid()) |>
  select(zone_stable)

# Supress geometry
zonal_df <- st_drop_geometry(zonal_map)

# ---- Add panel data per year --------------------------------
panel <- readRDS(here::here("data", "processed", "panel_insee_bnpe.rds")) 

panel_loc <- zonal_df |> 
  left_join(
    panel |> select(annee, zone_stable, region, agriculture_share, secondary_share, 
                    tertiaire_share, population_totale, pct_communes_irr_dep, nb_points_IRR), 
    by = "zone_stable"
  ) |>
  mutate(
    density_km2 = population_totale / surf_km2,
    
    # Add population thresholds
    tier4 = as.integer(population_totale >= 300000),
    tier3 = as.integer(population_totale >= 100000 & population_totale < 300000),
    tier2 = as.integer(population_totale >= 50000  & population_totale < 100000),
    tier1 = as.integer(population_totale >= 20000  & population_totale < 50000)
  )

cat("BUILT: panel with localisation\n")

# Attention: population seulement de la zone, pas de l'aire urbaine !!

# =============================================================
# Verification
# =============================================================

# Verify how many tiers have changed between 1968 and 2020
change_in_tiers <- panel_loc |>
  mutate(Tier_Unique = case_when(tier4 == 1 ~ 4, tier3 == 1 ~ 3, tier2 == 1 ~ 2, tier1 == 1 ~ 1, TRUE ~ 0)) |>
  group_by(zone_stable) |>
  summarise(nb_tiers_differents = n_distinct(Tier_Unique), .groups = "drop") |>
  filter(nb_tiers_differents > 1) |> 
  nrow()

print(paste("Number of zones with a change in tier:", change_in_tiers))

# =============================================================
# Add measures of urban accessibility
# =============================================================

tiers_list <- c("tier1", "tier2", "tier3", "tier4")

# Define distance rings (in m)
distance_rings <- list(ring1 = 20000, ring2 = 60000, ring3 = 150000)

panel_loc <- panel_loc |>
  # Distance (in km) to the nearest tier
  distance_to_nearest_tier(tiers_list = tiers_list, centroids_sf = centroids_lookup) |>
  
  # Catchment areas to tiers
  def_catchment_area(tiers_list = tiers_list, distance_rings = distance_rings, centroids_sf = centroids_lookup)

# =============================================================
# Save
# =============================================================

dir_processed <- here::here("data", "processed")
write_rds(panel_loc, file.path(dir_processed, "panel_with_localisation.rds"))
cat("SAVING : panel with localisation\n")

dir_working <- here::here("data", "working")
write_rds(zonal_df, file.path(dir_working, "zonal_df.rds"))
st_write(zonal_map, file.path(dir_working, "zonal_map.gpkg"), append = FALSE)
cat("SAVING : map with and without geometry\n")
