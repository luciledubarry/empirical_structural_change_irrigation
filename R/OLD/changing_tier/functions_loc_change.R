# =============================================================
# Functions for localisation data
# =============================================================

# =============================================================
# 1. Merge municipalities by stable geographic zones
# =============================================================

merge_stable_zones_sf <- function(map_sf, yr, corresp_longue) {
  
  # Select one year (stable_zone is constant across years)
  corresp_yr <- corresp_longue |> 
    filter(annee == as.numeric(yr)) |> 
    select(code_annee, zone_stable)
  
  # Adding stable zones
  map_sf |>
    left_join(corresp_yr, by = c("INSEE_COM" = "code_annee")) |>
    filter(!is.na(zone_stable)) |>
    
    # Sum geometry per zone and select variables
    group_by(zone_stable) |>
    summarise(
      DEP = first(INSEE_DEP),
      REG = first(INSEE_REG),
      NOM = first(NOM_M),
      .groups = "drop"
    )
}

# =============================================================
# 2. Build catchment areas based on distance rings and tiers
# =============================================================

def_catchment_area <- function(panel_sf, tiers_list, distance_rings, centroids_sf) {
  
  # Split the panel per year
  res_list <- lapply(split(panel_sf, panel_sf$annee), function(map_year) {
      
      # Replace polygon geometry with pre-computed centroids
      map_points <- map_year
      st_geometry(map_points) <- st_geometry(centroids_sf)[match(map_year$zone_stable, centroids_sf$zone_stable)]
      
      new_cols <- list()
      
      for (t in tiers_list) {
        # Exclude cities of the tier
        centre <- map_points[map_points[[t]] == 1, ]
        
        for (r in names(distance_rings)) {
          nom_col <- paste0("count_", t, "_", r)
          
          if (nrow(centre) > 0) {
            # Count of cities within the ring
            new_cols[[nom_col]] <- lengths(
              st_is_within_distance(map_points, centre, dist = distance_rings[[r]])
              )
          } else {
            new_cols[[nom_col]] <- integer(nrow(map_year))
          }
        }
      }
      bind_cols(map_year, as_tibble(new_cols))
    })
  
  bind_rows(res_list)
}

# ---- Distance (in km) to the nearest tier -------------------
# Allows the nearest tier to vary per year (risk of endogeneity)

distance_to_nearest_tier <- function(panel_sf, tiers_list, centroids_sf) {
  
  # Split the panel by year
  res_list <- lapply(split(panel_sf, panel_sf$annee), function(map_year) {
      
      # Replace polygon geometry with pre-computed centroids
      map_points <- map_year
      st_geometry(map_points) <- st_geometry(centroids_sf)[match(map_year$zone_stable, centroids_sf$zone_stable)]
      
      new_cols <- list()
      
      for (t in tiers_list) {
        
        # Exclude cities of the tier
        centres <- map_points |> filter(!!sym(t) == 1)
        nom_col <- paste0("dist_nearest_", t)
        
        if (nrow(centres) > 0) {
          # ID of the nearest tier of each municipality
          nearest_idx <- st_nearest_feature(map_points, centres)
          
          # Compute straight-line distance
          dist_m <- st_distance(map_points, centres[nearest_idx, ], by_element = TRUE)
          
          new_cols[[nom_col]] <- as.numeric(dist_m) / 1000 # in km
        } else {
          new_cols[[nom_col]] <- rep(NA_real_, nrow(map_year))
        }
      }
      bind_cols(ungroup(map_year), as_tibble(new_cols))
    })
  
  bind_rows(res_list)
}

# =============================================================
# 3. Create city-region patch
# =============================================================


