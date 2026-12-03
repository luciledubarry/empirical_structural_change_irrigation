# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Functions for localisation data -----------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 1. Merge municipalities by stable geographic zones ---------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

merge_stable_zones_sf <- function(map_sf, yr, corresp_longue) {
  
  # Select one year (stable_zone is constant across years)
  corresp_yr <- corresp_longue |> 
    filter(annee == as.numeric(yr)) |> 
    select(code_annee, zone_stable)
  
  # Adding stable zones
  merged_map <- map_sf |>
    left_join(corresp_yr, by = c("INSEE_COM" = "code_annee")) |>
    filter(!is.na(zone_stable)) |>
    
    # Sum
    group_by(zone_stable) |>
    summarise(
      DEP = first(INSEE_DEP),  # Variables to keep
      REG = first(INSEE_REG),
      NOM = first(NOM_M),
      
      .groups = "drop"
    )
  
  return(merged_map)
} 


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 2. Define city tiers with defined reference year -----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

get_tiers_for_year <- function(panel_data, year) {
  panel_data |>
    filter(annee == year) |>
    select(zone_stable, population_totale) |>
    mutate(
      population_totale = ifelse(is.na(population_totale), 0, population_totale),

      # Exclusive tiers
      tier3 = as.integer(population_totale >= 250000),
      tier2 = as.integer(population_totale >= 100000   & population_totale < 250000),
      tier1 = as.integer(population_totale >= 20000    & population_totale < 100000),
      
      # Cumulative tiers (population thresholds)
      city_over_20k  = as.integer(population_totale >= 20000),
      city_over_50k  = as.integer(population_totale >= 50000),
      city_over_100k = as.integer(population_totale >= 100000),
      city_over_250k = as.integer(population_totale >= 250000),
      city_over_300k = as.integer(population_totale >= 300000)
    ) |>

    rename_with(~ paste0(., "_", year), -zone_stable)
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 3. Build catchment areas based on distance rings and tiers ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def_catchment_area <- function(map_sf, tiers_list, distance_rings) {
  map_ca <- map_sf 
  
  # Find the center of each city (to gain time)
  map_points <- suppressWarnings(st_centroid(map_sf))
  
  for (t in tiers_list) {
    
    # Exclude cities of the tier
    centre <- map_points |> filter(!!sym(t) == 1)

    for (r in names(distance_rings)) {
      dist_m <- distance_rings[[r]]
      nom_col <- paste0("count_", t, "_", r)
      
      if (nrow(centre) > 0) {
        # Count of cities within the ring
        map_ca[[nom_col]] <- lengths(
          st_is_within_distance(map_points, centre, dist = dist_m)
        )
      } else {
        map_ca[[nom_col]] <- 0
      }
    }
  }
  
  return(map_ca)
}

### ---- Distance (in km) to the nearest tier -----------------

distance_to_nearest_tier <- function(map_sf, tiers_list) {
  map_res <- map_sf |> ungroup()
  
  # Find the center of each municipality
  map_points <- suppressWarnings(st_centroid(map_sf))
  
  for (t in tiers_list) {

    # Exclude municipality of the tier
    centres <- map_points |> filter(!!sym(t) == 1)
    nom_col <- paste0("dist_nearest_", t)
    
    if (nrow(centres) > 0) {
      # ID of the nearest tier of each municipality
      nearest_idx <- st_nearest_feature(map_points, centres)
      
      # Compute straight-line distance
      dist_m <- st_distance(x = map_points, y = centres[nearest_idx, ], by_element = TRUE)
      
      map_res <- map_res |> 
        mutate(!!sym(nom_col) := as.numeric(dist_m) / 1000) # in km
      
    } else {
      map_res <- map_res |> 
        mutate(!!sym(nom_col) := NA_real_)
    }
  }

  return(map_res)
} 

### ---- Distance (in km) to the nearest city over a given population ----

distance_to_nearest_city <- function(map_sf, pop_col, thresholds, year_suffix = "") {
  map_res <- map_sf |> ungroup()
  
  # Find the center of each municipality
  map_points <- suppressWarnings(st_centroid(map_sf))
  
  for (thresh in thresholds) {
    
    # Filter all cities that have at least this population
    centres <- map_points |> filter(!!sym(pop_col) >= thresh)
    
    # Create column name with reference year (ex: "dist_nearest_over_100k_1968")
    nom_col <- paste0("dist_nearest_over_", thresh / 1000, "k", year_suffix)
    
    if (nrow(centres) > 0) {
      # ID of the nearest city matching the condition
      nearest_idx <- st_nearest_feature(map_points, centres)
      
      # Compute straight-line distance
      dist_m <- st_distance(x = map_points, y = centres[nearest_idx, ], by_element = TRUE)
      
      map_res <- map_res |> 
        mutate(!!sym(nom_col) := as.numeric(dist_m) / 1000) # in km
      
    } else {
      map_res <- map_res |> 
        mutate(!!sym(nom_col) := NA_real_)
    }
  }
  
  return(map_res)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 3. Create city-region patch --------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


