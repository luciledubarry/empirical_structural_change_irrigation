# //////////////////////////////////////////////////////////////////////
# Functions for: IV regressions of heterogeneity relative to tiers -----
#              + Examine sources of endogeneity
# //////////////////////////////////////////////////////////////////////

# /////////////////////////////////////////////////////////////
# Measure autocorrelation -------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Test spatial autocorrelation: Moran's test -----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_moran_test <- function(sf_data, var_name, nsim = 999, seed = 666) {
  
  # Delete NA
  sf_clean <- sf_data |> filter(!is.na(.data[[var_name]]))
  
  # Create spatial weights
  liste_voisins <- poly2nb(sf_clean, queen = TRUE)
  poids_spatiaux <- nb2listw(liste_voisins, style = "W", zero.policy = TRUE)
  
  # Moran's test
  set.seed(seed)
  moran_res <- moran.mc(
    x = sf_clean[[var_name]], 
    listw = poids_spatiaux, 
    nsim = nsim,
    zero.policy = TRUE,
    na.action = na.omit
  )
  
  # Affichage
  cat("\n========================================================================\n")
  cat(" Moran's test :", var_name, "\n")
  cat(" Scale :", nrow(sf_clean), "observations\n")
  cat("========================================================================\n\n")
  
  print(moran_res)
  
  return(invisible(moran_res))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Merge longitude and latitude for Conley spatial standard errors ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Extract centroids from the map and merge them into a panel dataset
add_conley_coords <- function(panel_data, map_data, merge_id = "zone_stable") {
  
  map_wgs84 <- st_transform(map_data, crs = 4326) # convert to WGS84 (degree)
  suppressWarnings({
    map_centroids <- st_centroid(map_wgs84)
  }) # keep the central point of each polygon
  
  # Extract coordinates
  coords_df <- map_centroids |>
    st_drop_geometry() |> 
    mutate(
      lon = st_coordinates(map_centroids)[, 1],
      lat = st_coordinates(map_centroids)[, 2]
    ) |>
    select(all_of(merge_id), lon, lat)
  
  # Merge with panel data
  merged_panel <- panel_data |>
    left_join(coords_df, by = merge_id)
  
  return(merged_panel)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Helper functions: Define dependent and independent variables -------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### ---- Define dependent and independent variables -------------
get_outcome_type <- function(outcome_type) {
  if (outcome_type == "log") {
    vars <- c("log(emploi_total + 1)",
              "log(agriculture_total + 1)", 
              "log(secondary_total + 1)", 
              "log(tertiaire_total + 1)")
    
    dict <- c("log(emploi_total + 1)"      = "Log Total Employment",
              "log(agriculture_total + 1)" = "Log Agriculture",
              "log(secondary_total + 1)"   = "Log Industry",
              "log(tertiaire_total + 1)"   = "Log Services")
    
  } else if (outcome_type == "asinh") {
    vars <- c("asinh(emploi_total)",
              "asinh(agriculture_total)",
              "asinh(secondary_total)",
              "asinh(tertiaire_total)")
    
    dict <- c("asinh(emploi_total)"      = "IHS Total Employment",
              "asinh(agriculture_total)" = "IHS Agriculture",
              "asinh(secondary_total)"   = "IHS Industry",
              "asinh(tertiaire_total)"   = "IHS Services")
  } else {
    vars <- c("agriculture_share", "secondary_share", "tertiaire_share")
    dict <- c("agriculture_share" = "Agriculture",
              "secondary_share"   = "Industry",
              "tertiaire_share"   = "Services")
  } # choose per default share

  return(list(vars = vars, dict = dict))
}

get_indep_var <- function(indep_var) {
  
  if (indep_var == "presence_IRR") {
    return("Presence of irrigation")
  } else {
    return("Irrigation points") # choose per default irrigation points
  }
  
}

### ---- Get stars for regression coefficients ------------------
get_stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.01) return("***")
  if (p < 0.05) return("**")
  if (p < 0.1)  return("*")
  return("")
}

# /////////////////////////////////////////////////////////////
# OLS regressions: Heterogeneity relative to tiers ------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- OLS (no instrument): without distance ----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_baseline_ols <- function(df, outcome_type, indep_var, file_name = NULL) {
  
  # Use helper functions for variables and labels
  outcomes       <- get_outcome_type(outcome_type)
  variables_y    <- outcomes$vars
  dict_vars      <- outcomes$dict
  label_indep    <- get_indep_var(indep_var)
  
  # Construct regression formula (including fixed effects)
  y_text <- paste(variables_y, collapse = ", ")
  formula_text <- sprintf("c(%s) ~ %s | %s", y_text, indep_var, param_fe)
  
  # Execute formula
  mod_baseline_ols <- feols(
    as.formula(formula_text),
    cluster = param_cluster,
    weights = param_weights,
    data    = df
  )
  
  # Dictionary for table output
  my_dict            <- c(dict_vars)
  my_dict[indep_var] <- label_indep
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Baseline OLS regression (No spatial interaction) \n")
  cat(" Outcome:", outcome_type, "| Independent Variable:", indep_var, "\n")
  cat("========================================================================\n\n")
  print(etable(mod_baseline_ols, fitstat = ~ n + r2 + rmse, dict = my_dict))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    full_path <- file.path(folder_table, file_name)
    
    # Add .tex extension if missing
    if (!grepl("\\.tex$", file_name)) {
      file_name <- paste0(file_name, ".tex")
    }
    
    # Export table
    etable(mod_baseline_ols, fitstat = ~ n + r2 + rmse, dict = my_dict, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
}
  
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- OLS with continuous distance (squared distance) -------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_ols_quad <- function(df, tier_var, ref_year, tier_label, outcome_type, indep_var, file_name = NULL) {
  
  # Identify tiers and density for the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes      <- get_outcome_type(outcome_type)
  variables_y   <- outcomes$vars
  dict_vars     <- outcomes$dict
  label_indep   <- get_indep_var(indep_var)
  
  # Create the squared distance variable
  tier_var_sq <- paste0(tier_var_year, "_sq")
  df[[tier_var_sq]] <- df[[tier_var_year]]^2
  
  # Build regression formula using the param_fe parameter
  y_text    <- paste(variables_y, collapse = ", ")
  endo_text <- sprintf("%s + %s:%s + %s:%s", 
                       indep_var, indep_var, tier_var_year, indep_var, tier_var_sq)
  formula_text <- sprintf("c(%s) ~ %s | %s", y_text, endo_text, param_fe)
  
  # Execute formula
  mod_ols_quad <- feols(
    as.formula(formula_text),
    cluster = param_cluster,
    weights = as.formula(paste("~", weight_col)),
    data    = df
  )
  
  # Dictionary for table output
  my_dict            <- c(dict_vars)
  my_dict[indep_var] <- label_indep
  
  interaction_lin <- paste0(indep_var, ":", tier_var_year)
  interaction_sq  <- paste0(indep_var, ":", tier_var_sq)
  
  my_dict[interaction_lin]  <- paste(label_indep, "x Dist.", tier_label)
  my_dict[interaction_sq]   <- paste(label_indep, "x Dist.", tier_label, "Sq.")
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Naive OLS (Quadratic) | Interaction:", tier_label, "| Year:", ref_year, "\n")
  cat(" Outcome:", outcome_type, "| Independent Variable:", indep_var, "\n")
  cat("========================================================================\n\n")
  print(etable(mod_ols_quad, fitstat = ~ n + r2 + rmse, dict = my_dict))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mod_ols_quad, fitstat = ~ n + r2 + rmse, dict = my_dict, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- OLS: Within (or not) the catchment area ---------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_ols_catchment <- function(df, tier_var, ref_year, dist_threshold, label_zone, 
                              outcome_type, indep_var, file_name = NULL) {
  
  # Identify tiers and density for the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes      <- get_outcome_type(outcome_type)
  variables_y   <- outcomes$vars
  dict_vars     <- outcomes$dict
  label_indep   <- get_indep_var(indep_var)
  
  # Create a pooled dummy variable = TRUE/FALSE vector (ex: "dist_nearest_over_50k <= 20")
  is_condition_met <- df[[tier_var_year]] <= dist_threshold
  
  # Convert it to a factor column
  df$catchment_status <- ifelse(is_condition_met, "Within CA", "Outside CA")
  df$catchment_status <- factor(df$catchment_status, levels = c("Outside CA", "Within CA"))
  
  # Build the OLS regression formula: y ~ i(status, X) | FE
  y_text <- paste(variables_y, collapse = ", ")
  formula_text <- sprintf("c(%s) ~ i(catchment_status, %s) | %s", y_text, indep_var, param_fe)
  
  # Execute regression
  mods_ca_ols <- feols(
    as.formula(formula_text),
    weights = as.formula(paste("~", weight_col)),
    cluster = param_cluster,
    data    = df
  )
  
  # Dictionary for table output
  my_dict <- c(dict_vars)
  name_in  <- paste0("catchment_status::Within CA:", indep_var)
  name_out <- paste0("catchment_status::Outside CA:", indep_var)
  my_dict[name_in]  <- paste(label_indep, "(Within CA)")
  my_dict[name_out] <- paste(label_indep, "(Outside CA)")
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Catchment Area Analysis (Pooled OLS) :", label_zone, "| Year:", ref_year, "\n")
  cat(" Condition :", tier_var_year, "<=", dist_threshold, "km\n")
  cat("========================================================================\n\n")
  print(etable(mods_ca_ols, fitstat = ~ n + r2 + rmse, dict = my_dict, keep = label_indep))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mods_ca_ols, fitstat = ~ n + r2 + rmse, dict = my_dict, keep = label_indep, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
}

# /////////////////////////////////////////////////////////////
# IV regressions: Heterogeneity relative to tiers -------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Baseline IV: Without distance interaction -------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_baseline_iv <- function(df, outcome_type, indep_var, instrument_var = "pct_communes_irr_dep", file_name = NULL) {
  
  # Use helper functions for variables and labels
  outcomes       <- get_outcome_type(outcome_type)
  variables_y    <- outcomes$vars
  dict_vars      <- outcomes$dict
  label_indep    <- get_indep_var(indep_var)
  
  # Build regression formula 
  y_text <- paste(variables_y, collapse = ", ")
  # Formula: c(y1, y2, y3) ~ 1 | param_fe | indep_var ~ instrument_var
  formula_text <- sprintf("c(%s) ~ 1 | %s | %s ~ %s", y_text, param_fe, indep_var, instrument_var)
  
  # Execute formula
  mod_baseline <- feols(
    as.formula(formula_text),
    weights = param_weights,
    cluster = param_cluster,
    data    = df
  )
  
  # Extract stages
  step1 <- summary(mod_baseline[1], stage = 1)
  step2 <- summary(mod_baseline, stage = 2)
  
  # Dictionary for table output
  my_dict <- c(dict_vars)
  my_dict[instrument_var]            <- "Instrument"
  my_dict[indep_var]                 <- label_indep
  my_dict[paste0("fit_", indep_var)] <- label_indep
  headers_list <- list(
    "Stage"  = c("1. First Stage", rep("2. Second Stage", length(variables_y))),
    "Sector" = c("Irrigation", as.character(dict_vars))
  )
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Baseline IV (No spatial interaction) \n")
  cat(" Outcome:", outcome_type, "| Indep Var:", indep_var, "\n")
  cat(" Instrument:", instrument_var, "\n")
  cat("========================================================================\n\n")
  
  print(etable(
    step1, step2,
    dict    = my_dict,
    headers = headers_list,
    fitstat = ~ n + ivf1 + wh
  ))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    full_path <- file.path(folder_table, file_name)
    
    # Add .tex if needed
    if (!grepl("\\.tex$", file_name)) {
      file_name <- paste0(file_name, ".tex")
    }
    
    # Export table
    etable(step1, step2, dict = my_dict, headers = headers_list, fitstat = ~ n + ivf1, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
    }
  
  cat("\n")
}

### ---- Alternative treatment definitions --------------------

run_threshold_iv <- function(df, outcome_type, indep_var, instrument_var = "pct_communes_irr_dep", thresholds = 1:4, file_name = NULL) {
  
  # Use helper functions for variables and labels
  outcomes       <- get_outcome_type(outcome_type)
  variables_y    <- outcomes$vars
  dict_vars      <- outcomes$dict

  df_temp <- df
  
  # Loop over the defined thresholds (1, 2, 3, 4)
  for (k in thresholds) {
    
    # Create the temporary binary variable for this iteration
    temp_dummy <- paste0("treated_D", k)
    df_temp[[temp_dummy]] <- as.numeric(df_temp[[indep_var]] >= k)
    label_indep <- sprintf("Treated (>= %d points)", k)
    
    # Build regression formula
    y_text <- paste(variables_y, collapse = ", ")
    formula_text <- sprintf("c(%s) ~ 1 | %s | %s ~ %s", y_text, param_fe, temp_dummy, instrument_var)
  
    # Execute formula
    mod_baseline <- feols(
      as.formula(formula_text),
      weights = param_weights,
      cluster = param_cluster,
      data    = df_temp
    )
    
    my_dict <- c(dict_vars)
    my_dict[temp_dummy] <- label_indep
    headers_list <- list(
      "Sector" = as.character(dict_vars)
    )
    
    # Print results
    cat("\n========================================================================\n")
    cat(sprintf(" IV Estimation | Threshold: %s \n", label_indep))
    cat(" Outcome:", outcome_type, "| Indep Var:", temp_dummy, "\n")
    cat(" Instrument:", instrument_var, "\n")
    cat("========================================================================\n\n")
    print(etable(
      mod_baseline,
      dict    = my_dict,
      headers = headers_list,
      fitstat = ~ n + ivf1
    ))
    
    # Save the table safely if a file_name is provided
    if (!is.null(file_name)) {
      full_path <- file.path(folder_table, current_file_name)
      
      # Add .tex extension if needed
      base_name <- sub("\\.tex$", "", file_name)
      current_file_name <- sprintf("%s_D%d.tex", base_name, k)
      
      etable(mod_baseline, dict = my_dict, headers = headers_list, fitstat = ~ n + ivf1, file = full_path, replace = TRUE)
      cat("--> Table successfully saved to:", full_path, "\n")
    }
  }
  
  cat("\n--> Threshold loop complete.\n")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- IV with continuous measure with polynomial distance ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_spatial_quad_iv <- function(df, tier_var, ref_year, tier_label, 
                                outcome_type, indep_var, instrument_var = "pct_communes_irr_dep", file_name = NULL) {
  
  # Identify tier and density for the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes        <- get_outcome_type(outcome_type)
  variables_y     <- outcomes$vars
  dict_vars       <- outcomes$dict
  label_indep     <- get_indep_var(indep_var)
  
  # Create the squared distance variable
  tier_var_sq <- paste0(tier_var_year, "_sq")
  df[[tier_var_sq]] <- df[[tier_var_year]]^2
  
  # Build regression formula using the param_fe parameter
  y_text    <- paste(variables_y, collapse = ", ")
  endo_text <- sprintf("%s + %s:%s + %s:%s", 
                       indep_var, indep_var, tier_var_year, indep_var, tier_var_sq)
  inst_text <- sprintf("%s + %s:%s + %s:%s", 
                       instrument_var, instrument_var, tier_var_year, instrument_var, tier_var_sq)
  formula_text <- sprintf("c(%s) ~ 1 | %s | %s ~ %s", 
                          y_text, param_fe, endo_text, inst_text)
  
  # Execute formula
  mod_quad <- feols(
    as.formula(formula_text),
    weights = as.formula(paste("~", weight_col)), 
    cluster = param_cluster,
    data    = df
  )
  
  # Dictionary for table output
  my_dict            <- c(dict_vars)
  my_dict[indep_var] <- label_indep
  
  interaction_lin <- paste0(indep_var, ":", tier_var_year)
  interaction_sq  <- paste0(indep_var, ":", tier_var_sq)
  
  my_dict[interaction_lin] <- paste(label_indep, "x Dist.", tier_label)
  my_dict[interaction_sq]  <- paste(label_indep, "x Dist.", tier_label, "Sq.")
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Spatial IV (Quadratic) | Ref:", tier_label, "| Year:", ref_year, "\n")
  cat(" Outcome:", outcome_type, "| Indep Var:", indep_var, "\n")
  cat(" Instrument:", instrument_var, "\n")
  cat("========================================================================\n\n")
  
  print(etable(
    mod_quad,
    fitstat = ~ n + ivf + wh.p,
    dict    = my_dict
  ))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mod_quad, fitstat = ~ n + ivf + wh.p, dict = my_dict, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- IV with discrete measure: Distance bins ----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_spatial_bins <- function(df, tier_var, tier_label, ref_year, dist_breaks, dist_labels, 
                             outcome_type, indep_var, instrument_var = "pct_communes_irr_dep", 
                             controls = NULL, file_name = NULL) {
  
  # Identify tiers and density of the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes        <- get_outcome_type(outcome_type)
  variables_y     <- outcomes$vars
  dict_vars       <- outcomes$dict
  label_indep     <- get_indep_var(indep_var)
  
  # Create distance bins (zone_geo)
  df$zone_geo <- cut(
    df[[tier_var_year]], 
    breaks = dist_breaks, 
    labels = dist_labels
  )
  
  # Build regression formula dynamically
  y_text <- paste(variables_y, collapse = ", ")
  
  # Add the controls if there are
  if (is.null(controls) || length(controls) == 0) {
    exo_text <- "1"
  } else {
    exo_text <- paste(controls, collapse = " + ")
  }
  
  # Formula: c(y1, y2, y3) ~ controls | param_fe | i(zone_geo, indep_var) ~ i(zone_geo, instrument_var)
  formula_text <- sprintf("c(%s) ~ %s | %s | i(zone_geo, %s) ~ i(zone_geo, %s)", y_text, exo_text, param_fe, indep_var, instrument_var)
  
  # Execute formula
  mod_bins <- feols(
    as.formula(formula_text),
    weights = as.formula(paste("~", weight_col)),
    cluster = param_cluster,
    data    = df
  )
  
  # Dictionary for table output
  my_dict <- c(
    dict_vars,
    "zone_geo" = paste("Dist.", tier_label, "(Ref:", ref_year, ")")
  )
  my_dict[indep_var]      <- label_indep
  my_dict[instrument_var] <- "Instrument"
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Spatial IV (Bins) | Ref:", tier_label, "| Year:", ref_year, "\n")
  cat(" Outcome:", outcome_type, "| Indep Var:", indep_var, "\n")
  cat(" Instrument:", instrument_var, "\n")
  cat("========================================================================\n\n")
  
  print(etable(
    mod_bins,
    fitstat = ~ n + ivf + wh,
    dict    = my_dict
  ))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mod_bins, fitstat = ~ n + ivf, dict = my_dict, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
  
  # Extract results to generate plots
  res_list <- list()
  
  # For each sector (variables_y), extract the results
  for (i in seq_along(mod_bins)) {
    m <- mod_bins[[i]]
    sector_name <- variables_y[i] 
    ct <- fixest::coeftable(m)
    
    # Keep only the variables within the zone_geo
    idx <- grepl("zone_geo", rownames(ct))
    ct_sub <- ct[idx, , drop = FALSE]
    
    df_temp <- data.frame(
      sector = sector_name,
      distance_brute = rownames(ct_sub),
      coef = ct_sub[, "Estimate"],
      se = ct_sub[, "Std. Error"],
      stringsAsFactors = FALSE
    )
    res_list[[i]] <- df_temp
  }
  
  # Combine all sectors in one table
  df_results <- do.call(rbind, res_list)
  
  # Clean the column distance (then remove the previous column)
  df_results$distance <- NA
  for (lbl in dist_labels) {
    df_results$distance[grepl(lbl, df_results$distance_brute)] <- lbl
  }
  attr(df_results, "models") <- mod_bins
  df_results$distance_brute <- NULL
  
  return(df_results)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- IV: Within (or not) the catchment area -----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_catchment_models <- function(df, tier_var, ref_year, dist_threshold, label_zone, 
                                 outcome_type, indep_var, instrument_var = "pct_communes_irr_dep", file_name = NULL) {
  
  # Identify tier and density for the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes      <- get_outcome_type(outcome_type)
  variables_y   <- outcomes$vars
  dict_vars     <- outcomes$dict
  label_indep   <- get_indep_var(indep_var)
  
  # Evaluate the condition and create a pooled dummy variable = TRUE/FALSE vector
  is_condition_met <- df[[tier_var_year]] <= dist_threshold
  
  # Convert the vector to a factor column
  df$catchment_status <- ifelse(is_condition_met, "Within CA", "Outside CA")
  df$catchment_status <- factor(df$catchment_status, levels = c("Outside CA", "Within CA"))
  
  cat("\n--- Distribution of municipalities ---------------------\n")
  print(table(df$catchment_status))
  cat("--------------------------------------------------------\n\n")
  
  # Build the regression (pooled interaction) formula dynamically
  y_text <- paste(variables_y, collapse = ", ")
  formula_text <- sprintf("c(%s) ~ 1 | %s | i(catchment_status, %s) ~ i(catchment_status, %s)", y_text, param_fe, indep_var, instrument_var)
  
  # Execute regression
  mods_ca <- feols(
    as.formula(formula_text),
    weights = as.formula(paste("~", weight_col)),
    cluster = param_cluster,
    data    = df
  )
  
  # Dictionary for table output
  my_dict <- c(dict_vars)
  name_in  <- paste0("catchment_status::Within CA:", indep_var)
  name_out <- paste0("catchment_status::Outside CA:", indep_var)
  my_dict[name_in]  <- paste(label_indep, "(Within CA)")
  my_dict[name_out] <- paste(label_indep, "(Outside CA)")
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Catchment Area Analysis (Pooled IV) :", label_zone, "| Year:", ref_year, "\n")
  cat(" Condition :", tier_var_year, "<=", dist_threshold, "km\n")
  cat("========================================================================\n\n")
  
  print(etable(
    mods_ca,
    fitstat = ~ n + ivf,
    dict    = my_dict,
    keep    = label_indep
  ))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mods_ca, fitstat = ~ n + ivf, dict = my_dict, keep = label_indep, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- IV: Crossing effects of 2 catchment areas --------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_iv_crossing <- function(df, tier_var1, dist_threshold1, label1, 
                            tier_var2, dist_threshold2, label2, 
                            ref_year, outcome_type, indep_var, 
                            instrument_var = "pct_communes_irr_dep", file_name = NULL) {
  
  # Identify tiers and weight for the reference year
  tier_var_year1 <- paste0(tier_var1, "_", ref_year)
  tier_var_year2 <- paste0(tier_var2, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes      <- get_outcome_type(outcome_type)
  variables_y   <- outcomes$vars
  dict_vars     <- outcomes$dict
  label_indep   <- get_indep_var(indep_var)
  
  # Evaluate both conditions
  is_cond1_met <- df[[tier_var_year1]] <= dist_threshold1
  is_cond2_met <- df[[tier_var_year2]] <= dist_threshold2
  
  # Create Status for each and combine them
  status_1 <- ifelse(is_cond1_met, paste("In", label1), paste("Out", label1))
  status_2 <- ifelse(is_cond2_met, paste("In", label2), paste("Out", label2))
  
  # Create the pooled factor with 4 categories
  df$crossing_status <- paste(status_1, "&", status_2)
  df$crossing_status <- as.factor(df$crossing_status)
  
  # Print the distribution of municipalities across the 4 categories
  cat("\n--- Distribution of municipalities ---------------------\n")
  print(table(status_1, status_2))
  cat("--------------------------------------------------------\n\n")
  
  # Build the regression formula
  y_text <- paste(variables_y, collapse = ", ")
  # Formula: c(y1, y2, y3) ~ 1 | param_fe | i(crossing, X) ~ i(crossing, Z)
  formula_text <- sprintf("c(%s) ~ 1 | %s | i(crossing_status, %s) ~ i(crossing_status, %s)", 
                          y_text, param_fe, indep_var, instrument_var)
  
  # Execute regression
  mod_crossing <- feols(
    as.formula(formula_text),
    weights = as.formula(paste("~", weight_col)),
    cluster = param_cluster,
    data    = df
  )
  
  # Dictionary for table output
  my_dict <- c(dict_vars)
  
  for (lvl in levels(df$crossing_status)) {
    raw_name   <- paste0("crossing_status::", lvl, ":", indep_var)
    clean_name <- paste(label_indep, "(", lvl, ")")
    my_dict[raw_name] <- clean_name
  }
  
  # Print results
  cat("\n========================================================================\n")
  cat(" Crossing Effects Analysis (Pooled IV) | Year:", ref_year, "\n")
  cat(" Cond 1:", tier_var_year1, "<=", dist_threshold1, "km\n")
  cat(" Cond 2:", tier_var_year2, "<=", dist_threshold2, "km\n")
  cat("========================================================================\n\n")
  print(etable(mod_crossing, fitstat = ~ n + ivf, dict = my_dict, keep = label_indep))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mod_crossing, fitstat = ~ n + ivf,dict = my_dict, keep = label_indep, file = full_path, replace = TRUE)
    cat("--> Table successfully saved to:", full_path, "\n")
  }
  
  cat("\n")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Matrix: Multiple spatial conditions --------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_CA_matrix <- function(df, tiers_list, dist_list, ref_year, outcome_var, indep_var, instrument_var = "pct_communes_irr_dep") {
  
  results_list <- list()
  
  for(t in tiers_list) {
    for(d in dist_list) {
      
      # Name of the distance variable
      dist_col_name <- paste0("dist_nearest_", t, "_", ref_year)
      df_temp <- df
      
      # If the distance is a threshold (cumulative)
      if(length(d) == 1) {
        label_dist <- paste0("\u2264", d, "km") # \u2264 is equivalent to <=
        condition <- df_temp[[dist_col_name]] <= d
        
      # If the distance a bracket (exclusive)
      } else if(length(d) == 2) {
        label_dist <- paste0(d[1], "-", d[2], "km")
        condition <- df_temp[[dist_col_name]] > d[1] & df_temp[[dist_col_name]] <= d[2]
        
      } else {
        stop("Incorrect distance variable!")
      }
      
      cat(sprintf("Computing: %s (ref: %s) at %s... ", t, ref_year, label_dist))
      
      # Evaluate being (or not) in the catchment area
      df_temp$temp_ca <- ifelse(condition, "Within", "Outside")
      df_temp$temp_ca <- factor(df_temp$temp_ca, levels = c("Outside", "Within"))
      
      # Verify the number of observations per group
      nb_within <- sum(df_temp$temp_ca == "Within", na.rm = TRUE)
      
      if(nb_within < 10) {
        cat("Ignored (N < 10)\n")
        results_list[[paste(t, label_dist, sep="_")]] <- data.frame(
          tier = t, dist = label_dist, estimate = NA, std_error = NA, p_val = NA, obs_within = nb_within
        )
        next
      }
      
      # Build and apply regression formula
      formula_text <- sprintf("%s ~ 1 | %s | i(temp_ca, %s) ~ i(temp_ca, %s)", 
                              outcome_var, param_fe, indep_var, instrument_var)
      
      mod <- try(feols(as.formula(formula_text), data = df_temp, weights = param_weights, cluster = param_cluster, notes = FALSE), silent = TRUE)
      
      # Extract the coefficient "Within"
      if(!inherits(mod, "try-error")) {
        les_coeffs <- coeftable(mod)
        # Select the variable the contains 'Within' and the independent variable
        idx <- grep(paste0("(?=.*Within)(?=.*", indep_var, ")"), rownames(les_coeffs), perl = TRUE)
        
        if (length(idx) > 0) {
          res <- les_coeffs[idx[1], ]
          cat("Success!\n")
          results_list[[paste(t, label_dist, sep="_")]] <- data.frame(
            tier = t, dist = label_dist, estimate = res[1], std_error = res[2], p_val = res[4], obs_within = nb_within
          )
        } else {
          cat("Coef not found\n")
        }
      } else {
        cat("Model Error\n")
      }
    }
  }
  
  # Print results using the function get_stars
  final_table <- bind_rows(results_list) |>
    mutate(
      stars = sapply(p_val, get_stars), 
      coeff_format = ifelse(is.na(estimate), "—", paste0(round(estimate, 4), stars)),
      se_format    = ifelse(is.na(std_error), "", sprintf("(%.4f)", std_error))
    )
  
  return(final_table)
}


# ///////////////////////////////////////////////////////////////
# TESTS ---------------------------------------------------------
# ///////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Residuals analysis -------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

diagnose_residuals <- function(mod, df, dist_var,
                               dep_var = "DEP", year_var = "annee",
                               indep_var = "nb_points_IRR",
                               instrument_var = "pct_communes_irr_dep") {
  
  # Aligner résidus/valeurs ajustées avec les observations réellement utilisées
  used_idx <- fixest::obs(mod)
  d <- df[used_idx, ]
  d$resid  <- resid(mod)
  d$fitted <- fitted(mod)
  
  # TEST 1: Résidus vs distance continue
  p1 <- ggplot(d, aes(x = .data[[dist_var]], y = resid)) +
    geom_point(alpha = 0.05) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, color = "firebrick") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "Résidus vs distance continue", x = dist_var, y = "Résidu")
  
  # TEST 2: Résidus par département
  dep_order <- d |> dplyr::group_by(.data[[dep_var]]) |>
    dplyr::summarise(m = mean(resid)) |> dplyr::arrange(m) |> dplyr::pull(.data[[dep_var]])
  d[[dep_var]] <- factor(d[[dep_var]], levels = dep_order)
  
  p2 <- ggplot(d, aes(x = .data[[dep_var]], y = resid)) +
    geom_boxplot(outlier.size = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "",
         x = "Department", y = "Residuals") +
    theme(
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14)
    )
  
  # TEST 3: Résidus par année
  p3 <- ggplot(d, aes(x = factor(.data[[year_var]]), y = resid)) +
    geom_boxplot(outlier.size = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "", x = "Year", y = "Residuals") +
    theme(
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14)
    )
  
  # TEST 4: Distribution + QQ-plot (pondérés)
  p4 <- ggplot(d, aes(x = resid)) +
    geom_histogram(aes(y = after_stat(density)), bins = 60, fill = "grey70") +
    geom_density(color = "firebrick") +
    labs(title = "Distribution des résidus", x = "Résidu", y = "Densité")
  
  p5 <- ggplot(d, aes(sample = resid)) +
    stat_qq(alpha = 0.1) + stat_qq_line(color = "firebrick") +
    labs(title = "QQ-plot des résidus")
  
  # TEST 5: Résidus vs valeurs ajustées
  p6 <- ggplot(d, aes(x = fitted, y = resid)) +
    geom_point(alpha = 0.05) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, color = "firebrick") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "Résidus vs valeurs ajustées", x = "Valeur ajustée", y = "Résidu")
  
  # TEST 6: Résidu structurel vs résidu de 1ère étape (check d'exogénéité)
  fs_list <- mod$iv_first_stage
  fs_plots <- lapply(names(fs_list), function(nm) {
    fs_resid <- resid(fs_list[[nm]])
    tmp <- data.frame(resid_struct = d$resid, resid_fs = fs_resid)
    cor_val <- round(cor(tmp$resid_struct, tmp$resid_fs, use = "complete.obs"), 3)
    ggplot(tmp, aes(x = resid_fs, y = resid_struct)) +
      geom_point(alpha = 0.05) +
      geom_smooth(method = "lm", se = FALSE, color = "firebrick") +
      labs(title = paste0(nm, " (cor = ", cor_val, ")"),
           x = "Résidu 1ère étape", y = "Résidu structurel")
  })
  
  list(dist = p1, dept = p2, year = p3, hist = p4, qq = p5, fitted = p6,
       first_stage = fs_plots, data = d)
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Simulation: Placebo test for spatial interactions ------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_spatial_placebo <- function(df, outcome_var, indep_var, instrument_var, 
                                tier_var, ref_year, threshold, true_coef, 
                                target_group, B = 1000) {
  
  # Identify tiers and density for reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  cat(sprintf("Begin Placebo test (%d iterations) over '%s' (Ref: %s)...\n", B, target_group, ref_year))
  
  placebo_coefs <- numeric(B)
  
  # Select unique stable zones
  unique_zones <- unique(df$zone_stable)
  original_distances <- df[[tier_var_year]][match(unique_zones, df$zone_stable)]
  match_indices <- match(df$zone_stable, unique_zones)
  
  # Build regression formula
  formula_text <- sprintf("%s ~ 1 | %s | i(temp_ca, %s) ~ i(temp_ca, %s)",
                          outcome_var, param_fe, indep_var, instrument_var)
  form <- as.formula(formula_text)
  weight_form <- as.formula(paste("~", weight_col))
  
  # Loop
  for (i in 1:B) {
    
    shuffled_dist <- sample(original_distances)
    df$temp_ca <- factor(
      ifelse(shuffled_dist[match_indices] <= threshold, "Within", "Outside"),
      levels = c("Outside", "Within")
    )
    
    # Apply regression formula
    mod <- try(feols(form, data = df, weights = weight_form, cluster = param_cluster, notes = FALSE), silent = TRUE)
    
    # Extract coefficients
    if (!inherits(mod, "try-error")) {
      les_coeffs <- coef(mod)
      idx <- grep(paste0("(?=.*", target_group, ")(?=.*", indep_var, ")"), names(les_coeffs), perl = TRUE)
      placebo_coefs[i] <- ifelse(length(idx) > 0, les_coeffs[idx[1]], NA)
    } else {
      placebo_coefs[i] <- NA
    }
    
    # Show progression
    if(i %% 10 == 0) cat(sprintf("Iteration %d / %d done\n", i, B))
  }
  
  # Analysis
  placebo_coefs_valid <- na.omit(placebo_coefs)
  if (true_coef < 0) {
    p_val <- mean(placebo_coefs_valid <= true_coef)
  } else {
    p_val <- mean(placebo_coefs_valid >= true_coef)
  }
  
  cat("\n===============================\n")
  cat("   RESULTS FROM PLACEBO TEST    \n")
  cat("===============================\n")
  cat(sprintf("True coefficient  : %.4f\n", true_coef))
  cat(sprintf("Empirical p-value : %.4f\n", p_val))
  cat(sprintf("Number of models  : %d / %d\n", length(placebo_coefs_valid), B))

  return(list(
    p_value = p_val,
    simulations = placebo_coefs_valid,
    true_coef = true_coef,
    ref_year = ref_year
  ))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Test significativity (Wald) ---------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### Across distance bins (for one tier) -----------------------

run_wald_test <- function(df, outcome_var, indep_var, instrument_var = "pct_communes_irr_dep", 
                          tier_var, ref_year, breaks, labels, compare_labels) {
  
  # Identify tiers and density for reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Create distance bins
  df$distance_breaks <- cut(df[[tier_var_year]], breaks = breaks, labels = labels)
  
  # Build IV regression formula
  formula_text <- sprintf("%s ~ 1 | %s | i(distance_breaks, %s) ~ i(distance_breaks, %s)",
                          outcome_var, param_fe, indep_var, instrument_var)
  
  cat("Estimating the model (Ref year: %s)...\n", ref_year)
  
  # Execute the formula
  mod <- feols(as.formula(formula_text), 
               data    = df, 
               weights = as.formula(paste("~", weight_col)), 
               cluster = param_cluster, 
               notes   = FALSE)
  
  # Identify the 2 coefficients to compare
  all_names <- names(coef(mod))
  reg1 <- paste0("(?=.*", compare_labels[1], ")(?=.*", indep_var, ")")
  reg2 <- paste0("(?=.*", compare_labels[2], ")(?=.*", indep_var, ")")
  
  name1 <- grep(reg1, all_names, value = TRUE, perl = TRUE)
  name2 <- grep(reg2, all_names, value = TRUE, perl = TRUE)
  
  if (length(name1) == 0 | length(name2) == 0) {
    stop("Error: Coefficient labels not found in the model.")
  }
  
  # If coefficients found, extract them
  b1 <- coef(mod)[name1]
  b2 <- coef(mod)[name2]
  
  V <- vcov(mod)
  var1 <- V[name1, name1]
  var2 <- V[name2, name2]
  cov12 <- V[name1, name2]
  
  if (is.na(var1) | is.na(var2)) {
    stop("Error : Cannot compute standard errors due to collinearity.")
  }
  
  # Apply Wald test
  diff_b <- b1 - b2
  var_diff <- var1 + var2 - (2 * cov12)
  wald_stat <- (diff_b^2) / var_diff
  p_value <- pchisq(wald_stat, df = 1, lower.tail = FALSE)
  
  # Show results
  cat("\n=========================================\n")
  cat("   WALD TEST                             \n")
  cat("=========================================\n")
  cat(sprintf("Compare : [%s] vs [%s]\n\n", compare_labels[1], compare_labels[2]))
  
  cat(sprintf("Coef 1 (%s) : % .5f\n", compare_labels[1], b1))
  cat(sprintf("Coef 2 (%s) : % .5f\n", compare_labels[2], b2))
  cat(sprintf("Difference between : % .5f\n", diff_b))
  cat("-----------------------------------------\n")
  cat(sprintf("Statistique de Wald : %.2f\n", wald_stat))
  cat(sprintf("P-value             : %s\n", format.pval(p_value, digits = 5)))
  
  if(p_value < 0.05) {
    cat("\n Reject H0, the 2 coefficients are different.\n")
  } else {
    cat("\n Cannot reject H0, the 2 coefficients are not different.\n")
  }
  
  invisible(list(wald_stat = wald_stat, p_value = p_value, diff = diff_b))
}


### Across tiers (for one distance bin) ----------------------------

run_wald_test_across_tiers <- function(df, outcome_var, indep_var, instrument_var = "pct_communes_irr_dep",
                                       tier_var1, tier_var2, ref_year, breaks, labels, compare_label) {
  
  #Identify tiers and density for reference year
  tier_var1_year <- paste0(tier_var1, "_", ref_year)
  tier_var2_year <- paste0(tier_var2, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Check if columns actually exist in the dataframe to prevent zero-row errors
  if (!tier_var1_year %in% names(df)) stop(sprintf("Error: Column '%s' not found in dataframe.", tier_var1_year))
  if (!tier_var2_year %in% names(df)) stop(sprintf("Error: Column '%s' not found in dataframe.", tier_var2_year))
  
  dist_1 <- as.numeric(as.character(df[[tier_var1_year]]))
  dist_2 <- as.numeric(as.character(df[[tier_var2_year]]))
  
  # Create distance bins for both models
  df$distance_breaks_1 <- cut(dist_1, breaks = breaks, labels = labels)
  df$distance_breaks_2 <- cut(dist_2, breaks = breaks, labels = labels)
  
  #Build IV regression formulas (using your global param_fe and param_cluster)
  formula1 <- sprintf("%s ~ 1 | %s | i(distance_breaks_1, %s) ~ i(distance_breaks_1, %s)",
                      outcome_var, param_fe, indep_var, instrument_var)
  
  formula2 <- sprintf("%s ~ 1 | %s | i(distance_breaks_2, %s) ~ i(distance_breaks_2, %s)",
                      outcome_var, param_fe, indep_var, instrument_var)
  
  # Estimating both models
  cat(sprintf("Estimating Model 1 (Tier 1: %s)...\n", tier_var1))
  mod1 <- feols(as.formula(formula1), data = df, weights = as.formula(paste("~", weight_col)), cluster = param_cluster, notes = FALSE)
  
  cat(sprintf("Estimating Model 2 (Tier 2: %s)...\n", tier_var2))
  mod2 <- feols(as.formula(formula2), data = df, weights = as.formula(paste("~", weight_col)), cluster = param_cluster, notes = FALSE)
  
  # Identify the coefficients to compare
  all_names_1 <- names(coef(mod1))
  all_names_2 <- names(coef(mod2))
  
  # Perl Regex to find the coefficient matching BOTH the distance label and the independent variable
  reg_match <- paste0("(?=.*", compare_label, ")(?=.*", indep_var, ")")
  name1 <- grep(reg_match, all_names_1, value = TRUE, perl = TRUE)
  name2 <- grep(reg_match, all_names_2, value = TRUE, perl = TRUE)
  
  if (length(name1) == 0 | length(name2) == 0) {
    stop("Error: Coefficient labels not found in the models. Check your 'compare_label'.")
  }
  
  # Extract coefficients
  b1 <- coef(mod1)[name1]
  b2 <- coef(mod2)[name2]
  var1 <- vcov(mod1)[name1, name1]
  var2 <- vcov(mod2)[name2, name2]
  
  # Wald test across models (Assuming Covariance = 0)
  diff_b <- b1 - b2
  var_diff <- var1 + var2 # No -2*cov12 term because they are separate estimations
  z_stat <- diff_b / sqrt(var_diff)
  p_value <- 2 * (1 - pnorm(abs(z_stat)))
  
  # Show results
  cat("\n=========================================\n")
  cat("   CROSS-MODEL WALD TEST                 \n")
  cat("=========================================\n")
  cat(sprintf("Distance   : [%s]\n", compare_label))
  cat(sprintf("Compare    : [%s] vs [%s]\n\n", tier_var1, tier_var2))
  
  cat(sprintf("Coef 1 (%s) : % .5f\n", tier_var1, b1))
  cat(sprintf("Coef 2 (%s) : % .5f\n", tier_var2, b2))
  cat(sprintf("Difference  : % .5f\n", diff_b))
  cat("-----------------------------------------\n")
  cat(sprintf("Z-Statistic : %.2f\n", z_stat))
  cat(sprintf("P-value     : %s\n", format.pval(p_value, digits = 5)))
  
  cat("\n* Econometric Note: Because the models are estimated separately, \n")
  cat("  this test assumes Cov(b1, b2) = 0. Since both models share the same \n")
  cat("  sample and outcome, the true covariance is likely positive. \n")
  cat("  Therefore, this is a CONSERVATIVE test (it overestimates the standard \n")
  cat("  error of the difference).\n")
  
  if(p_value < 0.05) {
    cat("\n => Reject H0: The two coefficients are statistically different.\n")
  } else {
    cat("\n => Cannot reject H0: The two coefficients are not statistically different.\n")
  }
  
  invisible(list(z_stat = z_stat, p_value = p_value, diff = diff_b))
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Algorithm: Grid search spatial relative to tiers ----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### ---- 1 parameter: Distance to tiers -----------------------

algo_grid_search_1D <- function(d_start, range, df, tier_var, ref_year,
                                outcome_var, indep_var, instrument_var = "pct_communes_irr_dep") {
  
  # Identify tiers and density for reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  d_end <- d_start + range
  
  # Create the range ("Within")
  df_temp <- df |> 
    mutate(temp_ca = factor(
      ifelse(.data[[tier_var_year]] >= d_start & .data[[tier_var_year]] < d_end, "Within", "Outside"), 
      levels = c("Outside", "Within") # "Outside" is the reference
    ))
  
  # IV regression formula
  formula_text <- sprintf("%s ~ 1 | %s | i(temp_ca, %s) ~ i(temp_ca, %s)", 
                          outcome_var, param_fe, indep_var, instrument_var)
  mod <- try(feols(
    as.formula(formula_text), 
    data    = df_temp, 
    weights = as.formula(paste("~", weight_col)), 
    cluster = param_cluster, 
    notes   = FALSE
  ), silent = TRUE)
  
  # Extract the coefficient "Within"
  if(!inherits(mod, "try-error")) {
    les_coeffs <- coeftable(mod)
    idx <- grep(paste0("(?=.*Within)(?=.*", indep_var, ")"), rownames(les_coeffs), perl = TRUE)
    
    if(length(idx) > 0) {
      res <- les_coeffs[idx[1], ]
      return(tibble(
        half_range = d_start + (range / 2),
        d_min = d_start,
        d_max = d_end,
        estimate = res["Estimate"],
        std_error = res["Std. Error"],
        p_val = res["Pr(>|t|)"]
      ))
    }
  }
  return(tibble(half_range = d_start + (range / 2), d_min = d_start, d_max = d_end, estimate = NA, std_error = NA, p_val = NA))
}


### ---- 2 parameters: Distance size of tiers -----------------

algo_grid_search_2D <- function(d_max, tier_var, ref_year, nom_population, df, 
                                outcome_var, indep_var, instrument_var = "pct_communes_irr_dep") {
  
  # Identify tiers and density for reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  # Define the treated variables: must respect both conditions
  df_temp <- df |> 
    mutate(temp_ca = factor(
      ifelse(.data[[tier_var_year]] <= d_max, "Treated", "Control"), 
      levels = c("Control", "Treated")
    ))
  
  # Verify that the number of treated observations is sufficient
  nb_traitees <- sum(df_temp$temp_ca == "Treated", na.rm = TRUE)
  if(nb_traitees < 1000) {
    return(tibble(seuil_dist = d_max, population_label = nom_population, estimate = NA, std_error = NA, p_val = NA))
  }
  
  # IV regression formula
  formula_text <- sprintf("%s ~ 1 | %s | i(temp_ca, %s, ref='Control') ~ i(temp_ca, %s, ref='Control')", 
                          outcome_var, param_fe, indep_var, instrument_var)
  
  mod <- try(feols(
    as.formula(formula_text), 
    data    = df_temp, 
    weights = as.formula(paste("~", weight_col)), 
    cluster = param_cluster, 
    notes   = FALSE, 
    warn    = FALSE
  ), silent = TRUE)
  
  # Extract the coefficient "Treated"
  if(!inherits(mod, "try-error")) {
    les_coeffs <- try(coeftable(mod), silent = TRUE)
    
    if(!inherits(les_coeffs, "try-error")) {
      idx <- grep(paste0("(?=.*Treated)(?=.*", indep_var, ")"), rownames(les_coeffs), perl = TRUE)
      
      if(length(idx) > 0) {
        res <- les_coeffs[idx[1], ]
      
        # If the standard error is not zero (no co-linearity)
        if(!is.nan(res["Std. Error"])) {
          f_stat_val <- NA
          f_test <- try(fitstat(mod, "ivf1", simplify = TRUE), silent = TRUE)
          if(!inherits(f_test, "try-error") && !is.null(f_test$stat)) {
            f_stat_val <- f_test$stat
          }
          
          return(tibble(
            seuil_dist = d_max,
            population_label = nom_population,
            estimate = res["Estimate"],
            std_error = res["Std. Error"],
            p_val = res["Pr(>|t|)"],
            f_stat = f_stat_val
      ))
        
        }
      }
    }
  }
  
  return(tibble(seuil_dist = d_max, population_label = nom_population, 
                estimate = NA, std_error = NA, p_val = NA, f_stat = NA))
}

### ---- Graphs for spatial grid search -------------------------------

#### ---- Graph 1: Rolling window relative to distance to tiers -------

plot_rolling_window_1d <- function(df, param_tier, ref_year, param_outcome, param_indep, param_range, 
                                   y_limits = c(-0.8, 0.2),
                                   file_name = NULL) {
  
  clean_tier_name <- gsub("_", " ", gsub("dist_nearest_", "", param_tier))
  
  p <- ggplot(df, aes(x = half_range, y = estimate)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 1) +                       
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.2, fill = "#2C3E50") +   
    geom_line(color = "#2C3E50", linewidth = 1.2) +                                    
    geom_point(aes(fill = p_val < 0.05), shape = 21, size = 3, color = "white", stroke = 1) +
    scale_fill_manual(values = c("TRUE" = "#E74C3C", "FALSE" = "gray70"), 
                      name = "Significatif (p < 0.05)") +
    coord_cartesian(ylim = y_limits) +
    theme_minimal(base_size = 14) +
    labs(
      title    = sprintf("Spatial heterogeneity of the effect on %s", param_outcome),
      subtitle = sprintf("Rolling window of %d km | Reference: Cities %s (%s)", param_range, clean_tier_name, ref_year),
      x        = sprintf("Distance to urban center [%s]", clean_tier_name),
      y        = sprintf("Estimated IV coefficient (%s)", param_indep)
    ) +
    scale_x_continuous(breaks = seq(0, 120, by = 10)) +
    theme(legend.position = "bottom")
  
  print(p)
  
  # Save if a file_name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".png")
    full_path <- file.path(folder_graph, file_name_year)
    
    ggsave(filename = full_path, plot = p, width = 10, height = 6, dpi = 300, bg = "white")
    cat("--> Graph 1D saved in:", full_path, "\n")
  }
  
  return(invisible(p))
}

#### ---- Graph 2: Heatmap with distance and city size ----

plot_heatmap_2d <- function(df, ref_year, param_outcome, param_indep, file_name = NULL, cap_quantile = 0.9) {
  
  # Limit the color scale for extreme values
  max_val <- quantile(abs(df$estimate), probs = cap_quantile, na.rm = TRUE)
  # Make non-significant values more transparent
  df$is_significant <- trimws(df$signif_star) != ""
  threshold_text_color <- max_val * 0.5
  
  p <- ggplot(df, aes(x = factor(seuil_dist), y = population_label, fill = estimate)) +
    geom_tile(aes(alpha = ifelse(is_significant, 1, 0.4)), color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.4f\n%s", estimate, signif_star)),
             color = ifelse(abs(df$estimate) > threshold_text_color, "white", "black"), 
             size = 3.5) +
    
    scale_fill_gradient2(low = "#C44E52", mid = "white", high = "#4C72B0", midpoint = 0, 
                         limits = c(-max_val, max_val), 
                         oob = scales::squish,
                         name = "Estimated\ncoefficient") +
    
    scale_alpha_identity() +
    
    theme_minimal(base_size = 14) +
    labs(
      title    = sprintf("Heatmap relative to distance and city size (Ref: %s)", ref_year),
      subtitle = sprintf("Effect of %s on %s", param_indep, param_outcome),
      x        = "Maximum distance threshold to urban center (km)",
      y        = "Minimum population threshold of urban center"
    ) +
  
    theme(
      panel.grid  = element_blank(),
      axis.text   = element_text(face = "bold"),
      axis.text.x = element_text(vjust = 5) 
    )
  
  print(p)
  
  # Save if a file_name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, ".png")
    full_path <- file.path(folder_graph, file_name_year)
    
    ggsave(filename = full_path, plot = p, width = 10, height = 6, dpi = 300, bg = "white")
    cat("--> Heatmap 2D saved in:", full_path, "\n")
  }
  
  return(invisible(p))
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Discrete IV with bootstrapped clusters (distance bins) --------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# With Julia Connector (does not work) ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
run_spatial_bins_boot <- function(df, tier_var, tier_label = NULL, ref_year, 
                                  dist_breaks, dist_labels, outcome_type, indep_var,
                                  instrument_var = "pct_communes_irr_dep", cluster_var = "DEP",
                                  B = 9999, seed = 1, verbose = TRUE) {
  
  # Identify tiers and density of the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  # Use helper functions to define outcomes
  outcomes        <- get_outcome_type(outcome_type)
  variables_y     <- outcomes$vars
  dict_vars       <- outcomes$dict
  # Create distance bins (variable zone_geo)
  df$zone_geo <- cut(df[[tier_var_year]], breaks = dist_breaks, labels = dist_labels)
  bin_levels <- levels(df$zone_geo)
  # Clean bins' names
  sanitize_bin <- function(x) {
    x <- gsub("<", "lt", x)
    x <- gsub(">", "gt", x)
    x <- gsub("-", "_", x)
    x
  }
  bin_safe <- sanitize_bin(bin_levels)
  
  # Build interacted regressors (with zone_geo)
  X_mat <- sapply(bin_levels, function(b) as.numeric(df$zone_geo == b) * df[[indep_var]])
  Z_mat <- sapply(bin_levels, function(b) as.numeric(df$zone_geo == b) * df[[instrument_var]])
  colnames(X_mat) <- paste0("X_", bin_safe)
  colnames(Z_mat) <- paste0("Z_", bin_safe)
  # Define fixed effects
  f_region_annee <- interaction(df$region, df$annee, drop = TRUE)
  f_dist_annee   <- interaction(df$zone_geo, df$annee, drop = TRUE)
  fe_df <- data.frame(
    region_annee = f_region_annee,
    zone_stable  = df$zone_stable,
    dist_annee   = f_dist_annee
  )
  # Evaluate the expression for each outcome
  Y_mat <- sapply(variables_y, function(v) eval(parse(text = v), envir = df))
  colnames(Y_mat) <- paste0("Y_", seq_along(variables_y))
  
  # Demean Y + X + Z
  to_demean <- cbind(Y_mat, X_mat, Z_mat)
  dm <- demean(X = to_demean, f = fe_df, weights = df[[weight_col]], na.rm = TRUE)
  dm <- as.data.frame(dm)
  dm$DEP <- df[[cluster_var]][as.numeric(rownames(dm))]
  
  set.seed(seed)
  if (requireNamespace("dqrng", quietly = TRUE)) dqrng::dqset.seed(seed)
  
  rhs_X <- paste0("X_", bin_safe, collapse = " + ")
  rhs_Z <- paste0("Z_", bin_safe, collapse = " + ")
  if (verbose) {
    cat("\n========================================================================\n")
    cat(" Spatial IV Bootstrap (Bins) | Ref:", tier_label, "| Year:", ref_year, "\n")
    cat(" Outcome type:", outcome_type, "| Indep Var:", indep_var, "\n")
    cat("========================================================================\n")
  }
  
  # Loop for the outcomes
  boot_all <- lapply(seq_along(variables_y), function(j) {
    y_name <- paste0("Y_", j)
    if (verbose) cat("\n-> Bootstrapping:", dict_vars[variables_y[j]], "...\n")
    form <- as.formula(paste0(y_name, " ~ 0 + ", rhs_X, " | 0 + ", rhs_Z))
    iv_fit <- ivreg::ivreg(form, data = dm)
    boot_bins <- lapply(paste0("X_", bin_safe), function(p) {
      boottest(object = iv_fit, param = p, clustid = "DEP", B = B, type = "rademacher")
    })
    names(boot_bins) <- bin_labels <- bin_levels
    boot_bins
  })
  # Rename each outcome
  names(boot_all) <- unname(dict_vars[variables_y])
  
  return(boot_all)
}


# Without Julia Connector ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

wild_cluster_boot_feols <- function(mod, cluster_var, data, params = NULL,
                                    B = 999, weight_type = "rademacher",
                                    seed = 1, verbose = TRUE) {
  
  set.seed(seed)
  
  # Coefficients testés par défaut : toutes les interactions zone_geo
  if (is.null(params)) {
    params <- grep("zone_geo", names(coef(mod)), value = TRUE)
  }
  
  y_hat      <- fitted(mod)
  resid_orig <- residuals(mod)
  y_name     <- all.vars(formula(mod))[1]
  
  clusters        <- data[[cluster_var]]
  unique_clusters <- unique(clusters)
  G               <- length(unique_clusters)
  
  coef_orig <- coef(mod)[params]
  se_orig   <- se(mod)[params]
  t_orig    <- coef_orig / se_orig
  
  t_boot <- matrix(NA_real_, nrow = B, ncol = length(params),
                   dimnames = list(NULL, params))
  
  for (b in seq_len(B)) {
    
    w_cluster <- if (weight_type == "rademacher") {
      sample(c(-1, 1), G, replace = TRUE)
    } else if (weight_type == "mammen") {
      p    <- (sqrt(5) + 1) / (2 * sqrt(5))
      vals <- c(-(sqrt(5) - 1) / 2, (sqrt(5) + 1) / 2)
      sample(vals, G, replace = TRUE, prob = c(p, 1 - p))
    } else stop("weight_type doit etre 'rademacher' ou 'mammen'")
    
    names(w_cluster) <- unique_clusters
    w_i <- w_cluster[as.character(clusters)]
    
    data_b <- data
    data_b[[y_name]] <- y_hat + w_i * resid_orig
    
    mod_b <- tryCatch(update(mod, data = data_b), error = function(e) NULL)
    if (is.null(mod_b)) next  # sécurité : un tirage peut faire perdre le plein rang
    
    cb <- coef(mod_b)[params]
    sb <- se(mod_b)[params]
    t_boot[b, ] <- (cb - coef_orig) / sb
    
    if (verbose && b %% 100 == 0) cat("  ...", b, "/", B, "\n")
  }
  
  res <- data.frame(
    param    = params,
    estimate = coef_orig,
    se_clust = se_orig,
    t_orig   = t_orig,
    p_boot   = sapply(seq_along(params), function(j)
      mean(abs(t_boot[, j]) >= abs(t_orig[j]), na.rm = TRUE)),
    ci_low   = coef_orig - apply(t_boot, 2, quantile, probs = 0.975, na.rm = TRUE) * se_orig,
    ci_high  = coef_orig - apply(t_boot, 2, quantile, probs = 0.025, na.rm = TRUE) * se_orig,
    row.names = NULL
  )
  
  list(summary = res, t_boot = t_boot)
}


# ///////////////////////////////////////////////////////////////
# 2SRI: Two-Stage Residual Inclusion (fonction de contrôle) -----
# ///////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2SRI (IV) with continuous measure with polynomial distance ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_spatial_quad_2SRI <- function(df, tier_var, ref_year, tier_label, 
                                  outcome_type, indep_var, instrument_var = "pct_communes_irr_dep") {
  
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col <- paste0("density_", ref_year)
  
  outcomes        <- get_outcome_type(outcome_type)
  variables_y     <- outcomes$vars
  
  # Create the squared distance 
  tier_var_sq <- paste0(tier_var_year, "_sq")
  df[[tier_var_sq]] <- df[[tier_var_year]]^2
  
  # Create the interaction variables
  endo_lin <- paste0(indep_var, "_x_", tier_var_year)
  endo_sq  <- paste0(indep_var, "_x_", tier_var_sq)
  inst_lin <- paste0(instrument_var, "_x_", tier_var_year)
  inst_sq  <- paste0(instrument_var, "_x_", tier_var_sq)
  
  df[[endo_lin]] <- df[[indep_var]] * df[[tier_var_year]]
  df[[endo_sq]]  <- df[[indep_var]] * df[[tier_var_sq]]
  df[[inst_lin]] <- df[[instrument_var]] * df[[tier_var_year]]
  df[[inst_sq]]  <- df[[instrument_var]] * df[[tier_var_sq]]
  
  instruments_formula <- sprintf("%s + %s + %s", instrument_var, inst_lin, inst_sq)
  
  cat("\n========================================================================\n")
  cat(" Control Function IV (2SRI) | Ref:", tier_label, "| Year:", ref_year, "\n")
  cat("========================================================================\n\n")
  
  # --- FIRST STAGES ---
  cat("Running 1st stages to extract residuals...\n")
  
  form_fs1 <- as.formula(sprintf("%s ~ %s | %s", indep_var, instruments_formula, param_fe))
  fs1 <- feols(form_fs1, weights = as.formula(paste("~", weight_col)), data = df)
  df$resid_1 <- resid(fs1, na.rm = FALSE)
  
  form_fs2 <- as.formula(sprintf("%s ~ %s | %s", endo_lin, instruments_formula, param_fe))
  fs2 <- feols(form_fs2, weights = as.formula(paste("~", weight_col)), data = df)
  df$resid_2 <- resid(fs2, na.rm = FALSE)
  
  form_fs3 <- as.formula(sprintf("%s ~ %s | %s", endo_sq, instruments_formula, param_fe))
  fs3 <- feols(form_fs3, weights = as.formula(paste("~", weight_col)), data = df)
  df$resid_3 <- resid(fs3, na.rm = FALSE)
  
  # --- SECOND STAGE ---
  cat("Running 2nd stage with residuals...\n")
  
  y_text <- paste(variables_y, collapse = ", ")
  
  # The second stage includes the endogenous variable and the residuals.
  form_ss <- as.formula(sprintf(
    "c(%s) ~ %s + %s + %s + resid_1 + resid_2 + resid_3 | %s",
    y_text, indep_var, endo_lin, endo_sq, param_fe
  ))
  
  mod_ss <- feols(
    form_ss,
    weights = as.formula(paste("~", weight_col)), 
    cluster = param_cluster,
    data    = df
  )
  
  print(etable(mod_ss, fitstat = ~ n))
  cat("\nNote : The significativity of resid_1, resid_2 et resid_3 indicates whether ther is endogeneity.\n")
}

# ///////////////////////////////////////////////////////////////
# PLOTS ---------------------------------------------------------
# ///////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Plot IV: Comparing sectors for a single tier -----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ 

plot_spatial_bins <- function(df_results, tier_label, exclude_under_10km = FALSE,
                              file_name = NULL) {
  
  # Filter the first bin (< 10km) if TRUE
  if (exclude_under_10km) {
    df_results <- df_results |> 
      dplyr::filter(!grepl("<", distance))
  }
  
  # Prepare the data
  df_plot <- df_results |>
    dplyr::mutate(
      # Rename sectors and select the order
      sector = dplyr::case_when(
        grepl("agriculture", sector, ignore.case = TRUE) ~ "Agriculture",
        grepl("secondary", sector, ignore.case = TRUE)   ~ "Industry",
        grepl("tertiaire", sector, ignore.case = TRUE)   ~ "Services",
        grepl("total", sector, ignore.case = TRUE)       ~ "Total",
        TRUE ~ sector
      ),
      # Select the order of the sectors
      sector = factor(sector, levels = c("Total", "Agriculture", "Industry", "Services")),
      
      # Modify the labels for distance and select the order
      distance = gsub("_", " - ", distance),
      distance = ifelse(!grepl("km", distance), paste0(distance, " km"), distance),
      distance = factor(distance, levels = unique(distance)),
      
      # Compute confidence interval (90%) - 1.96 pour 95%
      ci_lower = coef - 1.645 * se,
      ci_upper = coef + 1.645 * se,
      
      # Identify if the result is significative
      significance = ifelse(ci_lower > 0 | ci_upper < 0, "Significant", "Not significant")
    )
  
  # Create the plot with ggplot2
  p <- ggplot2::ggplot(df_plot, aes(x = distance, y = coef, color = sector, group = sector)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    
    # Dots and confidence intervals
    geom_pointrange(aes(ymin = ci_lower, ymax = ci_upper, shape = significance), 
                    position = position_dodge(width = 0.5), size = 1.2, linewidth = 1.2) +
    
    # Lines between the dots
    geom_line(position = position_dodge(width = 0.5), linetype = "dotted", linewidth = 1) +
    
    scale_color_manual(values = c("Total"       = "darkred",
                                  "Agriculture" = "chartreuse3", 
                                  "Industry"    = "blue2", 
                                  "Services"    = "chocolate3")) +
    
    # Shape depending on the significance: circle or triangle
    scale_shape_manual(values = c("Significant" = 16, "Not significant" = 17)) +
    
    labs(
      title = paste("Effect of irrigation points by distance to", tier_label),
      x = "Distance to the nearest city",
      y = "p.p. change in employment",
      color = "Sector",
      shape = "Significance (90%)"
    ) +
    
    theme_minimal(base_size = 20) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
      panel.grid.minor = element_blank(),
      
      axis.text = element_text(size = 16),
      axis.title.x = element_text(size = 20, face = "bold", margin = margin(t = 15)),
      axis.title.y = element_text(size = 20, face = "bold"),
      
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 18),
      legend.spacing.y = unit(0.0, "cm"),
      #legend.margin = margin(t = 0, b = 0),
      legend.box.spacing = unit(0.2, "cm")
    )
  
  if (!is.null(file_name)) {
    file_name_ext <- paste0(tools::file_path_sans_ext(file_name), ".png")
    full_path <- file.path(folder_graph, file_name_ext)
    
    ggplot2::ggsave(filename = full_path, plot = p, width = 10, height = 6, dpi = 300, bg = "white")
    cat("--> Plot IV (discrete bins) saved in:", full_path, "\n")
  }
  
  return(p)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Plot IV: Comparing tiers for a single sector -----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Comparing tiers for total employment (log only)

plot_spatial_tiers_total <- function(df_combined, exclude_under_10km = FALSE, file_name = NULL) {

  df_plot <- df_combined |>
    dplyr::filter(grepl("emploi_total", sector, ignore.case = TRUE))
  
  # Filter the first bin (< 10km) if TRUE
  if (exclude_under_10km) {
    df_plot <- df_plot |>
      dplyr::filter(!grepl("<", distance))
  }
  
  # Prepare the data
  df_plot <- df_plot |>
    dplyr::mutate(
      # Simplification radicale : On force 3 catégories propres pour toutes les villes.
      # Tout ce qui contient "50" ou "100" dans l'ancien nom finira dans ">50 km".
      distance_clean = dplyr::case_when(
        grepl("<25", distance) ~ "<25 km",
        grepl("25_50", distance) ~ "25-50 km",
        grepl("50", distance) | grepl("100", distance) ~ ">50 km",
        TRUE ~ distance
      ),
      # On force l'ordre d'affichage sur l'axe X
      distance_clean = factor(distance_clean, levels = c("<25 km", "25-50 km", ">50 km")),
      
      # Ordering and renaming city tiers
      tier = factor(tier, 
                    levels = c("> 250k", "> 100k", "> 20k"),
                    labels = c("Major cities (> 250k)", "Intermediate cities (> 100k)", "Towns (> 20k)")),
      
      # Compute confidence interval (90%) - 1.645 multiplier
      ci_lower = coef - 1.645 * se,
      ci_upper = coef + 1.645 * se,
      
      significance = ifelse(ci_lower > 0 | ci_upper < 0, "Significant", "Not significant")
    )
  
  # Create the plot with ggplot2
  p <- ggplot2::ggplot(df_plot, aes(x = distance_clean, y = coef, color = tier, group = tier)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    
    # Dots and confidence intervals
    geom_pointrange(aes(ymin = ci_lower, ymax = ci_upper, shape = significance), 
                    position = position_dodge(width = 0.5), size = 1.2, linewidth = 1.2) +
    
    # Lines between the dots
    geom_line(position = position_dodge(width = 0.5), linetype = "dotted", linewidth = 1) +
    
    # Custom colors for the tiers (adjust to your preference)
    scale_color_manual(values = c("Towns (> 20k)"                  = "tan1", 
                                  "Intermediate cities (> 100k)" = "firebrick2", 
                                  "Major cities (> 250k)"        = "firebrick4")) +
    
    scale_shape_manual(values = c("Significant" = 16, "Not significant" = 17)) +
    
    labs(
      title = "Effect of irrigation points on total employment",
      x = "Distance to the nearest city",
      y = "% change in employment",
      color = "City size (tier)",
      shape = "Significance (90%)"
    ) +
    
    theme_minimal(base_size = 20) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
      panel.grid.minor = element_blank(),
      
      axis.text = element_text(size = 16),
      axis.title.x = element_text(size = 20, face = "bold", margin = margin(t = 15)),
      axis.title.y = element_text(size = 20, face = "bold"),
      
      legend.position = "bottom",
      legend.box = "vertical",
      legend.spacing.y = unit(0.05, "cm"),
      legend.spacing.x = unit(0.1, "cm")
    )
  
  # Save the plot 
  if (!is.null(file_name)) {
    file_name_ext <- paste0(tools::file_path_sans_ext(file_name), ".png")
    full_path <- file.path(folder_graph, file_name_ext)
    
    ggplot2::ggsave(filename = full_path, plot = p, width = 11, height = 8, dpi = 300, bg = "white")
    cat("--> Plot IV (tiers comparison) saved in:", full_path, "\n")
  }
  
  return(p)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Plot IV: Keeping one sector visible --------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plot_spatial_bins_filtered <- function(df_results, tier_label, exclude_under_10km = FALSE,
                                       file_name = NULL, 
                                       visible_sectors = c("Total", "Agriculture", "Industry", "Services")) {
  
  # Filter the first bin (< 10km) if TRUE
  if (exclude_under_10km) {
    df_results <- df_results |> 
      dplyr::filter(!grepl("<", distance))
  }
  
  # Prepare the data
  df_plot <- df_results |>
    dplyr::mutate(
      # Rename sectors and select the order
      sector = dplyr::case_when(
        grepl("agriculture", sector, ignore.case = TRUE) ~ "Agriculture",
        grepl("secondary", sector, ignore.case = TRUE)   ~ "Industry",
        grepl("tertiaire", sector, ignore.case = TRUE)   ~ "Services",
        grepl("total", sector, ignore.case = TRUE)       ~ "Total",
        TRUE ~ sector
      ),
      sector = factor(sector, levels = c("Total", "Agriculture", "Industry", "Services")),
      
      # Modify the labels for distance and select the order
      distance = gsub("_", " - ", distance),
      distance = ifelse(!grepl("km", distance), paste0(distance, " km"), distance),
      distance = factor(distance, levels = unique(distance)),
      
      # Compute confidence interval (90%) - 1.645 pour 90%
      ci_lower = coef - 1.645 * se,
      ci_upper = coef + 1.645 * se,
      
      # Identify if the result is significative
      significance = ifelse(ci_lower > 0 | ci_upper < 0, "Significant", "Not significant"),
      
      # Determine opacity based on chosen visible sectors
      sector_alpha = ifelse(sector %in% visible_sectors, 1, 0)
    )
  
  # Create the plot with ggplot2
  p <- ggplot2::ggplot(df_plot, aes(x = distance, y = coef, color = sector, group = sector, alpha = sector_alpha)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    
    geom_pointrange(aes(ymin = ci_lower, ymax = ci_upper, shape = significance), 
                    position = position_dodge(width = 0.5), size = 1.2, linewidth = 1.2) +
    
    # Lines between the dots
    geom_line(position = position_dodge(width = 0.5), linetype = "dotted", linewidth = 1) +
    
    scale_color_manual(values = c("Total"       = "darkred",
                                  "Agriculture" = "chartreuse3", 
                                  "Industry"    = "blue2", 
                                  "Services"    = "chocolate3")) +
    
    scale_alpha_identity(guide = "none") +
    
    scale_shape_manual(values = c("Significant" = 16, "Not significant" = 17)) +
    
    guides(
      color = guide_legend(override.aes = list(linetype = "blank", shape = 16, size = 1.2, alpha = 1)),
      shape = guide_legend(override.aes = list(size = 1.2, alpha = 1))
    ) +
    
    labs(
      title = paste("Labor reallocation by distance to", tier_label),
      x = "Distance to the nearest town",
      y = "Estimated effect (IHS)", 
      color = "Sector",
      shape = "Significance (90%)"
    ) +
    
    theme_minimal(base_size = 20) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
      panel.grid.minor = element_blank(),
      
      axis.text = element_text(size = 16),
      axis.title.x = element_text(size = 20, face = "bold", margin = margin(t = 15)),
      axis.title.y = element_text(size = 20, face = "bold"),
      
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 18),
      legend.spacing.y = unit(0.0, "cm"),
      legend.box.spacing = unit(0.2, "cm")
    )
  
  if (!is.null(file_name)) {
    file_name_ext <- paste0(tools::file_path_sans_ext(file_name), ".png")
    full_path <- file.path(folder_graph, file_name_ext)
    
    ggplot2::ggsave(filename = full_path, plot = p, width = 10, height = 8, dpi = 300, bg = "white")
    cat("--> Plot IV (discrete bins) saved in:", full_path, "\n")
  }
  
  return(p)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Plot IV: Compare small and major cities ----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plot_spatial_comparison <- function(df_combined, file_name = NULL, 
                                    visible_sectors = c("Total", "Agriculture", "Industry", "Services")) {
  
  message("1. Début de la fonction...")
  message("-> Lignes avant filtrage : ", nrow(df_combined))
  
  # 1. Préparation des données
  df_plot <- df_combined |>
    dplyr::filter(tier %in% c("> 20k", "> 250k")) 
  
  message("-> Lignes après filtre Tier : ", nrow(df_plot))
  
  df_plot <- df_plot |>
    dplyr::filter(grepl("<25|>50", distance))
  
  message("-> Lignes après filtre Distance : ", nrow(df_plot))
  
  if(nrow(df_plot) == 0) {
    stop("ERREUR : Le tableau est vide ! Vérifie l'orthographe de tes distances et tiers.")
  }
  
  df_plot <- df_plot |>
    dplyr::mutate(
      sector = dplyr::case_when(
        grepl("agriculture", sector, ignore.case = TRUE) ~ "Agriculture",
        grepl("secondary", sector, ignore.case = TRUE)   ~ "Industry",
        grepl("tertiaire", sector, ignore.case = TRUE)   ~ "Services",
        grepl("total", sector, ignore.case = TRUE)       ~ "Total",
        TRUE ~ sector
      ),
      sector = factor(sector, levels = c("Total", "Agriculture", "Industry", "Services")),
      
      distance = gsub("_", " - ", distance),
      distance = ifelse(!grepl("km", distance), paste0(distance, " km"), distance),
      distance = factor(distance, levels = unique(distance)),
      
      tier_label = ifelse(tier == "> 20k", "Small Towns (>20k)", "Major Cities (>250k)"),
      tier_label = factor(tier_label, levels = c("Small Towns (>20k)", "Major Cities (>250k)")),
      
      ci_lower = coef - 1.645 * se,
      ci_upper = coef + 1.645 * se,
      significance = ifelse(ci_lower > 0 | ci_upper < 0, "Significant", "Not significant"),
      sector_alpha = ifelse(sector %in% visible_sectors, 1, 0)
    )
  
  message("2. Données prêtes. Création du graphique...")
  
  # 2. Création du graphique
  p <- ggplot2::ggplot(df_plot, aes(x = distance, y = coef, color = sector, group = sector, alpha = sector_alpha)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    geom_pointrange(aes(ymin = ci_lower, ymax = ci_upper, shape = significance), 
                    position = position_dodge(width = 0.5), size = 1.2, linewidth = 1.2, show.legend = FALSE) +
    geom_line(position = position_dodge(width = 0.5), linetype = "dotted", linewidth = 1, show.legend = FALSE) +
    facet_wrap(~ tier_label) +
    scale_color_manual(values = c("Total"       = "darkred",
                                  "Agriculture" = "chartreuse3", 
                                  "Industry"    = "blue2", 
                                  "Services"    = "chocolate3")) +
    scale_alpha_identity() +
    scale_shape_manual(values = c("Significant" = 16, "Not significant" = 17)) +
    labs(
      title = "Structural Reallocation: Small Towns vs. Major Cities",
      x = "Distance to the nearest city",
      y = "Estimated effect (IHS)",
      color = "Sector",
      shape = "Significance (90%)"
    ) +
    theme_minimal(base_size = 20) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = 16),
      axis.title.x = element_text(size = 20, face = "bold", margin = margin(t = 15)),
      axis.title.y = element_text(size = 20, face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 18),
      legend.spacing.y = unit(0.0, "cm"),
      legend.box.spacing = unit(0.2, "cm"),
      strip.text = element_text(size = 18, face = "bold", color = "black"),
      strip.background = element_rect(fill = "gray90", color = NA)
    )
  
  # 3. Sauvegarde
  message("3. Tentative de sauvegarde...")
  if (!dir.exists(folder_graph)) {
    dir.create(folder_graph, recursive = TRUE)
    message("-> Le dossier folder_graph n'existait pas. Il a été créé.")
  }
  
  if (!is.null(file_name)) {
    file_name_ext <- paste0(tools::file_path_sans_ext(file_name), ".png")
    full_path <- file.path(folder_graph, file_name_ext)
    
    ggplot2::ggsave(filename = full_path, plot = p, width = 14, height = 6, dpi = 300, bg = "white")
    message("✅ SUCCÈS ! Plot enregistré sous : ", full_path)
  }
  return(p)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Plot: Focus on Isolated Areas (>50km) by Sector --------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plot_isolated_areas <- function(df_combined, file_name = "plot_isolated_areas",
                                visible_sectors = c("Total", "Agriculture", "Industry", "Services")) {
  
  # 1. Préparation des données (Filtre strict sur la zone >50km)
  df_plot <- df_combined |>
    dplyr::filter(
      grepl(">50", distance),
      tier %in% c("> 20k", "> 250k") # Filtre pour exclure Intermediate
    ) |>
    dplyr::mutate(
      sector = dplyr::case_when(
        grepl("agriculture", sector, ignore.case = TRUE) ~ "Agriculture",
        grepl("secondary", sector, ignore.case = TRUE)   ~ "Industry",
        grepl("tertiaire", sector, ignore.case = TRUE)   ~ "Services",
        grepl("total", sector, ignore.case = TRUE)       ~ "Total",
        TRUE ~ sector
      ),
      sector = factor(sector, levels = c("Total", "Agriculture", "Industry", "Services")),
      
      tier = factor(tier, 
                    levels = c("> 20k", "> 250k"),
                    labels = c("Small towns (> 20k)", "Major cities (> 250k)")),
      
      ci_lower = coef - 1.645 * se,
      ci_upper = coef + 1.645 * se,
      significance = ifelse(ci_lower > 0 | ci_upper < 0, "Significant", "Not significant"),
      
      sector_alpha = ifelse(sector %in% visible_sectors, 1, 0)
    )
  
  # 2. Création du graphique
  p <- ggplot2::ggplot(df_plot, aes(x = sector, y = coef, color = sector, alpha = sector_alpha)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    
    # Points et intervalles
    geom_pointrange(aes(ymin = ci_lower, ymax = ci_upper, shape = significance), 
                    size = 1.2, linewidth = 1.5) +
    
    # Diviser par taille de ville
    facet_wrap(~ tier, ncol = 2) +
    
    # Couleurs par secteur
    scale_color_manual(values = c("Total"       = "darkred",
                                  "Agriculture" = "chartreuse3", 
                                  "Industry"    = "blue2", 
                                  "Services"    = "chocolate3")) +
    
    scale_alpha_identity(guide = "none") +
    
    scale_shape_manual(values = c("Significant" = 16, "Not significant" = 17)) +
    
    guides(
      color = guide_legend(override.aes = list(linetype = "blank", shape = 16, size = 1.2, alpha = 1)),
      shape = guide_legend(override.aes = list(size = 1.2, alpha = 1))
    ) +
    
    coord_cartesian(ylim = c(-0.25, 0.25)) + 
    
    labs(
      title = "Labor reallocation in isolated areas (>50 km)",
      x = "",
      y = "Estimated effect (IHS)",
      color = "Sector",
      shape = "Significance (90%)"
    ) +
    
    theme_minimal(base_size = 20) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22, margin = margin(b = 15)),
      plot.subtitle = element_text(hjust = 0.5, size = 16, color = "gray40", margin = margin(b = 15)),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      
      axis.text.x = ggplot2::element_blank(),
      axis.text.y = element_text(size = 16),
      axis.title.y = element_text(size = 20, face = "bold", margin = margin(r = 15)),
      
      # Blocs gris autour des sous-titres des facettes
      strip.text = element_text(size = 16, face = "bold", color = "black"),
      strip.background = ggplot2::element_rect(fill = "gray80", color = "black", linewidth = 1),
      
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1),
      panel.spacing = unit(2, "lines"), # Augmente l'espace entre les deux graphiques
      
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 18),
      legend.spacing.y = unit(0.0, "cm"),
      legend.box.spacing = unit(0.2, "cm")
    )
  
  # 3. Sauvegarde
  if (!is.null(file_name)) {
    file_name_ext <- paste0(tools::file_path_sans_ext(file_name), ".png")
    full_path <- file.path(folder_graph, file_name_ext)
    ggplot2::ggsave(filename = full_path, plot = p, width = 12, height = 8, dpi = 300, bg = "white")
    cat("--> Plot 'Isolated Areas' enregistré sous :", full_path, "\n")
  }
  
  return(p)
}

