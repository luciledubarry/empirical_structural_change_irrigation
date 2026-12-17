# ////////////////////////////////////////////////////////////////////////
# Regress spatial heterogeneity relative to tiers (size and distance) ----
# Instrument: IV donut (extensive + intensive)
# ////////////////////////////////////////////////////////////////////////

here::i_am("R/03_estimations/iv_donut.R")

library(readr); library(fixest); library(dplyr); library(tidyr); library(ivreg)
source(here::here("R", "03_estimations", "functions_iv.R"))

# Import panel with IV
panel_iv <- readRDS(here::here("data", "processed", "panel_iv_donut.rds"))

"Main specification: estimation Additional-controls from iv_tiers.R"

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Functions --------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ---- Sample options shared by the IV functions ------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# post_2006      : FALSE = whole period (1968-2022) | TRUE = years >= 2006 only
# filter_agri_5p : TRUE  = keep zones with agricultural share in `ref_year` > threshold
# Both default to FALSE = no restriction.

select_iv_sample <- function(df, ref_year = 1968, post_2006 = FALSE,
                             filter_agri_5p = FALSE, agri_threshold = 0.05) {
  
  n_start <- nrow(df)
  
  if (filter_agri_5p) {
    agri_var <- paste0("agriculture_share_", ref_year)
    stopifnot(agri_var %in% names(df))
    # Shares may be stored in [0, 1] or in percent [0, 100]
    scale_sh <- if (max(df[[agri_var]], na.rm = TRUE) > 1.5) 100 else 1
    keep <- !is.na(df[[agri_var]]) & df[[agri_var]] > agri_threshold * scale_sh
    df   <- df[keep, ]
  }
  
  if (post_2006) {
    df <- df[as.numeric(as.character(df$annee)) >= 2006, ]
  }
  
  cat(sprintf("Sample: %s obs. kept out of %s\n",
              format(nrow(df), big.mark = ","), format(n_start, big.mark = ",")))
  df
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ---- IV with discrete measure: Distance bins ---------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_spatial_bins <- function(df, tier_var, tier_label, ref_year, dist_breaks, dist_labels,
                             outcome_type, indep_var, instrument_var = "iv_ext",
                             controls = NULL, file_name = NULL,
                             post_2006 = FALSE,       # TRUE = keep years >= 2006 only
                             filter_agri_5p = FALSE,  # TRUE = drop zones with agri share <= 5% (ref_year)
                             use_weights = TRUE,      # TRUE = weights density_<ref_year> | FALSE = unweighted
                             fe = param_fe) {         # fixed effects (default: global param_fe)
  
  # Identify tiers and density of the reference year
  tier_var_year <- paste0(tier_var, "_", ref_year)
  weight_col    <- paste0("density_", ref_year)
  
  # Use helper functions for variables and labels
  outcomes        <- get_outcome_type(outcome_type)
  variables_y     <- outcomes$vars
  dict_vars       <- outcomes$dict
  label_indep     <- get_indep_var(indep_var)
  
  # Sample restrictions (period, agricultural share)
  df <- select_iv_sample(df, ref_year = ref_year,
                         post_2006 = post_2006, filter_agri_5p = filter_agri_5p)
  
  # Weights (NULL = unweighted)
  w_form <- if (use_weights) as.formula(paste("~", weight_col)) else NULL
  
  # Short description of the specification (printed, and appended to saved file names)
  spec_label <- paste0(
    if (post_2006) "2006-2022" else "full period",
    " | ", if (use_weights) paste("weights:", weight_col) else "unweighted",
    " | ", if (filter_agri_5p) "agri share > 5%" else "all zones"
  )
  spec_tag <- paste0(
    if (post_2006) "_post2006" else "",
    if (!use_weights) "_noW" else "",
    if (filter_agri_5p) "_agri5p" else ""
  )
  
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
  
  # Formula: c(y1, y2, y3) ~ controls | fe | i(zone_geo, indep_var) ~ i(zone_geo, instrument_var)
  formula_text <- sprintf("c(%s) ~ %s | %s | i(zone_geo, %s) ~ i(zone_geo, %s)",
                          y_text, exo_text, fe, indep_var, instrument_var)
  
  # Execute formula
  mod_bins <- feols(
    as.formula(formula_text),
    weights = w_form,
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
  cat(" Sample:", spec_label, "\n")
  cat("========================================================================\n\n")
  
  print(etable(
    mod_bins,
    fitstat = ~ n + ivf + ivwald + wh,   # ivf = iid first-stage F | ivwald = clustered (cluster = param_cluster)
    dict    = my_dict
  ))
  
  # Save the table if a file name is provided
  if (!is.null(file_name)) {
    file_name_year <- paste0(tools::file_path_sans_ext(file_name), "_", ref_year, spec_tag, ".tex")
    full_path <- file.path(folder_table, file_name_year)
    
    # Export table
    etable(mod_bins, fitstat = ~ n + ivf + ivwald, dict = my_dict, file = full_path, replace = TRUE)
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
  attr(df_results, "spec")   <- list(label = spec_label, tag = spec_tag, n_obs = nrow(df),
                                     post_2006 = post_2006, filter_agri_5p = filter_agri_5p,
                                     use_weights = use_weights, instrument = instrument_var)
  df_results$distance_brute <- NULL
  
  return(df_results)
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Regression with controls -----------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"Control for differential trends across municipalities with heterogeneous
initial characteristics, by interacting pre-treatment baseline characteristics (year 1968)
with time fixed effects -> Bustos (2026)
+ Weather controls (average per year)"

param_cluster = "DEP"

panel_iv <- panel_iv |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_250k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_250k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"
# annee[agriculture_share_1968] : Tendance temporelle selon le poids agriculture initial
# annee[secondary_share_1968] : Tendance temporelle selon le poids industrie initial

controls <- c(
  "precip_cumul_season",
  "swi_mean_season"
  # "share_femmes_actifs_1968",
  # "ratio_actifs_retraites_1968",
  # "share_bac_or_more_25_1968",
  # "share_bac_or_more_16_24_1968"
)

panel_restricted <- panel_iv |> filter(n_zones_rem_r20 > 0)

# instruments = iv_ext, iv_int_mean, iv_ext_r20 (or r40), iv_int_mean_r20 (or r40).

# unweighted, zones with agricultural share > 5% only
res_bins <- run_spatial_bins(
  df = panel_iv,
  tier_var = "dist_nearest_over_250k",
  tier_label = "Cities over 250k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25-50", ">50"),
  outcome_type = "asinh",             # "share" or "asinh"
  indep_var = "nb_points_IRR",
  instrument_var = "iv_ext",          # e.g. "iv_ext", "iv_ext_r40", "iv_int_mean_r20"
  controls = controls,
  post_2006 = FALSE,                  # TRUE = 2006-2022
  filter_agri_5p = FALSE,              # TRUE = agri share 1968 > 5%
  use_weights = TRUE                 # TRUE = density_1968
  # file_name = "IV_bins_Tier1_PTS"   # -> IV_bins_Tier1_PTS_1968_noW_agri5p.tex
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Verifications ----------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~



