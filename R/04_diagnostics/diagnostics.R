# ////////////////////////////////////////////////////////////////////////
# DIAGNOSTICS ------------------------------------------------------------
# ////////////////////////////////////////////////////////////////////////

here::i_am("R/04_diagnostics/diagnostics.R")

library(readr); library(fixest); library(dplyr); library(tidyr); library(fwildclusterboot);
library(ggplot2); library(spdep); library(plm); library(purrr); library(scales); library(ivreg); library(mgcv)
source(here::here("R", "03_estimations", "functions_IV_regressions.R"))

# Import processed data
panel_loc <- readRDS(here::here("data", "processed", "panel_loc_constant_tier.rds"))
zonal_map <- st_read(here::here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Parameters for regressions ----------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

param_weights <- ~ density_1968
param_cluster <- ~ DEP 
param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_250k_1968]"

have_weights   <- ifelse(is.null(param_weights), "No", "Yes")

# Add an extensive measure of irrigation: having at least one irrigation in the municipality
panel_loc <- panel_loc |> 
  group_by(zone_stable) |>
  mutate(presence_IRR = as.integer(nb_points_IRR > 0),
         log_agriculture = asinh(agriculture_total),
         log_industry = asinh(secondary_total),
         log_services = asinh(tertiaire_total)
  )


# /////////////////////////////////////////////////////////////
## ---- Reduced form (Z -> Y) ---------------------------------
# /////////////////////////////////////////////////////////////

panel_loc$zone_geo <- cut(
  panel_loc$dist_nearest_over_250k_1968,
  breaks = c(0, 25, 50, Inf),
  labels = c("<=25km", "25-50km", ">50km")
)

mod_reduced_form <- feols(
  c(log_agriculture, log_industry, log_services) ~ i(zone_geo, pct_communes_irr_dep) | 
    region^annee + zone_stable + annee + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968] + annee[dist_nearest_tier1_1968],
  weights = ~ density_1968,
  cluster = param_cluster,
  data = panel_loc
)

etable(mod_reduced_form, fitstat = ~ n + wh)


# /////////////////////////////////////////////////////////////
## ---- Test Placebo sur l'année précédente -------------------
# /////////////////////////////////////////////////////////////

df_1968 <- subset(panel_loc, annee == 1968)
df_1990 <- subset(panel_loc, annee == 1990)

instrument_1990 <- df_1990[, c("zone_stable", "pct_communes_irr_dep")]
colnames(instrument_1990)[2] <- "pct_communes_irr_dep_1990"

df_placebo <- merge(df_1968, instrument_1990, by = "zone_stable", all.x = TRUE)

df_placebo$zone_geo <- cut(
  df_placebo$dist_nearest_tier1_1968, 
  breaks = c(0, 25, 50, Inf), 
  labels = c("<=25km", "25-50km", ">50km")
)

mod_placebo <- feols(
  c(log_agriculture, log_industry, log_services) ~ i(zone_geo, pct_communes_irr_dep_1990) + 
    agriculture_share_1968 + secondary_share_1968 + tertiaire_share_1968 + dist_nearest_tier1_1968 | 
    region,
  weights = ~ density_1968,
  cluster = param_cluster,
  data = df_placebo
)

cat("TEST PLACEBO: Si l'identification est bonne, les coefficients ne doivent pas être significatifs.\n\n")
etable(mod_placebo, fitstat = ~ n + wh)


# /////////////////////////////////////////////////////////////
## ---- X: présence d'irrigation (binaire) --------------------
# /////////////////////////////////////////////////////////////

panel_loc <- panel_loc |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_250k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_20k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"
# annee[agriculture_share_1968] : Tendance temporelle selon le poids agriculture initial
# annee[secondary_share_1968] : Tendance temporelle selon le poids industrie initial

res_250k_IHS <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_250k",
  ref_year = 1968,
  tier_label = "Cities over 250k",
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "asinh",
  indep_var = "presence_IRR",
  instrument_var = "pct_communes_irr_dep"
  #file_name = "IV_bins_exclu_Tier3_PTS"
)


