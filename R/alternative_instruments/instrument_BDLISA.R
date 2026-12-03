# //////////////////////////////////////////////////////////////////////
# ---- New instrument: Environmental irrigation suitability ------------
# //////////////////////////////////////////////////////////////////////

# Build and test an new instrument = soil suitability x departmental irrigation trend per year
# based on Duflo and Pande's (2005) paper

library(sf); library(dplyr); library(here); library(fixest)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ----- Building -----------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Database: BDILSA v3 from BRGM (Sept. 2022)
# Website: bdlisa.eaufrance.fr
# Format: GeoPackage (.gpkg)
# Variables: "nature" (potentialité d'aquifer) and "milieu" (type de porosité)
# Projection: Lambert 93 - EPSG 2154

# ~~~~ Loading data ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

st_layers("data/raw/BDLISA/BDLISA_V3_METRO.gpkg")
bdlisa <- st_read("data/raw/BDLISA/BDLISA_V3_METRO.gpkg", layer = "entites_niveau3_extension")
# Layer: Niveau 3 (entites_niveau3_extension)

names(bdlisa)
head(bdlisa)

# ~~~~ Selecting variables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# "Nature": unité aquifère (5), unité semi-perméable (6), unite imperméable (7)
# "Milieu": poreux (1), matricielle/fissures (4), matricielle/fractures (7), matricielle/krastique (8),
#           fissuré (2), fracturé (11), krastique (3), fractures/fissures (6), krastique/fissures (5),
#           matricielle/fractures/krastique (9), multi-milieux (10)

bdlisa_instrument <- bdlisa |>
  mutate(
    instrument_geo_binaire = case_when(
      # (natureeh %in% c("Unité aquifère", "5")) ~ 1,
      #
      # Condition 1 : Unité aquifère
      (natureeh %in% c("Unité aquifère", "5")) &

      # Condition 2 : Milieu poreux ou matriciel
      (milieueh %in% c("1", "4", "7", "8", "9")) ~ 1,
      
      TRUE ~ 0
    )
  ) |>
  select(codeeh, instrument_geo_binaire, geom)

# ~~~~ Merging with French municipalities ~~~~~~~~~~~~~~~~~~~~~~

zonal_map <- st_read(here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)

# 1. Vérifier que les deux cartes ont bien le même système de coordonnées (CRS)
bdlisa_instrument <- st_transform(bdlisa_instrument, st_crs(zonal_map))
# 2. Transformer les polygones des communes en points (centroïdes)
zonal_map_points <- st_centroid(zonal_map)
# 3. Faire la jointure spatiale
bdlisa_loc <- st_join(zonal_map_points, bdlisa_instrument, join = st_intersects) |>
  st_drop_geometry() |>
  select(zone_stable, instrument_geo_binaire)

# ~~~~ Combining multiple layers ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

bdlisa_loc_filtered <- bdlisa_loc |>
  group_by(zone_stable) |>
  # Keep 1 if at least one of the layers equals to 1
  summarise(
    instrument_geo_binaire = max(instrument_geo_binaire, na.rm = TRUE)
  ) |>
  ungroup() |>
  # Remplacer -Inf par NA
  mutate(instrument_geo_binaire = ifelse(instrument_geo_binaire == -Inf, NA, instrument_geo_binaire))

# Vérifier les doublons
nrow(bdlisa_loc_filtered)
table(bdlisa_loc_filtered$instrument_geo_binaire)

# ~~~~ Merging with panel data ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

panel_loc <- readRDS(here("data", "processed", "panel_loc_constant_tier.rds"))

panel_loc <- panel_loc |>
  left_join(bdlisa_loc_filtered, by = "zone_stable") |>
  mutate(

    # Créer l'instrument: géologie x tendance temporelle
    annee_num = as.numeric(as.character(annee)),
    trend_lineaire = annee_num - 1968,
    inst_geologie_time = instrument_geo_binaire * trend_lineaire,
    
    # Créer l'instrument: géologie x pourcentage de communes irriguées par département
    inst_geologie_pct = instrument_geo_binaire * pct_communes_irr_dep
  )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ----- Testing ------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## ---- Linear correlation -------------------------------------

cor_val <- cor(panel_loc$instrument_geo_binaire, panel_loc$nb_points_IRR, use = "complete.obs")
cat("Corrélation entre géologie et nombre de points d'irrigation :", round(cor_val, 4), "\n\n")

panel_post_2006 <- panel_loc |>
  filter(as.numeric(as.character(annee)) >= 2006)

cor_val <- cor(panel_post_2006$instrument_geo_binaire, panel_post_2006$nb_points_IRR, use = "complete.obs")
cat("Corrélation entre géologie et nombre de points d'irrigation :", round(cor_val, 4), "\n\n")

## ---- First-stage regression ---------------------------------

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_20k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"
controls <- c("precip_cumul_season", "swi_mean_season")

# Y = nb_points_IRR, X = inst_geologie_pct + controls
formule_1st_stage <- sprintf(
  "nb_points_IRR ~ inst_geologie_time + %s | %s",
  paste(controls, collapse = " + "),
  param_fe
)

cat("\n--- First Stage Regression (Panel FE) ---\n")
mod_first_stage <- feols(
  as.formula(formule_1st_stage),
  data = panel_post_2006,
  cluster = ~zone_stable 
)

etable(mod_first_stage, fitstat = ~ n + r2 + f)

## ---- Second-stage regression (2SLS) ------------------------

source(here::here("R", "03_estimations", "functions_IV_regressions.R"))

panel_post_2006 <- panel_post_2006 |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_20k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_20k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"
param_cluster <- "DEP"

res_250k_final <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_20k",
  tier_label = "Cities over 20k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "log",
  indep_var = "nb_points_IRR",
  instrument_var = "inst_geologie_time", 
  controls = controls
)

# ---- Test Placebo ------------------------------------

panel_placebo <- panel_loc |> 
  filter(as.numeric(as.character(annee)) <= 1975)

mod_placebo <- feols(
  log(emploi_total + 1) ~ inst_geologie_time + precip_cumul_season + swi_mean_season | 
    zone_stable + annee + region^annee +
    annee[dist_nearest_over_20k_1968] + 
    annee[agriculture_share_1968] + 
    annee[secondary_share_1968] + 
    annee[tertiaire_share_1968],
  data = panel_placebo,
  cluster = ~zone_stable
)

cat("\n--- TEST DE FALSIFICATION (1968-1990) ---\n")
etable(mod_placebo)