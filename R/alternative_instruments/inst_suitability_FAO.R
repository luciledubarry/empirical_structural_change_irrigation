# //////////////////////////////////////////////////////////////////////
# Test new instruments: Environmental irrigation suitability
# //////////////////////////////////////////////////////////////////////

library(terra); library(sf); library(exactextractr); library(dplyr)
library(ggplot2); library(here); library(fixest)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ----- BUILD new instruments ----------------------------------
## ---- 1. Instrument based on demand: irrigation gain ---------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Database: FAO-GAEZ data V5 -- Agro-climatic yield / Agro-ecological attainable yield
# Crop: Maize
# Time period: 1981-2000
# Water supply: Rain-fed and Irrigation

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ---- Build -------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ 

# ~~~~ Loading data ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Files .tif with irrigated and rainfed maize
r_irrig         <- rast("data/raw/FAO-GAEZ/GAEZ-maize-irrigation-1981-2000.tif")
r_rainfed       <- rast("data/raw/FAO-GAEZ/GAEZ-maize-rainfed-1981-2000.tif")

# Map of French municipalities
zonal_map <- st_read(here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)
panel_loc <- readRDS(here("data", "processed", "panel_loc_constant_tier.rds"))

# Create binary irrigation variable if missing
if (!"presence_IRR" %in% names(panel_loc)) {
  panel_loc$presence_IRR <- ifelse(panel_loc$pct_communes_irr_dep > 0, 1, 0)
}

# ~~~~ Create dataset with irrigation gain ~~~~~~~~~~~~~~~~~~~~~

# Compute irrigation gain
r_premium <- r_irrig - r_rainfed

# Align spatial coordinates of the French municipalities' map and irrigation data
zonal_map_proj <- st_transform(zonal_map, crs(r_premium))

# Extract the average values for each stable zone
zonal_map$instrument_gaez    <- exact_extract(r_premium, zonal_map_proj, 'mean', progress = FALSE)
zonal_map$instrument_rainfed <- exact_extract(r_rainfed, zonal_map_proj, 'mean', progress = FALSE)

# Keep only the new instruments
df_gaez <- zonal_map |>
  st_drop_geometry() |>
  select(zone_stable, instrument_gaez, instrument_rainfed)

# Merge the instrument to the panel data
panel_iv <- left_join(panel_loc, df_gaez, by = "zone_stable")

# ~~~~ Save new instrument ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(panel_iv, here("data", "processed", "panel_iv.rds"))
cat("SAVED: panel_loc with GAEZ irrigation instruments")

#panel_iv <- readRDS(here("data", "processed", "panel_iv.rds"))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ----- Test -------------------------------------------------
#### ---- Map of potential yield increase ----------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

map_plot <- ggplot(data = zonal_map) +
  geom_sf(aes(fill = instrument_gaez), color = NA) + 
  scale_fill_viridis_c(
    option = "magma",      
    direction = -1,        
    na.value = "grey90"    
  ) +
  labs(
    title = "Potential yield increase from irrigation (FAO-GAEZ)",
    subtitle = "Potential yield increase for maize (Irrigated – Rainfed)",
    fill = "Difference\n(kg/ha)",
    caption = "Source : FAO-GAEZ v5"
  ) +
  theme_void() + 
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(map_plot)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#### ---- Correlation potential yield / effective irrigation ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Compare GAEZ output gain for municipalities with and without irrigation point
plot_first_stage <- panel_iv |> 
  filter(annee == 2022) |> # select a recent year with widespread irrigation
  ggplot(aes(x = as.factor(presence_IRR), y = instrument_gaez, fill = as.factor(presence_IRR))) +
  geom_boxplot(alpha = 0.7) + # boxplot
  scale_fill_manual(values = c("burlywood2", "dodgerblue"), guide = "none") +
  labs(
    title = "Correlation between potential outpout gain and effective irrigation",
    x = "Presence of irrigation in the municipality",
    y = "GAEZ potential yield increase (kg/ha)"
  ) +
  theme_minimal()

print(plot_first_stage)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Linear correlation
cor_brute_gaez <- cor(panel_iv$instrument_gaez, panel_iv$presence_IRR, use = "complete.obs")
cat("\nCorrélation brute (Premium GAEZ) :", round(cor_brute_gaez, 3), "\n")

# Linear correlation (Rainfed)
cor_brute_rainfed <- cor(panel_iv$instrument_rainfed, panel_iv$presence_IRR, use = "complete.obs")
cat("Corrélation brute (Rainfed) :", round(cor_brute_rainfed, 3), "\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# First-stage OLS tests

# Isolate cross-section
panel_2022 <- subset(panel_iv, annee == 2022)
panel_2006 <- subset(panel_iv, annee == 2006)

# TEST 1: Full sample (irrigation premium)
mod_fs_cs <- feols(
  presence_IRR ~ instrument_gaez | region, 
  cluster = ~DEP, 
  data = panel_2006
)
cat("\n--- FIRST STAGE (year 2006 - full sample) ---\n")
etable(mod_fs_cs, fitstat = ~ n + f)

# TEST 2: Interacting instrument with time
mod_fs_panel <- feols(
  presence_IRR ~ i(annee, instrument_gaez, ref = 1968) | region^annee + zone_stable,
  cluster = ~DEP,
  data = panel_iv
)
cat("\n--- PREMIÈRE ÉTAPE PANEL (Shift-Share temporel) ---\n")
etable(mod_fs_panel, fitstat = ~ n + f)

# TEST 3: Rainfed only
mod_fs_rainfed <- feols(
  presence_IRR ~ instrument_rainfed | region,
  cluster = ~DEP,
  data = panel_2022
)
cat("\n--- FIRST STAGE (instrument rainfed) ---\n")
etable(mod_fs_rainfed, fitstat = ~ n + f)

# TEST 4: Interacting instrument with time
mod_fs_panel <- feols(
  presence_IRR ~ i(annee, instrument_rainfed, ref = 1968) | region^annee + zone_stable,
  cluster = ~DEP,
  data = panel_iv
)
cat("\n--- PREMIÈRE ÉTAPE PANEL (Shift-Share temporel) ---\n")
etable(mod_fs_panel, fitstat = ~ n + f)

cat("1. Agrégation au niveau départemental...\n")

# Agréger l'instrument et le nombre de points par département pour 1988 et 2000
df_points_dep <- panel_iv |>
  filter(annee %in% c(1982, 1999, 2006)) |>
  group_by(DEP, annee) |>
  summarise(
    # Potentiel GAEZ moyen du département
    gaez_moyen_dep = mean(instrument_gaez, na.rm = TRUE),
    
    # Total des points d'irrigation du département
    tot_pts_dep = sum(nb_points_IRR, na.rm = TRUE),
    
    .groups = "drop"
  )

# 2. Calcul des corrélations brutes
df_1982 <- df_points_dep |> filter(annee == 1982)
cor_1982 <- cor(df_1982$gaez_moyen_dep, df_1982$tot_pts_dep, use = "complete.obs")

df_1999 <- df_points_dep |> filter(annee == 1999)
cor_1999 <- cor(df_1999$gaez_moyen_dep, df_1999$tot_pts_dep, use = "complete.obs")

df_2006 <- df_points_dep |> filter(annee == 2006)
cor_2006 <- cor(df_2006$gaez_moyen_dep, df_2006$tot_pts_dep, use = "complete.obs")

# 3. Affichage des résultats
cat("Corrélation GAEZ / Points d'irrigation (1982) :", round(cor_1982, 3), "\n")
cat("Corrélation GAEZ / Points d'irrigation (1999) :", round(cor_1999, 3), "\n")
cat("Corrélation GAEZ / Points d'irrigation (2006) :", round(cor_2006, 3), "\n")

df_points_dep <- panel_iv |>
  filter(annee %in% c(1982, 2006)) |>
  filter(!REG %in% regions_a_exclure) |>
  group_by(DEP, annee) |>
  summarise(
    gaez_moyen_dep = mean(instrument_gaez, na.rm = TRUE),
    tot_pts_dep = sum(nb_points_IRR, na.rm = TRUE), 
    .groups = "drop"
  )

# 2. Génération du graphique de dispersion
plot_dep <- ggplot(df_points_dep, aes(x = gaez_moyen_dep, y = tot_pts_dep)) +
  geom_point(alpha = 0.7, color = "dodgerblue", size = 2) +
  geom_smooth(method = "lm", color = "darkred", se = TRUE, alpha = 0.2) + 
  facet_wrap(~ annee) +
  labs(
    title = "Évolution de la corrélation GAEZ / Irrigation (1982 vs 2006)",
    subtitle = "Agrégation au niveau départemental",
    x = "Prime à l'irrigation moyenne (GAEZ en kg/ha)",
    y = "Nombre total de points d'irrigation"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(plot_dep)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ----- 2. Instrument based on supply: water access -----------
### ---- Build -------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

df_drainage <- panel_loc |>
  group_by(zone_stable) |>
  summarise(
    drainage_LT = mean(drainage_cumul_year, na.rm = TRUE),
    .groups = "drop"
  )

panel_loc <- panel_loc |>
  left_join(df_drainage, by = "zone_stable") |>
  mutate(
    instrument_drainage_bartik = drainage_LT * pct_communes_irr_dep
  )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- TEST ---------------------------------------------------
### ---- Linear correlation ------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cat("--- Corrélation de Pearson ---\n")
cor_val <- cor(panel_loc$drainage_LT, panel_loc$nb_points_IRR, use = "complete.obs")
cat("Corrélation entre drainage_LT et nb_points_IRR :", round(cor_val, 4), "\n\n")

# Régression simple en coupe transversale (ex: sur la dernière année du panel, 2022)
cat("--- Régression Cross-Section (2022) ---\n")
mod_simple <- lm(nb_points_IRR ~ drainage_LT, data = filter(panel_loc, annee == 2022))
summary(mod_simple)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ---- First-stage regression --------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_100k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"
controls <- c("precip_cumul_season", "swi_mean_season")

# Y = nb_points_IRR, X = instrument_drainage_bartik + controls
formule_1st_stage <- sprintf(
  "nb_points_IRR ~ instrument_drainage_bartik + %s | %s",
  paste(controls, collapse = " + "),
  param_fe
)

cat("\n--- First Stage Regression (Panel FE) ---\n")
mod_first_stage <- feols(
  as.formula(formule_1st_stage),
  data = panel_loc,
  cluster = ~zone_stable 
)

etable(mod_first_stage, fitstat = ~ n + r2 + f)


# Tendance temporelle: sans politique locale d'irrigation 

panel_loc <- panel_loc |>
  mutate(
    # Sécurité : on s'assure que l'année est au format numérique
    annee_num = as.numeric(as.character(annee)),
    
    # On centre la tendance sur l'année de base (1968 vaut 0, 1969 vaut 1, etc.)
    # Cela facilite l'interprétation de la constante sans changer la force statistique
    trend_lineaire = annee_num - 1968,
    
    # Nouvel instrument Bartik : Offre (drainage) x Demande (tendance linéaire du temps)
    instrument_drainage_trend = drainage_LT * trend_lineaire
  )

# 2. Construction de la formule de la première étape
formule_1st_stage_trend <- sprintf(
  "nb_points_IRR ~ instrument_drainage_trend + %s | %s",
  paste(controls, collapse = " + "),
  param_fe
)

# 3. Estimation de la première étape (First Stage)
cat("\n--- First Stage Regression (Trend Temporelle Linéaire) ---\n")
mod_first_stage_trend <- feols(
  as.formula(formule_1st_stage_trend),
  data = panel_loc,
  cluster = ~zone_stable 
)

# Affichage des résultats
etable(mod_first_stage_trend, fitstat = ~ n + r2 + f)


# 1. Isoler la valeur du drainage pour la seule année 1968
df_drainage_1968 <- panel_loc |>
  filter(annee == 1968) |>
  # On ne garde que l'identifiant de zone et on renomme la variable pour être clair
  select(zone_stable, drainage_1968 = drainage_cumul_year) |>
  # Sécurité : on s'assure qu'il n'y a qu'une ligne par zone_stable
  distinct(zone_stable, .keep_all = TRUE)

# 2. Ajouter cette constante (drainage_1968) à toutes les années du panel
panel_loc <- panel_loc |>
  left_join(df_drainage_1968, by = "zone_stable") |>
  mutate(
    # Recréer la tendance temporelle si elle n'existe plus
    annee_num = as.numeric(as.character(annee)),
    trend_lineaire = annee_num - 1968,
    
    # Nouvel Instrument Bartik : État initial 1968 x Le temps qui passe
    instrument_drainage_1968_trend = drainage_1968 * trend_lineaire
  )


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2. FIRST STAGE ESTIMATION ------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Construction de la formule de la première étape
formule_1st_stage_1968 <- sprintf(
  "nb_points_IRR ~ instrument_drainage_1968_trend + %s | %s",
  paste(controls, collapse = " + "),
  param_fe
)

cat("\n--- First Stage Regression (Drainage 1968 x Trend) ---\n")
mod_first_stage_1968 <- feols(
  as.formula(formule_1st_stage_1968),
  data = panel_loc,
  cluster = ~zone_stable 
)

# Affichage des résultats
etable(mod_first_stage_1968, fitstat = ~ n + r2 + f)


### Regression 2SLS ----

source(here::here("R", "03_estimations", "functions_IV_regressions.R"))

panel_loc <- panel_loc |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_250k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_250k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"

controls <- c(
  "precip_cumul_season",
  "swi_mean_season"
)

res_100k_1968_trend <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_250k",
  tier_label = "Cities over 250k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "log",
  indep_var = "nb_points_IRR",
  instrument_var = "instrument_drainage_bartik", 
  controls = controls
)

rf_pre <- feols(
  log(emploi_total + 1) ~ instrument_drainage_bartik + precip_cumul_season + swi_mean_season |
    region^annee + zone_stable + annee[dist_nearest_over_250k_1968] + annee[agriculture_share_1968],
  weights = ~density_1968, cluster = ~DEP,
  data = subset(panel_loc, annee_num <= 1990)
)

etable(rf_pre, fitstat = ~ n + r2 + f)

dep_a_exclure <- c("40", "47", "33", "24", "64", "32", "82", "65", "31", "81")

# On filtre la base et on s'assure d'utiliser le drainage_LT (Long Terme)
panel_robust <- panel_loc |>
  filter(!(DEP %in% dep_a_exclure)) |>
  mutate(
    annee_num = as.numeric(as.character(annee)),
    trend_lineaire = annee_num - 1968,
    # L'instrument validé par le rapporteur : Moyenne pluriannuelle x Trend
    instrument_drainage_LT_trend = drainage_LT * trend_lineaire 
  )

# Définition des paramètres pour fixest
controls <- c("precip_cumul_season", "swi_mean_season")
param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_100k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"


# ==============================================================================
# 2. TEST DE L'INSTRUMENT : FIRST-STAGE ET R² PARTIEL (Cluster DEP)
# ==============================================================================

# Modèle de base SANS l'instrument
formule_base <- sprintf("nb_points_IRR ~ %s | %s", paste(controls, collapse=" + "), param_fe)
mod_1st_base <- feols(as.formula(formule_base), data = panel_robust, cluster = ~DEP)

# Modèle AVEC l'instrument
formule_instr <- sprintf("nb_points_IRR ~ instrument_drainage_LT_trend + %s | %s", paste(controls, collapse=" + "), param_fe)
mod_1st_instr <- feols(as.formula(formule_instr), data = panel_robust, cluster = ~DEP)

# Affichage du F-test et calcul du R² partiel
etable(mod_1st_instr, fitstat = ~ n + f)

r2_partiel <- r2(mod_1st_instr)["R2"] - r2(mod_1st_base)["R2"]
cat("\n---> R² partiel de l'instrument :", round(r2_partiel * 100, 5), "%\n")
# Si ce chiffre est < 0.1%, cela confirme la remarque du rapporteur : l'instrument est trop faible.


# ==============================================================================
# 3. FORME RÉDUITE (REDUCED FORM)
# ==============================================================================
# On regarde si l'instrument a un effet direct sur l'emploi. 
# Si ce n'est pas significatif ici, le 2SLS ne pourra rien prouver.

# On crée la variable de distance en factor pour reproduire tes "bins"
panel_robust <- panel_robust |>
  mutate(
    distance_bins = case_when(
      dist_nearest_over_100k_1968 <= 25 ~ "<25",
      dist_nearest_over_100k_1968 > 25 & dist_nearest_over_100k_1968 <= 50 ~ "25_50",
      dist_nearest_over_100k_1968 > 50 ~ ">50"
    ),
    distance_bins = factor(distance_bins, levels = c("<25", "25_50", ">50"))
  )

# Régression de l'emploi DIRECTEMENT sur l'instrument (interagi avec la distance)
formule_rf <- sprintf(
  "log(emploi_total + 1) ~ i(distance_bins, instrument_drainage_LT_trend) + %s | %s",
  paste(controls, collapse=" + "), param_fe
)

mod_rf <- feols(as.formula(formule_rf), data = panel_robust, cluster = ~DEP)
cat("\n--- FORME RÉDUITE ---\n")
etable(mod_rf)


# ==============================================================================
# 4. MODÈLE 2SLS FINAL (avec la base purifiée)
# ==============================================================================
# Tu relances ta fonction habituelle, mais sur la base 'panel_robust'

res_100k_final <- run_spatial_bins(
  df = panel_robust, 
  tier_var = "dist_nearest_over_100k",
  tier_label = "Cities over 100k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "log",
  indep_var = "nb_points_IRR",
  instrument_var = "instrument_drainage_LT_trend", # Le bon instrument LT
  controls = controls
)
