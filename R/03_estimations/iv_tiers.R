# ////////////////////////////////////////////////////////////////////////
# Regress spatial heterogeneity relative to tiers (size and distance) ----
# ////////////////////////////////////////////////////////////////////////

here::i_am("R/03_estimations/iv_tiers.R")

library(readr); library(fixest); library(dplyr); library(tidyr); library(fwildclusterboot);
library(ggplot2); library(spdep); library(plm); library(purrr); library(scales); library(ivreg); library(mgcv)
source(here::here("R", "03_estimations", "functions_iv.R"))

# Import processed data
panel_loc <- readRDS(here::here("data", "processed", "panel_loc_constant_tier.rds"))
zonal_map <- st_read(here::here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)

"All the functions allow to choose:
- the definition of tier: distance to the nearest tier (dist_nearest_tierx)
  or to the nearest city over a given population (dist_nearest_over_xk) ;
- the outcome variable: sectoral emplpyment share (variable share)
  or number of workers per sector in the municipality (variable log) ;
- the independent variable: presence of irrigation (presence_IRR) 
  or number of irrigation points per municipality (nb_points_IRR) ;
- the instrument for irrigation: per default, share of municipalities
  with at least one irrigation point within the department.

Fixed effects, weights over observations and clusters are identical for all the regressions.
No controls on labor markets are required because of municipality fixed effects.
Clusters of standard errors are defined per department to match the current instrument.

2 measures of urban accessibility:
   1. Distance to the nearest tier for each tier ;
   2. Being (or not) in the catchment area of higher-tiered city.

Way to save regression tables: 
- Folder: 
  - for tables: Code -> docs -> iv_tiers -> regression_tables 
  - for graphs: Code -> docs -> iv_tiers -> graphs
- File name: [Model_type]_[TierDef]_[Tier]_[Outcome]_[Distance].tex (ex: IV_quad_Exclu_Tier1_PTS).
Per default, the file name is empty, so the table will not saved."

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Parameters for regressions ----------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

param_weights <- ~ density_1968
param_cluster <- ~ DEP 
param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_250k_1968]"
have_weights   <- ifelse(is.null(param_weights), "No", "Yes")

# Folders to save outputs
folder_table <- here::here("docs", "iv_tiers", "regression_tables")
folder_graph <- here::here("docs", "iv_tiers", "graphs")
dir.create(folder_table, recursive = TRUE, showWarnings = FALSE)
dir.create(folder_graph, recursive = TRUE, showWarnings = FALSE)

# /////////////////////////////////////////////////////////////
# ---- OLS ----------------------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Baseline OLS without geography (no instrument) -------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_baseline_ols(
  df = panel_loc, 
  outcome_type = "log", 
  indep_var = "nb_points_IRR")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Naive OLS with continuous distance: Squared distance -------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_ols_quad(
  df = panel_loc, 
  tier_var = "dist_nearest_over_100k", 
  ref_year = 1968,
  tier_label = "Distance to cities over 100k", 
  outcome_type = "log",
  indep_var = "nb_points_IRR")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Naive OLS: Within (or not) the catchment area --------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_ols_catchment(
  df = panel_loc, 
  tier_var = "dist_nearest_over_20k",
  ref_year = 2022,
  dist_threshold = 20,
  label_zone = "Cities > 20k",
  outcome_type = "share",
  indep_var = "nb_points_IRR")


# /////////////////////////////////////////////////////////////
# ---- IV -----------------------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Baseline IV without geography (stage 1 and 2) --------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_baseline_iv(
  df = panel_loc, 
  outcome_type = "share", 
  indep_var = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep",
  file_name = "IV_nogeography_PTS.tex"
  )

### ---- Alternative treatment definitions --------------------

"We re-estimate all specifications defining a municipality as
treated if it contains at least 1, 2, 3, or 4 irrigation points (D1
through D4)."

run_threshold_iv(
  df = panel_loc, 
  outcome_type = "log", 
  indep_var = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep",
  thresholds = 1:4
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Measure 1: Distance to the nearest tier --------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### ---- IV with continuous distance: Squared distance --------

run_spatial_quad_iv(
  df             = panel_loc, 
  tier_var       = "dist_nearest_over_100k", 
  ref_year       = 1968,
  tier_label     = "Cities over 100k", 
  outcome_type   = "log", 
  indep_var      = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep"
  #file_name      = "IV_quad_exclu_Tier3_PTS"
  )

### ---- IV with discrete distance: Distance bins -------------

"This specification identifies the differentiated effect of irrigation according to the distance to tiers,
while having FE at the municipality level (no controls required). It estimates the interaction between irrigation 
and distance to tiers, not the direct effect of distance itself (absorded by municipality FE).

Parameters of the function:
- the definition of tier with which the distance interacts with irrigation :
  either the nearest tier (dist_nearest_tierx) or nearest city over a given population (dist_city_over_xk);
- the distance bins relative to the tier (and its labels)."

res_250k_log <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_250k",                              # Options: dist_nearest_tierx or dist_nearest_city_over_xk
  ref_year = 1968,
  tier_label = "Cities over 250k",
  dist_breaks = c(-Inf, 25, 50, 100, 150, Inf),
  dist_labels = c("<25", "25_50", "50_100", "100_150", ">150"),
  outcome_type = "log",                                         # Options: share or log
  indep_var = "nb_points_IRR",                                  # Options: nb_points_IRR or presence_IRR
  instrument_var = "pct_communes_irr_dep"                      # Per default
  #file_name = "IV_bins_exclu_Tier3_PTS"
)

res_20k_log <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_20k",
  tier_label = "Cities over 20k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 10, 25, 50, Inf),
  dist_labels = c("<10", "10_25", "25_50", ">50"),
  outcome_type = "log",
  indep_var = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep"
  #file_name = "IV_bins_cumul_tier1_PTS"
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Measure 2: Within (or not) the catchment area --------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### ---- Catchment area: based on 1 spatial condition ---------

run_catchment_models(
  df             = panel_loc, 
  tier_var       = "dist_nearest_over_100k", 
  ref_year       = 2022,
  dist_threshold = 40,
  label_zone     = "Cities over 100k",
  outcome_type   = "log", 
  indep_var      = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep"
  #file_name      = "IV_CA_Exclu_Tier1_PTS_20km_log"
  )

### ---- Crossing effects: based on 2 spatial conditions ------

run_iv_crossing(
  df = panel_loc,
  
  # Condition 1
  tier_var1 = "dist_nearest_over_100k", 
  dist_threshold1 = 20, 
  label1 = "Cities > 100k",
  
  # Condition 2
  tier_var2 = "dist_nearest_tier1", 
  dist_threshold2 = 50, 
  label2 = "Tier 1",
  
  # Broad parameters
  ref_year = 1968, 
  outcome_type = "share",
  indep_var = "nb_points_IRR",
  file_name = "IV_crossing_tier3_1"
)

### ---- Matrix: based on multiple spatial conditions ---------

"Parameters of this function: 
- definition of tiers: either cumulation (over_xk) or exclusive (tierx)
- definition of distance: can mix thresholds (<) and brackets (--).
Possible to change the instrument, outcome and independent variable."

selected_tiers <- c("tier1", "tier2", "tier3")
selected_distances <- list(
  10,           # <= 10km
  c(10, 25),    # 10 à 25km
  25,           # <= 25km
  c(25, 50),    # 25 à 50km
  50,           # <= 50km
  c(50, 100),   # 50 à 100km
  100           # <= 100km
)

matrix_CA_tiers <- run_CA_matrix(
  df          = panel_loc, 
  tiers_list  = selected_tiers, 
  dist_list   = selected_distances, 
  ref_year    = 1968,
  outcome_var = "log(agriculture_total + 1)", 
  indep_var   = "nb_points_IRR"
)

# Pivot results into a long table
matrix_CA_tiers |> 
  select(tier, dist, coeff_format) |> 
  tidyr::pivot_wider(names_from = tier, values_from = coeff_format) |>
  print()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
selected_tiers <- c("over_20k", "over_50k", "over_100k", "over_300k")

matrix_CA_over <- run_CA_matrix(
  df          = panel_loc, 
  tiers_list  = selected_tiers, 
  dist_list   = selected_distances, 
  ref_year    = 1968,
  outcome_var = "log(agriculture_total + 1)", 
  indep_var   = "nb_points_IRR"
)

# Pivot results into a long table
matrix_CA_over |> 
  select(tier, dist, coeff_format) |> 
  tidyr::pivot_wider(names_from = tier, values_from = coeff_format) |>
  print()


# /////////////////////////////////////////////////////////////
# ---- 2SRI ---------------------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2SRI (IV) with continuous measure with polynomial distance ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"The second stage includes the endogenous variable and the residuals."

run_spatial_quad_2SRI(
  df             = panel_loc, 
  tier_var       = "dist_nearest_over_20k", 
  ref_year       = 1968,
  tier_label     = "Cities over 20k", 
  outcome_type   = "share", 
  indep_var      = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep"
)


# /////////////////////////////////////////////////////////////
# ---- PARAMETERS ---------------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Distance trend controls ------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"I add (Distance x Year) control in the main equation (with previous controls) 
to capture the trend in structural transformation differentiated by distance bins 
(urbanization, industrialization...).

Distance can be discrete (with distance bins) or continuous (with dist_nearest).
Continous distance allows more degrees of liberty."

panel_loc <- panel_loc |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_100k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_100k_1968]" #interaction(dist_bin, annee)

res_250k_IHS <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_250k",                              # Options: dist_nearest_tierx or dist_nearest_city_over_xk
  ref_year = 1968,
  tier_label = "Cities over 250k",
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "asinh",                                         # Options: share or log or asinh
  indep_var = "nb_points_IRR",                                  # Options: nb_points_IRR or presence_IRR
  instrument_var = "pct_communes_irr_dep"                      # Per default
  #file_name = "IV_bins_cumul_Tier1_PTS_IHS"
)

mod_250k_IHS <- attr(res_250k_IHS, "models")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Department-Year FE -----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# panel_loc |>
#   dplyr::mutate(dep_annee_bin = interaction(DEP, annee, dist_bin, drop = TRUE)) |>
#   dplyr::count(dep_annee_bin) |>
#   dplyr::filter(n == 1) |>
#   nrow()
# 
# vars_y_brutes <- c("emploi_total", "agriculture_total", "secondary_total", "tertiaire_total")
# colSums(is.na(panel_loc[vars_y_brutes]))
# 
# vars_necessaires <- c(vars_y_brutes, "nb_points_IRR", "pct_communes_irr_dep",
#                       "DEP", "annee", "zone_stable",
#                       "dist_nearest_over_20k_1968", "density_1968")
# panel_loc_clean <- panel_loc[complete.cases(panel_loc[vars_necessaires]), ]
# 
# panel_loc_clean <- panel_loc_clean |>
#   dplyr::mutate(
#     zone_geo_tmp = cut(dist_nearest_over_20k_1968,
#                        breaks = c(-Inf, 25, 50, Inf),
#                        labels = c("<25", "25_50", ">50")),
#     cell_id = interaction(DEP, annee, zone_geo_tmp, drop = TRUE)
#   ) |>
#   dplyr::add_count(cell_id) |>
#   dplyr::filter(n > 1) |>
#   dplyr::select(-zone_geo_tmp, -cell_id, -n)
# 
# param_fe <- "DEP^annee + zone_stable + annee[dist_nearest_over_20k_1968]" #interaction(dist_bin, annee)
# 
# res_20k_share <- run_spatial_bins(
#   df = panel_loc_clean, 
#   tier_var = "dist_nearest_over_20k",                              # Options: dist_nearest_tierx or dist_nearest_city_over_xk
#   ref_year = 1968,
#   tier_label = "Cities over 20k",
#   dist_breaks = c(-Inf, 25, 50, Inf),
#   dist_labels = c("<25", "25_50", ">50"),
#   outcome_type = "asinh",                                         # Options: share or log or asinh
#   indep_var = "nb_points_IRR",                                  # Options: nb_points_IRR or presence_IRR
#   instrument_var = "pct_communes_irr_dep"                      # Per default
#   #file_name = "IV_bins_cumul_Tier1_PTS_IHS"
# )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Additional controls ----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"Control for differential trends across municipalities with heterogeneous
initial characteristics, by interacting pre-treatment baseline characteristics (year 1968)
with time fixed effects -> Bustos (2026)
+ Weather controls (average per year)"

panel_loc <- panel_loc |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_20k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_20k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968]"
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

res_200k_log <- run_spatial_bins(
  df = panel_loc, 
  tier_var = "dist_nearest_over_20k",
  tier_label = "Cities over 20k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "asinh",
  indep_var = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep",
  controls = controls
  #file_name = "IV_bins_cumul_Tier1_PTS"
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Bootstrapped clusters ---------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"Claude: Version simplifiée de l'agorithme WRE (Davidson-MacKinnon) de type Wild Bootstrap non-restrient (WCU): 
on perturbe les résidus de l'équation structurelle et on refait tourner le 2SLS complet à chaque tirage 
(première et seconde étape), mais sans les raffinements spécifiques à l'IV de l'algorithme WRE. 
C'est une approximation reconnue et courante en pratique, un peu moins conservatrice que la version restreinte (WCR), 
mais plus fiable que les erreurs-types clusterisées asymptotiques avec ~96 clusters."

# Create log outcomes and distance bins
panel_loc$log_emploi_total <- log(panel_loc$emploi_total + 1)
panel_loc$log_agriculture_total <- log(panel_loc$agriculture_total + 1)
panel_loc$log_secondary_total <- log(panel_loc$secondary_total + 1)
panel_loc$log_tertiaire_total <- log(panel_loc$tertiaire_total + 1)

panel_loc$zone_geo <- cut(panel_loc$dist_nearest_over_20k_1968,
                          breaks = c(-Inf, 10, 25, 50, Inf),
                          labels = c("<10","10_25","25_50",">50"))

mod_total_20k <- feols(
  log_emploi_total ~ 1 | region^annee + zone_stable + interaction(zone_geo, annee) |
    i(zone_geo, nb_points_IRR) ~ i(zone_geo, pct_communes_irr_dep),
  weights = ~ density_1968,
  cluster = ~ DEP,
  data = panel_loc,
  notes = FALSE
)

boot_total <- wild_cluster_boot_feols(
  mod = mod_total_20k, cluster_var = "DEP", data = panel_loc,
  B = 499)
print(boot_total$summary)


# Method with Julia Connector (does not work)
boot_res <- run_spatial_bins_boot(
  df = panel_loc,
  tier_var = "dist_nearest_over_250k",
  tier_label = "Cities over 250k",
  ref_year = 1968,
  dist_breaks = c(-Inf, 25, 50, Inf),
  dist_labels = c("<25", "25_50", ">50"),
  outcome_type = "log",
  indep_var = "nb_points_IRR",
  B = 999
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Irrigation coefficients per year ---------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### Without distance ------------------------------------------

"It allows the impact of irrigation on employment outcomes to vary over time 
at the national level. This tests if the true effect of irrigation on 
structural transformation is itself non-linear or dynamic over the sample period."

panel_loc <- panel_loc |>
  dplyr::mutate(
    log_employment  = asinh(emploi_total),
    log_agriculture = asinh(agriculture_total),
    log_industry    = asinh(secondary_total),
    log_services    = asinh(tertiaire_total)
  )

mod_national_dynamic <- feols(
  fml = c(log_employment, log_agriculture, log_industry, log_services) ~ 1 |
    region^annee + zone_stable + annee[agriculture_share_1968] + annee[secondary_share_1968] + annee[tertiaire_share_1968] + annee[dist_nearest_over_250k_1968] |
    i(annee, nb_points_IRR) ~ i(annee, pct_communes_irr_dep),
  weights = ~ density_1968,
  cluster = ~ DEP,
  data    = panel_loc
)

print(etable(
  mod_national_dynamic,
  fitstat = ~ n + ivf + wh
))


### With distance ---------------------------------------------

"It allows the impact of irrigation on employment outcomes to vary over time. The graph 'diag$year'
brings evidence of structural heteroscedasticity over time (the distribution of residuals evolves over the years).
2 possible explanations: 
- the model does not consider a major temporal trend;
- the impact of irrigation may be not linear over time."

panel_loc <- panel_loc |>
  dplyr::mutate(
    zone_geo = cut(
      dist_nearest_over_20k_1968,
      breaks = c(-Inf, 25, 50, Inf),
      labels = c("<25", "25_50", ">50")
    ),
    
    # Création explicite de l'interaction (ex: "1968_<25")
    annee_zone = as.factor(paste(annee, zone_geo, sep = "_"))
    )

mod_bins_dynamic <- feols(
  fml = c(log_employment, log_agriculture, log_industry, log_services) ~ 1 |
    region^annee + zone_stable + annee[dist_nearest_over_20k_1968] + annee[agriculture_share_1968] |
    i(annee_zone, nb_points_IRR) ~ i(annee_zone, pct_communes_irr_dep),
  weights = ~ density_1968,
  cluster = ~ DEP,
  data    = panel_loc
)

print(etable(
  mod_bins_dynamic,
  fitstat = ~ n + ivf + wh
))

# /////////////////////////////////////////////////////////////
# ---- TESTS --------------------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Residuals analysis -----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"Residuals analysis:
- Test 1: Résidus vs. distance continue aux villes: vérifier si la distance continue est suffisante
          à la place des distance bins pour contrôler le phénomène d'urbanisation.
          diag$dist
- Test 2: Résidus par département: vérifier si régionxannée est suffisant (par rapport à départementxannée)
          diag$dept
- Test 3: Résidus par année: tendance temporelle 
          diag$year
- Test 4: Distribution des résidus (pondérés): vérifier si quelques communes très denses influencent les résultats
          diag$hist; diag$qq
- Test 5: Résidus vs. valeurs ajustées — hétéroscédasticité/mauvaise forme fonctionnelle
          diag$fitted
- Test 6: Résidus structurels vs. résidus 1st stage - test d'endogénéité visuel (doit être différent de 0)
          diag$first_stage"

diag <- diagnose_residuals(
  mod_100k_IHS[[2]], 
  panel_loc,
  dist_var = "dist_nearest_over_20k_1968"
  )

# Table - Identify departments with high variation
# Distinguish if the difference is due to the mean (systematic) or outliers
dept_stats <- diag$data |>
  dplyr::group_by(DEP) |>
  dplyr::summarise(
    mean_resid   = mean(resid),
    median_resid = median(resid),
    sd_resid     = sd(resid),
    gap          = abs(mean_resid - median_resid),   # grand écart = outliers, pas systématique
    n            = dplyr::n()
  ) |>
  dplyr::arrange(desc(sd_resid))

head(dept_stats, 10)   # regardez les codes départements ici

# 2. Ces départements sont-ils les départements très urbains (agriculture quasi nulle) ?
panel_loc |>
  dplyr::filter(DEP %in% head(dept_stats$DEP, 5)) |>
  dplyr::group_by(DEP) |>
  dplyr::summarise(pct_zero_agri = mean(agriculture_total == 0, na.rm = TRUE),
                   median_agri  = median(agriculture_total, na.rm = TRUE))

# 3. La dispersion extrême est-elle concentrée sur une année précise (= vrai choc
#    département×année) ou étalée sur toute la période (= structurel, pas un choc ponctuel) ?
diag$data |>
  dplyr::filter(DEP %in% head(dept_stats$DEP, 5)) |>
  ggplot(aes(x = factor(annee), y = resid)) +
  geom_boxplot() +
  facet_wrap(~DEP, scales = "free_y") +
  geom_hline(yintercept = 0, linetype = "dashed")

# Test avant 1999 (possible changement de méthode par l'INSEE)
panel_pre1999 <- panel_loc |> dplyr::filter(annee <= 1999)
panel_post1999 <- panel_loc |> dplyr::filter(annee > 1999)

# Test sans les départements à forte variation
panel_excluded_DEP <- panel_loc |> dplyr::filter(!(DEP %in% c("09","12","16","17","18","19","24","28","31","32","33","35","36","40","43","46","50","53","56","63","64","65","81","82")))
#dplyr::filter(!(DEP %in% c("33","40","44","49","82", "31")))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Simulation: Placebo test for spatial interactions ----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"Use Monte Carlo simulations to evaluate if the estimated coefficients are significant (Placebo test). 
This function attributes random distance to tiers to municipalities  and compare if the simulated 
coefficents are different from the estimated ones. If tehre is no difference, the Placebo test is failed."

result_placebo  <- run_spatial_placebo(
  df             = panel_loc,
  outcome_var    = "agriculture_share",
  indep_var      = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep",
  tier_var       = "dist_nearest_tier1",
  ref_year       = 1968,
  threshold      = 20,
  true_coef      = -0.0223,
  target_group   = "Outside",   # Options: Outside or Within
  B              = 1000         # Number of iterations
)

# Graph
ggplot(data.frame(coef = result_placebo$simulations), aes(x = coef)) +
  geom_density(fill = "#4C72B0", alpha = 0.5) +
  geom_vline(xintercept = result_placebo$true_coef, color = "red", linetype = "dashed", linewidth = 1.2) +
  theme_minimal() +
  labs(
    title    = sprintf("Distribution of Placebo test (Ref: %s)", result_placebo$ref_year),
    subtitle = sprintf("Empirical p-value : %.4f", result_placebo$p_value),
    x        = "Simulated Coefficients",
    y        = "Density"
  )


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Test significativity (Wald) --------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### Across distance bins --------------------------------------

panel_loc <- panel_loc |>
  dplyr::mutate(
    dist_bin = cut(dist_nearest_over_250k_1968, breaks = c(-Inf, 25, 50, Inf))
  )

param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_250k_1968]" #interaction(dist_bin, annee)

resultat_wald <- run_wald_test(
  df             = panel_loc,
  outcome_var    = "asinh(agriculture_total)",  # other outcome: log(agriculture_total + 1)
  indep_var      = "nb_points_IRR",
  instrument_var = "pct_communes_irr_dep",
  tier_var       = "dist_nearest_over_250k",
  ref_year       = 1968,
  
  # Define distance bins
  breaks         = c(-Inf, 25, 50, Inf),
  labels         = c("d_0_25", "d_25_50", "d_50_plus"),
  
  # Select the bins to compare
  compare_labels = c("d_25_50", "d_50_plus")
)

### Across tiers ----------------------------------------------
source(here::here("R", "heterogeneity_distance", "functions_IV_regressions.R"))

run_wald_test_across_tiers(
  df = panel_loc,
  outcome_var = "asinh(agriculture_total)",
  indep_var = "nb_points_IRR",
  tier_var1 = "dist_nearest_over_20k",
  tier_var2 = "dist_nearest_over_250k",
  ref_year = 1968,
  breaks = c(-Inf, 25, 50, Inf),
  labels = c("d_0_25", "d_25_50", "d_50_plus"),
  compare_label = "d_25_50"
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Algorithm: Spatial grid search with to tiers ---------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

"My hypothesis: The effect of irrigation on local labour employment follows a U-shaped curve. I expect the effect to be
positive/zero close to cities (depending on city size), very negative in the intermediate zones, and then to increase 
towards zero further away.

To test this hypothesis, I estimate the effect of irrigation for each distance range relative
to a defined tier (using either a cumulative or an exclusive definition of tiers)."

### ---- 1 parameter: Distance to tiers -----------------------

# Parameters
param_range   <- 20
param_tier    <- "dist_nearest_over_50k"
param_outcome <- "agriculture_share"
param_indep   <- "nb_points_IRR"

# Select distance ranges
selected_ranges <- seq(0, 120, by = 5)

# Apply function
results_grid_search <- map_dfr(selected_ranges, ~algo_grid_search_1D(
  d_start     = .x, 
  range       = param_range, 
  df          = panel_loc, 
  tier_var    = param_tier,
  ref_year    = 1968,
  outcome_var = param_outcome,
  indep_var   = param_indep
))

# Showing results
results_grid_search <- results_grid_search |> 
  filter(!is.na(estimate)) |> 
  mutate(
    ci_low = estimate - (1.96 * std_error),
    ci_high = estimate + (1.96 * std_error)
  )

print(results_grid_search)

# Graph
plot_rolling_window_1d(
  df            = results_grid_search,
  param_tier    = param_tier,
  ref_year =    1968,
  param_outcome = param_outcome,
  param_indep   = param_indep,
  param_range   = param_range,
  y_limits = c(-0.5, 0.25),                                # Borders of the y-axis
  file_name = "grid_search_cumul_t2_agriculture_PTS.png")  # Must be .png

### ---- 2 parameters: Distance size of tiers -----------------

# Parameters
param_outcome <- "log(tertiaire_total + 1)"   # "agriculture_share"
param_indep   <- "nb_points_IRR"
param_year    <- 1968

# Define dimensions to test
ranges_distances  <- seq(10, 120, by = 10)

ranges_km         <- c(5, 10, 20, 50, 100, 300, 500, 800)
dico_ranges_km    <- tibble(
  raw_column      = paste0("dist_nearest_over_", ranges_km, "k"),
  renamed_colum   = paste0("> ", ranges_km, "k hab") 
)

grille_tests <- expand_grid(d = ranges_distances, dico_ranges_km)

# Apply loop function
resultats_2D <- pmap_dfr(
  list(grille_tests$d, grille_tests$raw_column, grille_tests$renamed_colum),
  ~algo_grid_search_2D(
    d_max          = ..1, 
    tier_var       = ..2, 
    nom_population = ..3, 
    ref_year       = param_year,
    df             = panel_loc,
    outcome_var    = param_outcome,
    indep_var      = param_indep,
    instrument_var = "pct_communes_irr_dep"
  )
)

# Graph
resultats_plot <- resultats_2D |> 
  filter(!is.na(estimate)) |> 
  mutate(signif_star = sapply(p_val, get_stars))

resultats_plot$population_label <- factor(
  resultats_plot$population_label, 
  levels = dico_ranges_km$renamed_colum
)

plot_heatmap_2d(
  df            = resultats_plot,
  ref_year      = param_year,
  param_outcome = param_outcome,
  param_indep   = param_indep,
  file_name     = "heatmap_tertiary_PTS_log",
  cap_quantile  = 0.8
)


# /////////////////////////////////////////////////////////////
# ---- PLOTS --------------------------------------------------
# /////////////////////////////////////////////////////////////

source(here::here("R", "heterogeneity_distance", "functions_IV_regressions.R"))

# With labor outcome: share
plot_spatial_bins(res_20k_IHS, 
                  "cities over 20k", 
                  exclude_under_10km = FALSE,
                  file_name = "plot_20k_IHS_all")

# With labor outcome: log
plot_spatial_bins(res_100k_IHS, 
                  "cities over 100k", 
                  exclude_under_10km = FALSE,
                  file_name = "plot_100k_IHS_all")

# Comparing total employment between tiers (log outcome only)
res_20k_IHS$tier  <- "> 20k"
res_100k_IHS$tier <- "> 100k"
res_250k_IHS$tier <- "> 250k"

df_combined_tiers <- rbind(res_20k_IHS, res_100k_IHS, res_250k_IHS)
df_combined_tiers$tier <- factor(df_combined_tiers$tier, levels = c("> 20k", "> 100k", "> 250k"))

plot_spatial_tiers_total(
  df_combined = df_combined_tiers, 
  exclude_under_10km = FALSE, 
  file_name = "comparison_tiers_total_IHS_all"
)

# Slide 1 : Juste l'Agriculture
plot_spatial_bins_filtered(res_20k_IHS, tier_label = "towns (> 20k)", 
                  visible_sectors = c("Agriculture"), 
                  file_name = "plot_tier_1_step1")

# Slide 2 : Agriculture, Industrie et Services (la réallocation)
plot_spatial_bins_filtered(res_20k_IHS, tier_label = "towns (> 20k)", 
                  visible_sectors = c("Agriculture", "Industry", "Services"), 
                  file_name = "plot_tier_1_step2")

# Slide 3 : Le tableau complet (le Total)
plot_spatial_bins_filtered(res_20k_IHS, tier_label = "towns (> 20k)", 
                  visible_sectors = c("Total", "Agriculture", "Industry", "Services"), 
                  file_name = "plot_tier_1_step3")

# Comparing small and major cities (only 2 distance bins)
df_combined_tiers <- rbind(res_20k_IHS, res_250k_IHS)
df_combined_tiers$tier <- factor(df_combined_tiers$tier, levels = c("> 20k", "> 250k"))

plot_spatial_comparison(df_combined_tiers, file_name = "plot_compare_step_1", 
                        visible_sectors = c("Agriculture")) 

plot_spatial_comparison(df_combined_tiers, file_name = "plot_compare_step_2", 
                        visible_sectors = c("Agriculture", "Industry", "Services"))
    
plot_spatial_comparison(df_combined_tiers, file_name = "plot_compare_step_3", 
                        visible_sectors = c("Total", "Agriculture", "Industry", "Services"))

# Seulement les zones lointaines >50km
df_all_tiers <- rbind(res_20k_IHS, res_100k_IHS, res_250k_IHS)
plot_isolated_areas(df_all_tiers, "iso_step3", c("Total", "Agriculture", "Industry", "Services"))

