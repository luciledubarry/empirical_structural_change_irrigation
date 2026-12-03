# ////////////////////////////////////////////////////////////////////////
# Examine sources of endogeneity: autocorrelation and reverse causality ----
# ////////////////////////////////////////////////////////////////////////

here::i_am("R/04_diagnostics/sources_endogeneity.R")

library(readr); library(fixest); library(dplyr); library(tidyr)
library(ggplot2); library(spdep); library(plm)
source(here::here("R", "03_estimations", "functions_IV_regressions.R"))

# Import processed data
panel_loc <- readRDS(here::here("data", "processed", "panel_loc_constant_tier.rds"))

# /////////////////////////////////////////////////////////////
## ---- Measure autocorrelation -------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ---- Test spatial autocorrelation: Moran's test -----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Requires geometry --> zonal_map joined with panel_loc
zonal_map <- st_read(here::here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)

map_2022 <- zonal_map |> 
  select(zone_stable, geom) |>
  left_join(
    panel_loc |> filter(annee == 2022), 
    by = "zone_stable"
  ) |>
  drop_na(nb_points_IRR, agriculture_share, pct_communes_irr_dep) |>
  mutate(presence_IRR = as.integer(nb_points_IRR > 0)) # Modify irrigation as binary variable

### ---- Test: autocorrelation of irrigation points ----------
# Moran's test with Monte Carlo simulations (999 simulations)
test_moran_irri <- run_moran_test(map_2022, "presence_IRR")

### ---- Test: autocorrelation of the instrument -------------
map_dep <- map_2022 |>
  group_by(DEP) |>
  summarise(
    pct_irr_dep = mean(pct_communes_irr_dep, na.rm = TRUE),
    agri_share_mean = mean(agriculture_share, na.rm = TRUE)
  ) |> 
  filter(!is.na(pct_irr_dep))

test_moran_inst <- run_moran_test(map_dep, "pct_irr_dep")

### ---- Test: autocorrelation of agriculture share -----------
test_moran_agri <- run_moran_test(map_2022, "agriculture_share")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### ---- Test temporal autocorrelation: Breusch-Godfrey's test ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Breusch-Godfrey's test for panel data
pdata <- pdata.frame(panel_loc, index = c("zone_stable", "annee"))
modele_plm <- plm(agriculture_share ~ nb_points_IRR, data = pdata, model = "within")
pbgtest(modele_plm)


# /////////////////////////////////////////////////////////////
## ---- Testing reverse causality: Granger test ---------------
# /////////////////////////////////////////////////////////////

data_reverse_causality <- panel_loc |> mutate(time_laspe = dense_rank(annee))
identified_panel <- panel(data_reverse_causality, panel.id = ~ zone_stable + time_laspe)

# Logic: Regress current irrigation on past values of employment share
# Evidence of reverse causality if past employment share can significantly predict new irrigation points
# such as farmers react to labor market changes by building irrigation

### ---- Test of reverse causality ----------------------------
# Dependent variable: Irrigation at time t
# Independent variable: Agriculture share and irrigation at t-1
mod_reverse <- feols(
  nb_points_IRR ~ l(agriculture_share, 1) + l(nb_points_IRR, 1) | 
    zone_stable + annee^region, 
  cluster = param_cluster,
  weights = param_weights,
  data = identified_panel
)

### ---- Test of direct causality ------------------------------
# Independent variable: Agriculture share at time t
# Dependent variable: Irrigation and agriculture share at t-1
mod_forward <- feols(
  agriculture_share ~ l(nb_points_IRR, 1) + l(agriculture_share, 1) | 
    zone_stable + annee^region, 
  weights = param_weights,
  cluster = param_cluster,
  data = identified_panel
)

etable(
  mod_reverse, mod_forward, 
  headers = c("Reverse causality (Employment -> Irrigation)", "Forward causality (Irrigation -> Employment)"),
  fitstat = ~ n + r2,
  extralines = list("Weights (density)"= rep("Yes", 2))
)

