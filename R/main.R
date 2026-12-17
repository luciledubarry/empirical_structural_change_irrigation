# ==============================================================================
# Main script of LUCE_IRRI project
# ==============================================================================

## ---- 1. Tout d'abord ouvrir LUCE_IRRI.Rproj ---------------------------------
library(here)

## ---- 2. Choisir quelles étapes faire tourner (mettre FALSE pour sauter la création des panels) ----
run_preparation  <- FALSE  # Mettre les données brutes en panel
run_localisation <- FALSE  # Ajouter la localisation au panel
run_analysis     <- TRUE   # Stats descriptives, diagnostics, endogénéité
run_estimations  <- TRUE   # Régressions IV et DiD

## ---- 3. Fonction pour exécuter les scripts avec chronomètre -----------------
run_script <- function(path) {
  full_path <- here(path)
  if (!file.exists(full_path)) {
    stop("Script introuvable : ", full_path)
  }
  message("\n>>> Lancement : ", path)
  t0 <- Sys.time()
  
  source(full_path, local = new.env(parent = globalenv()))
  
  dt <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  message("<<< Terminé en ", dt, " s : ", path)
  invisible(gc())
}

## ---- 4. Exécuter les scripts ------------------------------------------------
if (run_preparation) {
  run_script("R/preparation/process_irrigation.R")
  run_script("R/preparation/process_insee.R")
  run_script("R/preparation/build_panel.R")
}

if (run_localisation) {
  run_script("R/localisation/stable_zone.R")
  run_script("R/localisation/build_panel_loc.R")
  run_script("R/localisation/add_weather_data.R")
  run_script("R/localisation/add_water_agencies.R")
  run_script("R/localisation/add_iv.R")
}

if (run_analysis) {
  run_script("R/analysis/des_statistics.R")
  run_script("R/analysis/diagnostics.R")
  run_script("R/analysis/sources_endogeneity.R")
}

if (run_estimations) {
  run_script("R/estimations/iv_tiers.R")
  run_script("R/estimations/did_baseline.R")
}

message("\nPipeline terminé avec succès.")
