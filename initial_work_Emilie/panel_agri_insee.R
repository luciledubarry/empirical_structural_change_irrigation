# =============================================================
# main.R — Pipeline nettoyage Agreste + BNPE
# =============================================================

setwd("C:/Users/emili/Desktop/Thèse/Chap1/R_clean")

library(dplyr); library(purrr); library(tidyverse); library(conflicted)
library(readxl)
conflict_prefer("filter", "dplyr")

source("utils_shared.R")
source("functions_cleaning.R")

# ---- Paramètres ---------------------------------------------

DATA_DIR          <- "raw_data/"
YEARS_AREA        <- c(1970, 1979, 1988, 2000, 2010)
YEARS_OPEX        <- c(1988, 2000, 2010)
YEARS_OPEX_ALL    <- c(1988, 2000, 2010, 2020)
ANNEES_CT         <- c(1970, 1979, 1988, 2000, 2010, 2020)
YEARS_LABOR   <- c(1968, 1975, 1982, 1990, 1999, 2006, 2011, 2016, 2022)
YEARS_POP     <- YEARS_LABOR

# ---- Données agricole---------------------------------------------

df_area <- load_years(YEARS_AREA, "FDS_G_2003_", DATA_DIR)
df_opex <- load_years(YEARS_OPEX, "FDS_G_2002_", DATA_DIR)

df_area[["2020"]] <- read_csv(paste0(DATA_DIR, "FDS_RA2020_001_2020.csv"),
                              show_col_types = FALSE,
                              col_types = cols(CODE_GEO = col_character()))
df_opex[["2020"]] <- df_area[["2020"]]
# ---- Pivot --------------------------------------------------

result_area <- process_by_years(df_area, YEARS_AREA, "G_2003_LIB_DIM2", "G_2003_LIB_DIM3")
df_area_com <- lapply(result_area$commune, \(d)
                      if ("geo_id" %in% names(d)) rename(d, COM = geo_id) else d)

df_area_agg <- result_area$agg

result_opex <- process_by_years(df_opex, YEARS_OPEX, "G_2002_LIB_DIM2", "G_2002_LIB_DIM3",
                                special_fun = special_2020)

df_opex_com <- lapply(result_opex$commune, \(d)
                      if ("geo_id" %in% names(d)) rename(d, COM = geo_id) else d)

df_opex_agg <- result_opex$agg

# ---- Données emploi (labor) ---------------------------------

data_labor <- setNames(lapply(YEARS_LABOR, \(yr)
                              read_excel(paste0(DATA_DIR, "pop-act2554-empl-sa-sexe-cd-6822.xlsx"),
                                         sheet = paste0("COM_", yr), skip = 14)[-1, ] |>
                                mutate(COM = paste0(`Département\r\nen géographie courante`,
                                                    `Commune\r\nen géographie courante`))
), as.character(YEARS_LABOR))


# ---- Données population ------------------------------------

data_pop <- setNames(lapply(YEARS_POP, \(yr)
                            read_excel(paste0(DATA_DIR, "pop-sexe-age-quinquennal6822.xlsx"),
                                       sheet = paste0("COM_", yr), skip = 12)[-1, ] |>
                              mutate(COM = paste0(`Département\nen géographie courante`,
                                                  `Commune\nen géographie courante`))
), as.character(YEARS_POP))


# ---- Secret statistique + ventilation pour les données agricoles ----------------------
# ---- Area --------------------------------------------------

# POUR MERCREDI 20 : REFAIRE TOURNER A PARTIR d'ICI
df_area_com_vent <- lapply(df_area_com, remplacer_na_par_zero)

for (col in c("Ensemble - Exploitations [VALEUR]",
              "Ensemble - Superficie agricole utilisée (ha) [VALEUR]",
              "Ensemble - Unités de travail annuel (UTA) [VALEUR]"))
  df_area_com_vent <- remplir_ensemble_na(df_area_com_vent, df_area_agg, col)

df_area_com_vent <- preparer_df_area(df_area_com_vent, YEARS_AREA)
df_area_com_vent <- ventiler_diff_par_annee_area(df_area_com_vent, df_area_agg)

# ---- Opex --------------------------------------------------

df_opex_com_vent <- lapply(df_opex_com[as.character(YEARS_OPEX)], remplacer_na_par_zero)


df_opex_com_vent <- remplir_ensemble_na(df_opex_com_vent, df_opex_agg, "Ensemble - Exploitations [VALEUR]")
df_opex_com_vent <- remplir_ensemble_na(df_opex_com_vent, df_opex_agg, "Ensemble - Superficie agricole utilisée (ha) [VALEUR]")
df_opex_com_vent <- remplir_ensemble_na(df_opex_com_vent, df_opex_agg, "Ensemble - Production brute standard (millier d'euros) [VALEUR]")
df_opex_com_vent <- remplir_ensemble_na(df_opex_com_vent, df_opex_agg, "Ensemble - Unités de travail annuel (UTA) [VALEUR]")

df_opex_com_vent <- preparer_df_opex(df_opex_com_vent, YEARS_OPEX)
df_opex_com_vent <- ventiler_diff_par_annee_opex(df_opex_com_vent, df_opex_agg)
df_opex_com_vent[["2020"]] <- df_opex_com[["2020"]]




# ---- Simplification des noms --------------------------------

df_opex_simp <- lapply(names(df_opex_com_vent), \(yr) {
  if (yr == "2020") simplify_opex_2020_names(df_opex_com_vent[[yr]])
  else              simplify_opex_names(df_opex_com_vent[[yr]])
}) |> setNames(names(df_opex_com_vent))

df_opex_simp_clean <- lapply(names(df_opex_simp), \(a) {
  df <- df_opex_simp[[a]]
  names(df) <- names(df) |> str_replace("_uta$", "_work") |> str_replace("_etp$", "_work")
  names(df) <- make.unique(names(df), sep = "_dup")
  df |> select(-matches("_dup\\d+$")) |> mutate(annee = as.integer(a))
}) |> setNames(names(df_opex_simp))

saveRDS(df_opex_simp_clean, "df_opex_simp_clean.rds")


df_area_simp_clean <- lapply(df_area_com_vent, simplify_area_names)

saveRDS(df_area_simp_clean, "df_area_simp_clean.rds")

data_labor_simp <- simplify_labor_names(data_labor)


data_pop_simp <- simplify_pop_names(data_pop)


################### Create a panel structure : merge by stable zone ############

table_zone <- readRDS("correspondance_longue.rds")

# Pour df_area_simp_clean
df_area_simp_clean <- lapply(df_area_simp_clean, function(df) {
  names(df)[names(df) == "ANNREF"] <- "annee"
  df
})




# Colonnes a ne PAS sommer (identifiants, labels, metadata)
cols_exclure <- c("COM", "NOM", "ANNREF", "FRANCE", "FRDOM", "REGION", "DEP", 
                  "annee", "diff", "all_farms_sum", "ensemble_exploit_sum")

# Fonction generique pour une liste de dataframes

agregger_zones_stables <- function(df_list, corresp_longue, cols_exclure) {
  
  t0 <- proc.time()
  corresp_by_year <- split(corresp_longue, corresp_longue$annee)
  cat("Split corresp_longue :", (proc.time() - t0)["elapsed"], "sec\n")
  
  results <- map(names(df_list), function(an) {
    cat("\n--- Année", an, "---\n")
    
    t1 <- proc.time()
    df <- df_list[[an]] |> mutate(annee = as.integer(an))
    cat("  mutate :", (proc.time() - t1)["elapsed"], "sec\n")
    
    cols_impute    <- grep("_impute$", names(df), value = TRUE)
    cols_a_exclure <- unique(c(cols_exclure, cols_impute, "annee", "zone_stable"))
    corresp_an     <- corresp_by_year[[an]]
    
    t2 <- proc.time()
    df_joined <- df |>
      left_join(corresp_an, by = c("annee", "COM" = "code_annee")) |>
      filter(!is.na(zone_stable))
    cat("  left_join + filter :", (proc.time() - t2)["elapsed"], "sec\n")
    
    t3 <- proc.time()
    # Forcer numeric sur toutes les colonnes non-exclues encore en character
    # (les valeurs Agreste arrivent avec virgules/espaces comme "1 234,5")
    df_joined <- df_joined |>
      mutate(across(
        !all_of(intersect(cols_a_exclure, names(df_joined))) & where(is.character),
        ~ suppressWarnings(as.numeric(gsub(",", ".", gsub(" ", "", .x))))
      ))
    
    result <- df_joined |>
      group_by(annee, zone_stable) |>
      summarise(
        across(
          where(is.numeric) & !all_of(intersect(cols_a_exclure, names(cur_data()))),
          sum, na.rm = TRUE
        ),
        .groups = "drop"
      )
    cat("  group_by + summarise :", (proc.time() - t3)["elapsed"], "sec\n")
    
    result
  })
  
  t4 <- proc.time()
  out <- bind_rows(results)
  cat("\nbind_rows :", (proc.time() - t4)["elapsed"], "sec\n")
  
  out
}
# Application
df_area_agrege  <- agregger_zones_stables(df_area_simp_clean,  table_zone, cols_exclure)
df_opex_agrege  <- agregger_zones_stables(df_opex_simp_clean,  table_zone, cols_exclure)

#panel agri
df_agri <- df_area_agrege |>
  full_join(df_opex_agrege, by = c("annee", "zone_stable"))



cols_exclure_census <- c(
  "Region_en_geographie_courante",
  "Departement_en_geographie_courante", 
  "Commune_en_geographie_courante",
  "Indicateur_de_stabilite_de_la_commune",
  "Departement_en_geographie_2024",
  "Libelle_de_commune",
  "COM",
  "annee",
  "zone_stable"
)
cols_meta <- c(
  "Region_en_geographie_courante",
  "Departement_en_geographie_courante",
  "Commune_en_geographie_courante",
  "Indicateur_de_stabilite_de_la_commune",
  "Departement_en_geographie_2024",
  "Libelle_de_commune",
  "COM"
)

data_labor_simp <- lapply(data_labor_simp, function(df) {
  df |> mutate(across(!all_of(cols_meta), as.numeric))
})

data_pop_simp <- lapply(data_pop_simp, function(df) {
  df |> mutate(across(!all_of(cols_meta), as.numeric))
})

df_labor_agrege <- agregger_zones_stables(data_labor_simp, table_zone, cols_exclure_census)
df_pop_agrege   <- agregger_zones_stables(data_pop_simp,   table_zone, cols_exclure_census)

df_insee <- df_labor_agrege |>
  full_join(df_pop_agrege, by = c("annee", "zone_stable"))


# ---- ADDING COLUMS -----------------------------


df_insee <- df_insee |>
  mutate(
    Agriculture_Total = Agriculture_Hommes + Agriculture_Femmes,
    Industrie_Total   = Industrie_Hommes   + Industrie_Femmes,
    BTP_Total         = Batiment_et_travaux_publics_Hommes + Batiment_et_travaux_publics_Femmes,
    Tertiaire_Total   = Tertiaire_Hommes   + Tertiaire_Femmes,
    Emploi_Total      = Agriculture_Total  + Industrie_Total + BTP_Total + Tertiaire_Total
  )


#################### Sauvergarde ###############

write_rds(df_area_agrege, "df_area_agrege.rds")
write_rds(df_opex_agrege, "df_opex_agrege.rds")

write_csv(df_agri, "df_agri_13_05.csv")
write_rds(df_agri, "df_agri_16_05_26.rds")

write_rds(df_labor_agrege, "df_labor_agrege.rds")
write_rds(df_pop_agrege, "df_pop_agrege.rds")

write_rds(df_insee, "df_insee.rds")
write_csv(df_insee, "df_insee_13_05_26.csv")
