# =============================================================
# build_panels.R — Jointure prélèvements × agri × INSEE
#                  + variables d'analyse (cluster, région, IV)
# =============================================================

setwd("C:/Users/emili/Desktop/Thèse/Chap1/R_clean")

library(dplyr); library(tidyr)
source("utils_shared.R")
source("functions_cleaning.R")

# ---- Chargement ---------------------------------------------

df_agri <- readRDS("df_agri_20_05_26.rds")
df_insee <- readRDS("df_insee.rds")
df_prelev <- readRDS("prelev_zone_stable_1968_2022.rds")


# ---- Join with withdrawal data --------------------------
df_agri_bnpe <- df_agri |>
  left_join(
    df_prelev,
    by = c("zone_stable", "annee")
  )

df_insee_bnpe <- df_insee |>
  left_join(
    df_prelev,
    by = c("zone_stable", "annee")
  )
# ---- Add cluster and region--------------------------

df_agri_bnpe <- add_cluster(df_agri_bnpe,)
df_insee_bnpe <- add_cluster(df_insee_bnpe)

df_agri_bnpe <- add_region(df_agri_bnpe)
df_insee_bnpe <- add_region(df_insee_bnpe)

# ---- Add NB_REF for DID analysis --------------------------

df_agri_bnpe <- add_nb_ref(df_agri_bnpe)
df_insee_bnpe <- add_nb_ref(df_insee_bnpe)

# ---- Add IV -------------------------------------
df_agri_bnpe <- df_agri_bnpe %>%
  group_by(dep_key, annee) %>%
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_total_year = sum(nb_points_IRR, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_year = sum(as.numeric(nb_points_IRR > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_dep = (dep_communes_with_irr_year / dep_total_communes_year)
  ) %>%
  ungroup()

df_agri_bnpe <- df_agri_bnpe %>%
  group_by(dep_key, annee) %>%
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_CONT_total_year = sum(nb_points_IRR_CONT, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_CONT_year = sum(as.numeric(nb_points_IRR_CONT > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_CONT_dep = (dep_communes_with_irr_CONT_year / dep_total_communes_year)
  ) %>%
  ungroup()

df_agri_bnpe <- df_agri_bnpe %>%
  group_by(dep_key, annee) %>%
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_SOUT_total_year = sum(nb_points_IRR_SOUT, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_SOUT_year = sum(as.numeric(nb_points_IRR_SOUT > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_SOUT_dep = (dep_communes_with_irr_SOUT_year / dep_total_communes_year)
  ) %>%
  ungroup()

df_insee_bnpe <- df_insee_bnpe %>%
  group_by(dep_key, annee) %>%
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_total_year = sum(nb_points_IRR, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_year = sum(as.numeric(nb_points_IRR > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_dep = (dep_communes_with_irr_year / dep_total_communes_year)
  ) %>%
  ungroup()

df_insee_bnpe <- df_insee_bnpe %>%
  group_by(dep_key, annee) %>%
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_CONT_total_year = sum(nb_points_IRR_CONT, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_CONT_year = sum(as.numeric(nb_points_IRR_CONT > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_CONT_dep = (dep_communes_with_irr_CONT_year / dep_total_communes_year)
  ) %>%
  ungroup()

df_insee_bnpe <- df_insee_bnpe %>%
  group_by(dep_key, annee) %>%
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_SOUT_total_year = sum(nb_points_IRR_SOUT, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_SOUT_year = sum(as.numeric(nb_points_IRR_SOUT > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_SOUT_dep = (dep_communes_with_irr_SOUT_year / dep_total_communes_year)
  ) %>%
  ungroup()


# --- Add treatment thresholds ----------

df_agri_bnpe <- df_agri_bnpe %>%
  arrange(zone_stable, annee) %>% 
  group_by(zone_stable) %>%
  mutate(
    D1 = as.integer(cummax(nb_points_IRR >= 1)),
    D2 = as.integer(cummax(nb_points_IRR >= 2)),
    D3 = as.integer(cummax(nb_points_IRR >= 3)),
    D4 = as.integer(cummax(nb_points_IRR >= 4))
  ) %>%
  ungroup()

df_agri_bnpe <- df_agri_bnpe %>%
  arrange(zone_stable, annee) %>% 
  group_by(zone_stable) %>%
  mutate(
    D1_CONT = as.integer(cummax(nb_points_IRR_CONT >= 1)),
    D2_CONT = as.integer(cummax(nb_points_IRR_CONT >= 2)),
    D3_CONT = as.integer(cummax(nb_points_IRR_CONT >= 3)),
    D4_CONT = as.integer(cummax(nb_points_IRR_CONT >= 4))
  ) %>%
  ungroup()

df_agri_bnpe <- df_agri_bnpe %>%
  arrange(zone_stable, annee) %>% 
  group_by(zone_stable) %>%
  mutate(
    D1_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 1)),
    D2_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 2)),
    D3_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 3)),
    D4_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 4))
  ) %>%
  ungroup()

df_insee_bnpe <- df_insee_bnpe %>%
  arrange(zone_stable, annee) %>% 
  group_by(zone_stable) %>%
  mutate(
    D1 = as.integer(cummax(nb_points_IRR >= 1)),
    D2 = as.integer(cummax(nb_points_IRR >= 2)),
    D3 = as.integer(cummax(nb_points_IRR >= 3)),
    D4 = as.integer(cummax(nb_points_IRR >= 4))
  ) %>%
  ungroup()

df_insee_bnpe <- df_insee_bnpe %>%
  arrange(zone_stable, annee) %>% 
  group_by(zone_stable) %>%
  mutate(
    D1_CONT = as.integer(cummax(nb_points_IRR_CONT >= 1)),
    D2_CONT = as.integer(cummax(nb_points_IRR_CONT >= 2)),
    D3_CONT = as.integer(cummax(nb_points_IRR_CONT >= 3)),
    D4_CONT = as.integer(cummax(nb_points_IRR_CONT >= 4))
  ) %>%
  ungroup()

df_insee_bnpe <- df_insee_bnpe %>%
  arrange(zone_stable, annee) %>% 
  group_by(zone_stable) %>%
  mutate(
    D1_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 1)),
    D2_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 2)),
    D3_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 3)),
    D4_SOUT = as.integer(cummax(nb_points_IRR_SOUT >= 4))
  ) %>%
  ungroup()

# ---- Add relative variable for the outcome ---------------

# Average farm area
df_agri_bnpe <- df_agri_bnpe %>%
  mutate(
    average_area_farm = if_else(
      all_area_ha > 0,
      all_farms / all_area_ha,
      0
    )
  )


#Relative value (share) for farm size

df_agri_bnpe <- create_relative_variables_area(df_agri_bnpe)


#Relative values (share) for specialisation

df_agri_bnpe <- create_relative_variables_opex(df_agri_bnpe)

#Aggregate by large specilisation 
df_agri_bnpe <- create_aggregated_variables_opex(df_agri_bnpe)

# Aggregate labor data
cols_to_sum <- c("Agriculture", "Industrie", "Batiment_et_travaux_publics", "Tertiaire")

for (col in cols_to_sum) {
  df_insee_bnpe[[col]] <- as.numeric(df_insee_bnpe[[paste0(col, "_Femmes")]]) +
    as.numeric(df_insee_bnpe[[paste0(col, "_Hommes")]])
}

df_insee_bnpe$Total <- rowSums(
  df_insee_bnpe[, cols_to_sum],
  na.rm = TRUE
)

#Share of each labor sector 
cols_to_share <- c('Agriculture', 'Industrie', 
                   'Batiment_et_travaux_publics', 'Tertiaire')

df_insee_bnpe <- df_insee_bnpe %>%
  mutate(
    across(
      all_of(cols_to_share),
      list(share = ~ if_else(
        Total == 0,
        0,
        . / Total
      )),
      .names = '{.col}_share'
    )
  )

#Create secondary share
df_insee_bnpe$Secondary_share = df_insee_bnpe$Batiment_et_travaux_publics_share + df_insee_bnpe$Industrie_share

#Aggregated population categories 

df_insee_bnpe$De_0_a_4_ans    <- df_insee_bnpe$De_0_a_4_ans_Hommes    + df_insee_bnpe$De_0_a_4_ans_Femmes
df_insee_bnpe$De_5_a_9_ans    <- df_insee_bnpe$De_5_a_9_ans_Hommes    + df_insee_bnpe$De_5_a_9_ans_Femmes
df_insee_bnpe$De_10_a_14_ans  <- df_insee_bnpe$De_10_a_14_ans_Hommes  + df_insee_bnpe$De_10_a_14_ans_Femmes
df_insee_bnpe$De_15_a_19_ans  <- df_insee_bnpe$De_15_a_19_ans_Hommes  + df_insee_bnpe$De_15_a_19_ans_Femmes
df_insee_bnpe$De_20_a_24_ans  <- df_insee_bnpe$De_20_a_24_ans_Hommes  + df_insee_bnpe$De_20_a_24_ans_Femmes
df_insee_bnpe$De_25_a_29_ans  <- df_insee_bnpe$De_25_a_29_ans_Hommes  + df_insee_bnpe$De_25_a_29_ans_Femmes
df_insee_bnpe$De_30_a_34_ans  <- df_insee_bnpe$De_30_a_34_ans_Hommes  + df_insee_bnpe$De_30_a_34_ans_Femmes
df_insee_bnpe$De_35_a_39_ans  <- df_insee_bnpe$De_35_a_39_ans_Hommes  + df_insee_bnpe$De_35_a_39_ans_Femmes
df_insee_bnpe$De_40_a_44_ans  <- df_insee_bnpe$De_40_a_44_ans_Hommes  + df_insee_bnpe$De_40_a_44_ans_Femmes
df_insee_bnpe$De_45_a_49_ans  <- df_insee_bnpe$De_45_a_49_ans_Hommes  + df_insee_bnpe$De_45_a_49_ans_Femmes
df_insee_bnpe$De_50_a_54_ans  <- df_insee_bnpe$De_50_a_54_ans_Hommes  + df_insee_bnpe$De_50_a_54_ans_Femmes
df_insee_bnpe$De_55_a_59_ans  <- df_insee_bnpe$De_55_a_59_ans_Hommes  + df_insee_bnpe$De_55_a_59_ans_Femmes
df_insee_bnpe$De_60_a_64_ans  <- df_insee_bnpe$De_60_a_64_ans_Hommes  + df_insee_bnpe$De_60_a_64_ans_Femmes
df_insee_bnpe$De_65_a_69_ans  <- df_insee_bnpe$De_65_a_69_ans_Hommes  + df_insee_bnpe$De_65_a_69_ans_Femmes
df_insee_bnpe$De_70_a_74_ans  <- df_insee_bnpe$De_70_a_74_ans_Hommes  + df_insee_bnpe$De_70_a_74_ans_Femmes
df_insee_bnpe$De_75_a_79_ans  <- df_insee_bnpe$De_75_a_79_ans_Hommes  + df_insee_bnpe$De_75_a_79_ans_Femmes
df_insee_bnpe$De_80_a_84_ans  <- df_insee_bnpe$De_80_a_84_ans_Hommes  + df_insee_bnpe$De_80_a_84_ans_Femmes
df_insee_bnpe$De_85_a_89_ans  <- df_insee_bnpe$De_85_a_89_ans_Hommes  + df_insee_bnpe$De_85_a_89_ans_Femmes
df_insee_bnpe$De_90_a_94_ans  <- df_insee_bnpe$De_90_a_94_ans_Hommes  + df_insee_bnpe$De_90_a_94_ans_Femmes
df_insee_bnpe$X95_ans_et_plus <- df_insee_bnpe$`95_ans_et_plus_Hommes` + df_insee_bnpe$`95_ans_et_plus_Femmes`


# Totaux par sexe
df_insee_bnpe$Total_Hommes <- rowSums(df_insee_bnpe[, grep("_Hommes$", names(df_insee_bnpe))], na.rm = TRUE)
df_insee_bnpe$Total_Femmes <- rowSums(df_insee_bnpe[, grep("_Femmes$", names(df_insee_bnpe))], na.rm = TRUE)

# Population totale
df_insee_bnpe$Population_totale <- df_insee_bnpe$Total_Hommes + df_insee_bnpe$Total_Femmes

df_insee_bnpe$Pop_15_64_ans <- rowSums(
  df_insee_bnpe[, c(
    "De_15_a_19_ans_Hommes", "De_15_a_19_ans_Femmes",
    "De_20_a_24_ans_Hommes", "De_20_a_24_ans_Femmes",
    "De_25_a_29_ans_Hommes", "De_25_a_29_ans_Femmes",
    "De_30_a_34_ans_Hommes", "De_30_a_34_ans_Femmes",
    "De_35_a_39_ans_Hommes", "De_35_a_39_ans_Femmes",
    "De_40_a_44_ans_Hommes", "De_40_a_44_ans_Femmes",
    "De_45_a_49_ans_Hommes", "De_45_a_49_ans_Femmes",
    "De_50_a_54_ans_Hommes", "De_50_a_54_ans_Femmes",
    "De_55_a_59_ans_Hommes", "De_55_a_59_ans_Femmes",
    "De_60_a_64_ans_Hommes", "De_60_a_64_ans_Femmes"
  )],
  na.rm = TRUE
)


# ---- Save --------

write_rds(df_agri_bnpe, "panel_agri_bnpe_20_05_26.rds")
write_rds(df_insee_bnpe, "panel_insee_bnpe.rds")

write_csv(df_agri_bnpe, "panel_agri_bnpe_20_05_26.csv")
write_csv(df_insee_bnpe, "panel_insee_bnpe_15_05_26.csv")
