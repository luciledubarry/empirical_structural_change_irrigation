# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Build the panel: Jointure prélèvements × INSEE --------------
#                  + variables d'analyse (cluster, région, IV)
#                  + contrôles
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

here::i_am("R/01_preparation/build_panel.R")

library(dplyr); library(tidyr); library(stringr); library(sf); library(readxl); library(readr)
source(here::here("R", "general_functions.R"))
source(here::here("R", "01_preparation", "functions_to_process.R"))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Import working databases ----------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

df_insee <- readRDS(here::here("data", "working", "df_insee.rds"))
df_prelev <- readRDS(here::here("data", "working", "prelev_zone_stable_1968_2022.rds"))

### ---- Join -------------------------------------------------
df_insee_bnpe <- df_insee |>
  left_join(
    df_prelev,
    by = c("zone_stable", "annee")
  )
cat("JOIN : panel (BNPE + INSEE)")

### ---- Add options: department, region and NB_REF -----------
df_insee_bnpe <- add_cluster(df_insee_bnpe)
df_insee_bnpe <- add_region(df_insee_bnpe)
df_insee_bnpe <- add_nb_ref(df_insee_bnpe)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Add IV ------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

df_insee_bnpe <- df_insee_bnpe |>
  group_by(dep_key, annee) |>
  mutate(
    # Total des points IRR dans le département pour cette année
    dep_irr_total_year = sum(nb_points_IRR, na.rm = TRUE),
    
    # Nombre de communes avec irrigation dans le département
    dep_communes_with_irr_year = sum(as.numeric(nb_points_IRR > 0), na.rm = TRUE),
    
    # Nombre total de communes dans le département
    dep_total_communes_year = n(),
    
    # Pourcentage de communes irriguées dans le département
    pct_communes_irr_dep = (dep_communes_with_irr_year / dep_total_communes_year)
  ) |>
  ungroup()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Add variables (outcomes and controls) -----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### ---- Irrigation -------------------------------------------

df_insee_bnpe <- df_insee_bnpe |>
  mutate(
    presence_IRR = as.integer(nb_points_IRR > 0)
  )

### ---- Employment -------------------------------------------
df_insee_bnpe <- df_insee_bnpe |>
  mutate(
    # Compute employment shares per sector
    agriculture_share = if_else(emploi_total == 0, 0, agriculture_total / emploi_total),
    industrie_share   = if_else(emploi_total == 0, 0, industrie_total   / emploi_total),
    BTP_share         = if_else(emploi_total == 0, 0, BTP_total         / emploi_total),
    tertiaire_share   = if_else(emploi_total == 0, 0, tertiaire_total   / emploi_total),
    
    # Defining secondary sector
    secondary_total   = BTP_total + industrie_total,
    secondary_share   = BTP_share + industrie_share,

    # Transform absolute employment with IHS
    log_employment  = asinh(emploi_total),
    log_agriculture = asinh(agriculture_total),
    log_industry    = asinh(secondary_total),
    log_services    = asinh(tertiaire_total)
  ) 

### ---- Education ------------------------------------------
# Share of people with high school diploma (or more) per city
df_insee_bnpe <- df_insee_bnpe |>
  mutate(
    
    # Total population
    total_diplomes_25_plus = rowSums(
      pick(matches("^dipl.*25_ans_ou_plus$")), 
      na.rm = TRUE
    ),
    total_diplomes_16_24 = rowSums(
      pick(matches("^dipl.*16.*24.*ans$")), 
      na.rm = TRUE
    ),
    
    # With high school diploma (or more)
    avec_bac_ou_plus_25 = rowSums(
      pick(matches("^dipl.*(bac|uni).*25_ans_ou_plus$")), 
      na.rm = TRUE
    ),
    avec_bac_ou_plus_16_a_24 = rowSums(
      pick(matches("^dipl.*(bac|uni).*16.*24.*ans$")), 
      na.rm = TRUE
    )
  ) |>

  mutate(
    # Share for 24 years old or more and 16-24 years old
    share_bac_or_more_25 = if_else(
      total_diplomes_25_plus > 0,
      avec_bac_ou_plus_25 / total_diplomes_25_plus,
      NA_real_
    ),
    
    share_bac_or_more_16_24 = if_else(
      total_diplomes_16_24 > 0,
      avec_bac_ou_plus_16_a_24 / total_diplomes_16_24,
      NA_real_
    )
  )

### ---- Demography -----------------------------------------
cols_age_hommes <- grep("ans_hommes$|ans_et_plus_hommes$", names(df_insee_bnpe), value = TRUE)
cols_age_base   <- str_remove(cols_age_hommes, "_hommes$") 

for (base in cols_age_base) {
  df_insee_bnpe[[base]] <- coalesce(df_insee_bnpe[[paste0(base, "_hommes")]], 0) + 
    coalesce(df_insee_bnpe[[paste0(base, "_femmes")]], 0)
}

df_insee_bnpe <- df_insee_bnpe |>
  mutate(
    # Total population
    total_hommes = rowSums(pick(all_of(cols_age_hommes)), na.rm = TRUE),
    total_femmes = rowSums(pick(all_of(str_replace(cols_age_hommes, "_hommes", "_femmes"))), na.rm = TRUE),
    population_totale = total_hommes + total_femmes,
    
    # Active population
    pop_15_64_ans_hommes = rowSums(pick(matches("^(de_)?(15|20|25|30|35|40|45|50|55|60).*hommes$")), na.rm = TRUE),
    pop_15_64_ans_femmes = rowSums(pick(matches("^(de_)?(15|20|25|30|35|40|45|50|55|60).*femmes$")), na.rm = TRUE),
    pop_15_64_ans        = pop_15_64_ans_hommes + pop_15_64_ans_femmes,
    
    # Retired population
    pop_65_plus_hommes = rowSums(pick(matches("^(de_)?(65|70|75|80|85|90|95).*hommes$")), na.rm = TRUE),
    pop_65_plus_femmes = rowSums(pick(matches("^(de_)?(65|70|75|80|85|90|95).*femmes$")), na.rm = TRUE),
    pop_65_plus        = pop_65_plus_hommes + pop_65_plus_femmes,
    
    # Share of women in active population
    share_femmes_actifs = pop_15_64_ans_femmes / pop_15_64_ans, 
    
    # Ratio active population over retired population
    ratio_actifs_retraites = if_else(
      pop_65_plus > 0, 
      pop_15_64_ans / pop_65_plus, 
      NA_real_ # if case of pop_65_plus = 0
    )
  )

cat("Added variables!")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Select variables --------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

df_insee_bnpe_filtered <- df_insee_bnpe |>
  select(
    # Age
    -matches("^(de_)?(15|20|25|30|35|40|45|50|55|60|65|70|75|80|85|90|95)"),
    # Diploma
    -starts_with(c("aucun", "diplome")),
    # Irrigation 
    -(starts_with("nb_points_") & !matches("^nb_points_IRR$"))
  )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Save --------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

dir_working <- here::here("data", "working")
dir_no_filter <- here::here("data", "working", "no_filter")
dir.create(dir_no_filter, recursive = TRUE, showWarnings = FALSE)

write_rds(df_insee_bnpe, file.path(dir_working, "panel_insee_bnpe_full.rds"))
write_csv(df_insee_bnpe, file.path(dir_no_filter, "panel_insee_bnpe_full_08_06_26.csv"))

write_rds(df_insee_bnpe_filtered, file.path(dir_working, "panel_insee_bnpe.rds"))
write_csv(df_insee_bnpe_filtered, file.path(dir_working, "panel_insee_bnpe_08_06_26.csv"))

cat("SAVING : merged panel (BNPE + INSEE)\n")


