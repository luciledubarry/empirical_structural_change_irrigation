# //////////////////////////////////////////////////////////////////////
# Sensitivity analysis: Difference-in-differences regressions
# DiD baseline: without spatial heterogeneity --------------------------
# //////////////////////////////////////////////////////////////////////

"Difference-in-difference regressions with estimator Sun & Abraham (2021) using sunab() package."

here::i_am("R/03_estimations/did_baseline.R")
library(fixest); library(dplyr); library(tidyr); library(WeightIt)
library(ggplot2); library(HonestDiD); library(knitr); library(scales)

source(here::here("R", "03_estimations", "functions_did.R"))

# Import processed data
panel_loc <- readRDS(here::here("data", "processed", "panel_loc_constant_tier.rds"))

# Folder to save regression tables, figures and working docs: Code -> docs -> DiD
folder_table <- here::here("docs", "did", "tables")
folder_cache <- here::here("docs", "did", "cache")
folder_graph <- here::here("docs", "did", "figures")

invisible(lapply(
  c(folder_graph, folder_table, folder_cache),
  dir.create, recursive = TRUE, showWarnings = FALSE
))

# /////////////////////////////////////////////////////////////
# ---- 1. Preparation -----------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 1.1. Build staggered panel with period index ----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Add a period index (from 1-9) to fix irregular year gaps
panel_did <- panel_loc |>
  mutate(
    annee_num = as.numeric(as.character(annee)),
    year_id    = as.integer(NB_REF),
    log_pop_1968 = log(pmax(population_totale_1968, 1)),
    has_irr      = !is.na(nb_points_IRR) & nb_points_IRR > 0
  )

# Identify always-takers (treated in 1968 or before)
always_takers <- panel_did |>
  slice_min(year_id, n = 1, with_ties = FALSE, by = zone_stable) |>
  filter(has_irr) |>
  pull(zone_stable)

# Remove these municipalities
panel_did <- panel_did |>
  filter(!zone_stable %in% always_takers) |>

# Distinguish treated and never-treated
  mutate(
    # Identify if the municipality has been treated (NA otherwise)
    is_treated     = any(has_irr),
    # Find the year of the first irrigation point; put 10000 for never-treated
    treat_period   = if (is_treated[1]) min(year_id[has_irr]) else 10000L,
    treatment_year = if (is_treated[1]) min(annee_num[has_irr]) else 10000,
    .by = zone_stable
  ) |>
  select(-has_irr)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 1.2. Pre-regression checks ----------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Check cohort distribution (must be enough never-treated = 10000)
panel_did |>
  distinct(zone_stable, treatment_year, treat_period) |>
  count(treat_period, treatment_year) |>
  print()

# Check whether treatment is absorbing (does nb_points_IRR decrease?)
reversals <- panel_did |>
  filter(is_treated, year_id > treat_period) |>
  summarise(
    n_post_obs = n(),
    n_zero_after_treat = sum(nb_points_IRR == 0, na.rm = TRUE),
    pct_reversals = mean(nb_points_IRR == 0, na.rm = TRUE) * 100
  )
print(reversals)


# /////////////////////////////////////////////////////////////
# ---- 2. Descriptive statistics ------------------------------
# /////////////////////////////////////////////////////////////

# Parameters
YEAR_INIT <- 1968

SECT_NIV <- c(
  emp_tot  = "Total employment",
  emp_agri = "Agriculture",
  emp_ind  = "Industry",
  emp_serv = "Services"
)

SECT_IHS <- c(
  log_employment  = "Total employment (IHS)",
  log_agriculture = "Agriculture (IHS)",
  log_industry    = "Industry (IHS)",
  log_services    = "Services (IHS)"
)

# Ajout de l'indicateur groupe et des niveaux d'emploi bruts (inverse de l'IHS = sinh)
panel_desc <- panel_did |>
  mutate(
    groupe = factor(
      if_else(is_treated, "Treated", "Controls"),
      levels = c("Controls", "Treated")
    ),
    emp_tot  = sinh(log_employment),
    emp_agri = sinh(log_agriculture),
    emp_ind  = sinh(log_industry),
    emp_serv = sinh(log_services)
  )

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2.1 Moyenne par année et test de différence -----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1) Sur les niveaux bruts d'emploi (sinh)
tab_emp_year_niv <- make_year_diff_table(panel_desc, SECT_NIV)

# 2) Sur les outcomes exacts des régressions (IHS : log_*)
tab_emp_year_ihs <- make_year_diff_table(panel_desc, SECT_IHS)

cat("\n--- EMPLOI MOYEN PAR ANNEE (Niveaux bruts : Traités vs Contrôles) ---\n")
print(kable(fmt_year_table(tab_emp_year_niv, digits = 1), align = "lcrrrrr"))

cat("\n--- EMPLOI MOYEN PAR ANNEE (IHS : Traités vs Contrôles) ---\n")
print(kable(fmt_year_table(tab_emp_year_ihs, digits = 3), align = "lcrrrrr"))

# Exports CSV et LaTeX
write.csv(tab_emp_year_niv, file.path(folder_table, "desc_emploi_par_annee_niveaux.csv"), row.names = FALSE)
write.csv(tab_emp_year_ihs, file.path(folder_table, "desc_emploi_par_annee_ihs.csv"),     row.names = FALSE)

writeLines(
  as.character(kable(
    fmt_year_table(tab_emp_year_niv, digits = 1),
    format   = "latex",
    booktabs = TRUE,
    col.names = c("Secteur", "Année", "Contrôles (ET)", "Traités (ET)", "Diff. (T - C)", "Diff. norm.", "p-val"),
    caption  = "Emploi communal moyen par année et par secteur : Contrôles vs Traités (niveaux)",
    label    = "tab:desc_emp_year_niv"
  )),
  file.path(folder_table, "desc_emploi_par_annee_niveaux.tex")
)

writeLines(
  as.character(kable(
    fmt_year_table(tab_emp_year_ihs, digits = 3),
    format   = "latex",
    booktabs = TRUE,
    col.names = c("Secteur", "Année", "Contrôles (ET)", "Traités (ET)", "Diff. (T - C)", "Diff. norm.", "p-val"),
    caption  = "Emploi communal moyen par année et par secteur : Contrôles vs Traités (IHS)",
    label    = "tab:desc_emp_year_ihs"
  )),
  file.path(folder_table, "desc_emploi_par_annee_ihs.tex")
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2.4 Statistiques descriptives : traités vs contrôles ---
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

DIST_1968 <- c(
  dist_nearest_over_20k_1968  = "Distance to nearest city above 20k inhab.",
  dist_nearest_over_100k_1968 = "Distance to nearest city above 100k inhab.",
  dist_nearest_over_250k_1968 = "Distance to nearest city above 250k inhab."
)

SHARES_1968 <- c(
  agriculture_share_1968 = "Agriculture",
  secondary_share_1968   = "Industry",
  tertiaire_share_1968   = "Services"
)

POP_1968 <- c(
  population_totale_1968 = "Population",
  log_pop_1968           = "Population (log)"
)

DESC_PANELS <- list(
  "Panel A. Employment (IHS)"               = SECT_IHS,
  "Panel B. Sectoral employment shares"     = SHARES_1968,
  "Panel C. Population"                     = POP_1968,
  "Panel D. Distance to the nearest city"   = DIST_1968
)

desc_tab <- make_desc_table(
  panel_desc, DESC_PANELS,
  year_init  = 1968,
  digits     = c(2, 3, 2, 1),                      # par panel (A, B, C, D)
  digits_var = c(population_totale_1968 = 0),      # population en niveau : sans décimale
  var_equal  = FALSE,                              # TRUE = Student classique
  csv_path   = file.path(folder_table, "desc_traites_vs_controles_1968.csv"),
  tex_path   = file.path(folder_table, "desc_traites_vs_controles_1968.tex")
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2.2 Graphiques d'évolution de l'emploi ----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Groupes de cohortes à composition fixe sur 1968-2022
panel_plot <- panel_desc |>
  mutate(
    cohorte_grp = factor(
      case_when(
        treatment_year == 10000 ~ "Never-treated",
        treatment_year < 2006   ~ "Early treated (1975-1999)",
        TRUE                    ~ "Late treated (2006-2022)"
      ),
      levels = c(
        "Never-treated",
        "Early treated (1975-1999)",
        "Late treated (2006-2022)"
      )
    )
  )

pal_cohort <- c(
  "Never-treated"             = "#C84B31",
  "Early treated (1975-1999)" = "#0033CC",
  "Late treated (2006-2022)"  = "#0099CC"
)

theme_did <- theme_minimal(base_size = 11) +
  theme(
    legend.position  = "bottom",
    strip.text       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# --- Préparation des données agrégées par année et par vague ---

# 1) Moyennes en IHS + centrage en Base 0 (= 1968)
ihs_long <- panel_plot |>
  select(zone_stable, annee_num, cohorte_grp, all_of(names(SECT_IHS))) |>
  pivot_longer(
    cols      = all_of(names(SECT_IHS)),
    names_to  = "var_code",
    values_to = "val"
  )

ihs_init <- ihs_long |>
  filter(annee_num == YEAR_INIT) |>
  select(zone_stable, var_code, val_init = val)

plot_ihs <- ihs_long |>
  left_join(ihs_init, by = c("zone_stable", "var_code")) |>
  mutate(
    val_b0  = val - val_init,
    secteur = factor(SECT_IHS[var_code], levels = unname(SECT_IHS))
  ) |>
  summarise(
    moyenne   = mean(val,    na.rm = TRUE),
    delta_ihs = mean(val_b0, na.rm = TRUE),
    .by = c(annee_num, cohorte_grp, secteur)
  )

# 2) Moyennes, Base 100 (= 1968) et Médianes en niveaux bruts
plot_niv <- panel_plot |>
  select(zone_stable, annee_num, cohorte_grp, all_of(names(SECT_NIV))) |>
  pivot_longer(
    cols      = all_of(names(SECT_NIV)),
    names_to  = "var_code",
    values_to = "emploi"
  ) |>
  mutate(secteur = factor(SECT_NIV[var_code], levels = unname(SECT_NIV))) |>
  group_by(annee_num, cohorte_grp, secteur) |>
  summarise(
    moyenne = mean(emploi, na.rm = TRUE),
    mediane = median(emploi, na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(cohorte_grp, secteur) |>
  mutate(
    moy_init   = moyenne[annee_num == YEAR_INIT][1],
    indice_100 = 100 * moyenne / moy_init
  ) |>
  ungroup()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Graphique 1 : Moyenne en IHS par vague de traitement
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

p1_ihs <- save_trend_plot(
  plot_ihs, "moyenne",
  title    = "Mean employment at the municipality level (IHS)",
  y_lab    = "Mean employment (IHS)",
  filename = "desc_01_moyenne_ihs_vagues.png"
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Graphique 2 : Variation cumulée Base 0 = 1968 (en IHS)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

p2_base0_ihs <- save_trend_plot(
  plot_ihs, "delta_ihs",
  title    = paste0("Variation cumulée de l'emploi en IHS (Base 0 = ", YEAR_INIT, ")"),
  y_lab    = paste0("Variation cumulée en IHS (Base 0 en ", YEAR_INIT, ")"),
  filename = "desc_02_base0_ihs_vagues.png",
  hline    = 0
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Graphique 3 : Indice Base 100 = 1968 (en niveaux) par vague
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

p3_base100_niv <- save_trend_plot(
  plot_niv, "indice_100",
  title    = paste0("Dynamique de l'emploi agrégé par secteur (Base 100 = ", YEAR_INIT, ")"),
  y_lab    = paste0("Indice en niveaux (Base 100 en ", YEAR_INIT, ")"),
  filename = "desc_03_base100_niveaux_vagues.png",
  hline    = 100
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Graphique 4 : Médiane en niveaux par vague de traitement
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

p4_mediane <- save_trend_plot(
  plot_niv, "mediane",
  title    = "Évolution de l'emploi communal médian par secteur (en niveaux)",
  y_lab    = "Nombre médian d'emplois par commune",
  filename = "desc_04_mediane_niveaux_vagues.png",
  y_labels = label_number(big.mark = " ")
)

# Graphique 1: Moyenne IHS -> justifie directement l'hypothèse de tendances 
# parallèles sur la transformation IHS de l'emploi, en conservant les niveaux initiaux.
# 
# Graphique 2: Base 0 en IHS -> moyenne de (IHS_t - IHS_1968), superpose les trois 
# vagues à 0 en 1968 pour lire directement l'écart additif en points d'IHS (aligné 
# sur les effets fixes communaux de sunab(), à poids égal par commune).
# 
# Graphique 3: Base 100 en niveaux -> montre la dynamique macroéconomique (emplois agrégés).
# Les grandes villes (contrôles) semblent réduire l'industrie et les services,
# peut-être refaire ce graphique en excluant les villes au-dessus d'une certaine taille,
# ou ajouter des effets fixes département x année.
# 
# Graphique 4: Médiane en niveaux -> donne des ordres de grandeur en nombre d'emplois 
# pour une commune typique, sans distorsion par les grandes villes ni par les valeurs proches de zéro.


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2.3 Tableau de comparaison des variables de contrôle ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CTRL_INIT <- c(
  emp_tot                    = paste0("Emploi total (", YEAR_INIT, ")"),
  emp_agri                   = paste0("Emploi agricole (", YEAR_INIT, ")"),
  emp_ind                    = paste0("Emploi industriel (", YEAR_INIT, ")"),
  emp_serv                   = paste0("Emploi services (", YEAR_INIT, ")"),
  population_totale_1968     = "Population (1968)",
  population_totale_2022     = "Population (2022)",
  dist_nearest_over_20k_1968 = "Distance ville de plus de 20 000 hab. (1968)",
  agriculture_share_1968     = "Part emploi agricole (1968)",
  secondary_share_1968       = "Part emploi secondaire (1968)",
  tertiaire_share_1968       = "Part emploi tertiaire (1968)"
)

CTRL_MEAN <- c(
  precip_cumul_season = "Précipitations saisonnières (moy. période)",
  swi_mean_season     = "Indice d'humidité des sols SWI (moy. période)"
)

bal_ctrl <- make_balance_table(
  panel_desc,
  init_vars = CTRL_INIT,
  mean_vars = CTRL_MEAN,
  year_init = YEAR_INIT,
  csv_path  = file.path(folder_table, "desc_balance_controles.csv"),
  tex_path  = NULL # passer file.path(folder_table, "desc_balance_controles.tex") si besoin LaTeX
)

# Les communes traitées sont plus agricoles (en emploi total et en part)
# et plus petites en niveau brut en 1968, à cause des grandes métropoles
# comptabilisées dans les contrôles.


# /////////////////////////////////////////////////////////////
# ---- 3. Regressions -----------------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 3.1 Verify parallel trends assumption -----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Define parameters for DiD regressions
setFixest_fml(
  ..y       = ~ c(log_employment, log_agriculture, log_industry, log_services),
  ..meteo   = ~ precip_cumul_season + swi_mean_season,
  ..fe_base = ~ zone_stable + DEP^annee,
  ..fe_cond = ~ zone_stable + DEP^annee +
    annee[dist_nearest_over_20k_1968] +
    annee[log_pop_1968] +
    annee[agriculture_share_1968] +
    annee[secondary_share_1968]
)

### ---- Tables - baseline ------------------------------------

# 1. without weather controls and varying slopes: only FE
mod_base <- run_did(data = panel_did, cond = FALSE)
etable(mod_base) # ATT per year
etable(lapply(mod_base, summary, agg = "ATT")) # overall ATT

print_wald_pre(mod_base,  "Baseline (FE only)")

# 2. conditional on controls
mod_cond <- run_did(data = panel_did, cond = TRUE)
etable(mod_cond) # ATT per year
etable(lapply(mod_cond, summary, agg = "ATT")) # overall ATT

print_wald_pre(mod_cond,  "Conditionnel (DEP^annee + controls)")


### ---- Tables - robustness -----------------------------------
#### ---- excluding some departments ---------------------------

# Exclure les départements avec des données BNPE incertaines
deps_rupture <- panel_did |>
  distinct(DEP, annee_num, pct_communes_irr_dep) |>
  arrange(DEP, annee_num) |>
  group_by(DEP) |>
  mutate(saut = pct_communes_irr_dep - dplyr::lag(pct_communes_irr_dep)) |>
  summarise(max_saut = max(saut, na.rm = TRUE), .groups = "drop") |>
  filter(max_saut > 0.25) |> # (> +25 points de % en un recensement)
  pull(DEP)

mod_clean <- run_did(data = panel_did |> filter(!DEP %in% deps_rupture))

etable(lapply(mod_clean, summary, agg = "ATT"))


#### ---- event study with a balanced window ------------------

# Select only cohorts 1990 (4), 1999 (5), 2006 (6) + never-treated (10000)
# The [-3 ; +3] window covers 7 consecutive years per cohort (3 pre and 4 post-treatment)

keep_window     <- panel_did$treat_period %in% c(4, 5, 6, 10000)
mod_window      <- run_did(subset = keep_window)

cat("\n--- Fenêtre équilibrée [-3 ; +3] : Échantillon complet ---\n")
etable(mod_window, keep_raw = "::(-3|-2|0|1|2|3)$")

# While excluding departments
keep_window_clean <- keep_window & !panel_did$DEP %in% deps_rupture
mod_window_clean <- run_did(subset = keep_window_clean)

cat("\n--- Fenêtre équilibrée [-3 ; +3] : Sans ruptures BNPE ---\n")
etable(mod_window_clean, keep_raw = "::(-3|-2|0|1|2|3)$")


#### ---- without major cities ---------------------------------

comm_68 <- panel_did |>
  filter(annee_num == 1968) |>
  distinct(zone_stable, .keep_all = TRUE)

seuils_68 <- comm_68 |>
  filter(is_treated) |>
  summarise(
    pop_min  = quantile(population_totale_1968, 0.01, na.rm = TRUE),
    pop_max  = quantile(population_totale_1968, 0.99, na.rm = TRUE),
    agri_min = max(quantile(agriculture_share_1968, 0.01, na.rm = TRUE), 0.01)
  )

zones_68 <- comm_68 |>
  filter(
    population_totale_1968 >= seuils_68$pop_min,
    population_totale_1968 <= seuils_68$pop_max,
    agriculture_share_1968 >= seuils_68$agri_min
  ) |>
  pull(zone_stable)

# Différences normalisées Imbens & Woolridge entre traités et contrôles
bind_rows(
  check_bal(comm_68, "Complet"),
  check_bal(comm_68 |> filter(zone_stable %in% zones_68), "Filtre (P01-P99 pop + agri)")
) |>
  print()

# DiD complet hors grandes villes et communes peu agricoles
keep_rural <- panel_did$zone_stable %in% zones_68
mod_rural  <- run_did(data = panel_did |> filter(keep_rural))

cat("\n--- ATT : Sans grandes villes & communes peu agricoles ---\n")
etable(lapply(mod_rural, summary, agg = "ATT"))

cat("\n--- EVENT STUDY : Pré-périodes et post-périodes (fenêtre [-4 ; +4]) ---\n")
etable(
  mod_rural,
  agg      = "period",
  keep_raw = "::(-4|-3|-2|0|1|2|3|4)$",
  headers  = c("Emploi total", "Agriculture", "Industrie", "Services")
)

print_wald_pre(mod_rural, "Rural filtré (fenêtre [-4 ; +4])", t_min = -4, t_max = 4)


keep_win <- panel_did$zone_stable %in% zones_68 &
  panel_did$treat_period %in% c(4, 5, 6, 10000)
mod_window_rural <- run_did(subset = keep_win)
etable(mod_window_rural, keep_raw = "::(-3|-2|0|1|2|3)$")
print_wald_pre(mod_window_rural, t_min = -3, t_max = 3)

### ---- Figures -----------------------------------------------

p_cond <- plot_did_event_study(
  mod_cond,
  save_path = file.path(folder_graph, "did_event_study_controls.png")
)
print(p_cond)

# Figure with excluding specific departments
p_clean <- plot_did_event_study(
  mod_clean,
  save_path = file.path(folder_graph, "did_event_study_clean_bnpe.png")
)
print(p_clean)

# Figure excluding major cities and those without agriculture
p_rural <- plot_did_event_study(
  mod_rural,
  save_path = file.path(folder_graph, "did_event_study_no_major_cities.png")
)
print(p_rural)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 3.2 No-anticipation test (ref.p = -2) -----------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Drops cohort 2 (1975) since it has no t = -2 observation; directly tests year_id::-1
mod_anti <- run_did(ref_p = -2, subset = ~ treat_period != 2)

# Check coefficient & p-value on year_id::-1 (should be insignificant)
etable(mod_anti, keep_raw = "::-1$")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 3.3 Specific effects per cohort -----------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cat("\n--- ATT par cohorte : Échantillon complet (mod_cond) ---\n")
etable(lapply(mod_cond, summary, agg = "cohort"))

# Cohort 2 = 1975 ..... Cohort 9 = 2022


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 3.4 Different treatment intensity (1, 2, 3, 4) --------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Compares municipalities that reach >= k irrigation points against never-treated units

selected_outcomes <- c("log_employment", "log_agriculture", "log_industry", "log_services")
k_values          <- c(1, 2, 3, 4)

# Regress with controls (cond = TRUE)
mods_k <- lapply(k_values, \(k) run_intensity_did(panel_did, k, outcomes = selected_outcomes, cond = TRUE))
names(mods_k) <- paste0("k>=", k_values)

for (y in selected_outcomes) {
  cat("\n==================", y, "==================\n")
  mods_y <- if (length(selected_outcomes) > 1) {
    lapply(mods_k, \(m) summary(m[[which(selected_outcomes == y)]], agg = "ATT"))
  } else {
    lapply(mods_k, summary, agg = "ATT")
  }
  print(etable(mods_y, headers = names(mods_k)))
}


# /////////////////////////////////////////////////////////////
# ---- 4. Honest DiD ------------------------------------------
# /////////////////////////////////////////////////////////////

# Vérification que extract_sunab() reproduise fixest
es_chk <- extract_sunab(mod_rural[[1]])
ct_chk <- summary(mod_rural[[1]], agg = "period")$coeftable
ct_chk <- ct_chk[grep("::-?[0-9]+$", rownames(ct_chk)), ]
stopifnot(
  max(abs(es_chk$betahat - ct_chk[, "Estimate"])) < 1e-10,
  max(abs(sqrt(diag(es_chk$sigma)) - ct_chk[, "Std. Error"])) < 1e-10
)

# Exécution HonestDiD avec cache versionné (supprimer le .rds pour recalculer)
cache_file <- file.path(folder_cache, "honest_did_cond_cache.rds")

if (file.exists(cache_file)) {
  honest_res <- readRDS(cache_file)
} else {
  w_t0  <- c(1, 0, 0, 0)       # Effet immédiat (t = 0)
  w_t1  <- c(0, 1, 0, 0)       # Horizon t = 1
  w_avg <- rep(0.25, 4)        # Effet moyen sur t = 0..3
  
  honest_res <- list(
    emp_t0  = run_honest_target(mod_rural[[1]], "Total employment", "t = 0",    w_t0),
    ind_avg = run_honest_target(mod_rural[[3]], "Industry",         "t = 0..3", w_avg),
    agri_t1 = run_honest_target(mod_rural[[2]], "Agriculture",      "t = 1",    w_t1)
  )
  saveRDS(honest_res, cache_file)
}

honest_table <- bind_rows(lapply(honest_res, `[[`, "summary"))
print(honest_table)


# /////////////////////////////////////////////////////////////
# ---- 5. Entropy balancing -----------------------------------
# /////////////////////////////////////////////////////////////

# EB sur l'échantillon filtré (zones_68) en excluant les villes peu agricoles
# et celles avec une taille de population extrême. 

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 5.1 Calcul des poids ATT sur 1968 ---------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 1 ligne par commune en 1968 sur l'échantillon filtré

# Variables de contrôles sélectionnées
bal_vars <- c(
  "log_pop_1968", "log_employment", "log_agriculture",
  "agriculture_share_1968", "secondary_share_1968",
  "dist_nearest_over_20k_1968", "region"
)

comm_ebal <- panel_did |>
  filter(annee_num == 1968, zone_stable %in% zones_68) |>
  distinct(zone_stable, .keep_all = TRUE) |>
  mutate(treated = as.integer(is_treated)) |>
  drop_na(all_of(bal_vars))

# Entropy balancing : moments = 2 équilibre moyennes ET variances des variables continues
# (passer à moments = 1 si la convergence échoue ou si l'ESS chute trop)
w_ebal_obj <- weightit(
  treated ~ log_pop_1968 + log_employment + log_agriculture +
    agriculture_share_1968 + secondary_share_1968 +
    dist_nearest_over_20k_1968 + factor(region),
  data     = comm_ebal,
  method   = "ebal",
  estimand = "ATT",
  moments  = 2
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 5.2 Diagnostics : ESS, poids extrêmes et équilibre ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Vérifier l'ESS (Effective Sample Size) des contrôles et l'absence de poids extrêmes
print(summary(w_ebal_obj))

comm_ebal <- comm_ebal |>
  mutate(w_ebal = w_ebal_obj$weights)

vars_check <- c("population_totale_1968", "log_pop_1968", "log_employment",
                "agriculture_share_1968", "log_agriculture")

# Vérification des différences normalisées pondérées (doivent toutes tendre vers 0.00)
bind_rows(
  check_bal_weighted(comm_ebal, vars_check, w_col = NULL,     label = "Filtré non pondéré"),
  check_bal_weighted(comm_ebal, vars_check, w_col = "w_ebal", label = "Filtré + Entropy Balancing")
) |>
  print()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 5.3 Estimations DiD pondérées (sunab + weights) -------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Rattacher les poids communaux constants au panel filtré
panel_ebal <- panel_did |>
  inner_join(comm_ebal |> select(zone_stable, w_ebal), by = "zone_stable")

# Échantillon filtré complet (pondéré)
mod_ebal <- run_did(data = panel_ebal, weights = ~w_ebal)

cat("\n--- ATT : Filtré + Entropy Balancing ---\n")
etable(lapply(mod_ebal, summary, agg = "ATT"))

cat("\n--- Event Study [-4 ; +4] : Filtré + Entropy Balancing ---\n")
etable(
  mod_ebal,
  agg      = "period",
  keep_raw = "::(-4|-3|-2|0|1|2|3|4)$",
  headers  = c("Emploi total", "Agriculture", "Industrie", "Services")
)

# Garde-fou : vérifier que extract_sunab() reproduit exactement fixest avec weights
es_w <- extract_sunab(mod_ebal[[1]])
ct_w <- summary(mod_ebal[[1]], agg = "period")$coeftable
ct_w <- ct_w[grep("::-?[0-9]+$", rownames(ct_w)), ]
cat("\nVérification extract_sunab() pondéré :",
    sprintf("diff_beta = %.2e | diff_se = %.2e\n",
            max(abs(es_w$betahat - ct_w[, "Estimate"])),
            max(abs(sqrt(diag(es_w$sigma)) - ct_w[, "Std. Error"]))))

# Test de Wald joint sur les pré-tendances (pondéré)
for (m in mod_ebal) {
  dv  <- as.character(m$fml)[2]
  res <- wald_sunab_pre(m)
  cat(sprintf("%-16s | F(%d, %d) = %5.2f | p = %.4f\n",
              dv, res$df1, res$df2, res$F_stat, res$p_val))
}


