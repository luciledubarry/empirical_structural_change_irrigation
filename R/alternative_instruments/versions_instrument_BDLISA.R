# //////////////////////////////////////////////////////////////////////
# ---- Different versions for instrumenting geology --------------------
# //////////////////////////////////////////////////////////////////////

# Try different versions to build an new instrument = soil suitability x departmental irrigation trend per year
# based on Duflo and Pande's (2005) paper

# Database: BDILSA v3 from BRGM (Sept. 2022)
# Website: bdlisa.eaufrance.fr
# Format: GeoPackage (.gpkg)
# Variables: "nature" (potentialité d'aquifer), "milieu" (type de porosité) and "état" (présence d'une nappe)
# Projection: Lambert 93 - EPSG::2154

# ~~~~ Variables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# "Nature": unité aquifère (5), unité semi-perméable (6), unite imperméable (7)
# "Milieu": poreux (1), matricielle/fissures (4), matricielle/fractures (7), matricielle/krastique (8),
#           fissuré (2), fracturé (11), krastique (3), fractures/fissures (6), krastique/fissures (5),
#           matricielle/fractures/krastique (9), multi-milieux (10)
# "Etat": nappe incconue (0), captive (1), libre (2), libre et captive (3), alternativement (4),
#         semi-captive (5), sans objet (X), sans nappe (6). 

library(sf)
library(dplyr)
library(terra)
library(exactextractr)
library(here)
library(fixest)
library(tidyr)
library(purrr)
library(ggplot2)

setFixest_nthreads(max(1, parallel::detectCores() - 1))
sf_use_s2(FALSE)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Construire instruments géologiques : versions A, B, C, D --------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# VERSIONS (emboîtées : A ⊇ B ⊇ C ⊇ D)
#   A : au moins une couche qualifiante sous la zone (toutes profondeurs)
#   B : entité qualifiante au sommet de la pile (rang <= RANG_MAX) = affleurant
#   C : B + nappe libre / libre et captive / alternativement (état 2, 3, 4)
#   D : C + exclusion des milieux karstiques (milieux 8 et 9)
#
### ---- 0. Paramètres ---------------------------------------------------

gpkg <- here("data", "raw", "BDLISA", "BDLISA_V3_METRO.gpkg")

RES_M    <- 100   # résolution du raster (m). Tester 50 en robustesse.
RANG_MAX <- 1     # 1 = sommet de pile ; 2 = tolère une couche non aquifère au-dessus

NATURE_AQ      <- c("5")                       # unité aquifère
MILIEU_ALL     <- c("1", "4", "7", "8", "9")   # poreux + matriciels
MILIEU_NOKARST <- c("1", "4", "7")             # sans 8 et 9 (karst)
ETAT_LIBRE     <- c("2", "3", "4")             # libre, libre/captive, alternativement

# Couches du GeoPackage
L_EH   <- "entites_niveau3_extension"   # attributs des entités niveau 3
L_PE   <- "polyg_elementaires"          # polygones élémentaires
L_PILE <- "table_pile_entites_niv3"     # table des piles

# Colonnes
COL_EH_CODE <- "codeeh"
COL_EH_NAT  <- "natureeh"
COL_EH_MIL  <- "milieueh"
COL_EH_ETAT <- "etateh"
COL_PE_ID   <- "codepoly"
COL_PILE_PE <- "CodePoly"
COL_PILE_EH <- "CodeEH"
COL_PILE_RG <- "OrdRelatif"

variantes <- c("inst_A", "inst_B", "inst_C", "inst_D")

### ---- 1. Inspection du GeoPackage -------------------------------------

print(st_layers(gpkg))

read_table <- function(layer, cols = NULL) {
  q <- if (is.null(cols)) {
    sprintf("SELECT * FROM \"%s\"", layer)
  } else {
    sprintf("SELECT %s FROM \"%s\"", paste(cols, collapse = ", "), layer)
  }
  x <- st_read(gpkg, query = q, quiet = TRUE)
  if (inherits(x, "sf")) x <- st_drop_geometry(x)
  as_tibble(x)
}

### ---- 2. Attributs des entités (sans géométrie) -----------------------

eh <- read_table(L_EH, c(COL_EH_CODE, COL_EH_NAT, COL_EH_MIL, COL_EH_ETAT)) |>
  transmute(
    codeeh = as.character(.data[[COL_EH_CODE]]),
    nature = as.character(.data[[COL_EH_NAT]]),
    milieu = as.character(.data[[COL_EH_MIL]]),
    etat   = as.character(.data[[COL_EH_ETAT]])
  ) |>
  distinct(codeeh, .keep_all = TRUE)

### ---- 3. Flags A-D par polygone élémentaire (via la table des piles) ----

pile <- read_table(L_PILE) |>
  transmute(
    id_pe  = as.character(.data[[COL_PILE_PE]]),
    codeeh = as.character(.data[[COL_PILE_EH]]),
    rang   = as.integer(.data[[COL_PILE_RG]])
  ) |>
  left_join(eh, by = "codeeh")

message(sprintf("Lignes de pile sans attributs d'entité : %.2f %%",
                100 * mean(is.na(pile$nature))))

flags <- pile |>
  mutate(
    aq    = nature %in% NATURE_AQ & milieu %in% MILIEU_ALL,
    aq_nk = nature %in% NATURE_AQ & milieu %in% MILIEU_NOKARST,
    libre = etat %in% ETAT_LIBRE
  ) |>
  group_by(id_pe) |>
  summarise(
    inst_A = as.integer(any(aq)),
    inst_B = as.integer(any(aq & rang <= RANG_MAX)), 
    inst_C = as.integer(any(aq & libre & rang <= RANG_MAX)),
    inst_D = as.integer(any(aq_nk & libre & rang <= RANG_MAX)),
    # optionnel : as.integer(any(aq & libre)),  
    .groups = "drop"
  )

### ---- 4. Polygones élémentaires + flags -------------------------------

pe <- st_read(gpkg, layer = L_PE, quiet = TRUE) |>
  transmute(id_pe = as.character(.data[[COL_PE_ID]])) |>
  st_transform(2154) |>
  st_make_valid() |>
  st_collection_extract("POLYGON") |>
  inner_join(flags, by = "id_pe")   # polygones sans pile : comptés 0

### ---- 5. Communes et rasterisation (une fois, 4 versions) -------------

communes <- st_read(here("data", "working", "zonal_map_constant_tier.gpkg"),
                    quiet = TRUE) |>
  st_transform(2154) |>
  st_make_valid() |>
  st_collection_extract("POLYGON") |>
  select(zone_stable)

tpl  <- rast(ext(vect(communes)), resolution = RES_M, crs = "EPSG:2154")
vpe  <- vect(pe)

rasters <- lapply(variantes, function(v) {
  rasterize(vpe, tpl, field = v, background = 0,
            datatype = "INT1U", filename = tempfile(fileext = ".tif"))
})
inst_stack <- rast(rasters)
names(inst_stack) <- variantes

### ---- 6. Part de surface communale par version ------------------------

shares <- exact_extract(inst_stack, communes, fun = "mean",
                        append_cols = "zone_stable", progress = TRUE) |>
  as_tibble() |>
  rename_with(~ sub("^mean\\.", "", .x), starts_with("mean."))

### ---- 7. Variables continues et binaires (seuils 25 % et 50 %) --------

out <- shares |>
  mutate(
    across(all_of(variantes), ~ as.integer(.x > 0.25), .names = "{.col}_b25"),
    across(all_of(variantes), ~ as.integer(.x > 0.50), .names = "{.col}_b50")
  ) |>
  rename_with(~ paste0(.x, "_pct"), all_of(variantes))

### ---- 8. Vérifications ------------------------------------------------

# Emboîtement : A >= B >= C >= D (par construction des flags)
stopifnot(
  all(out$inst_A_pct >= out$inst_B_pct - 1e-6, na.rm = TRUE),
  all(out$inst_B_pct >= out$inst_C_pct - 1e-6, na.rm = TRUE),
  all(out$inst_C_pct >= out$inst_D_pct - 1e-6, na.rm = TRUE)
)

print(summary(select(out, ends_with("_pct"))))
print(round(cor(select(out, ends_with("_pct")), use = "complete.obs"), 2))
print(sapply(select(out, matches("_b(25|50)$")), table))

# Si A et B sont presque identiques : la comparaison apprend peu.
# Si A >> B : une part importante du signal de A vient d'aquifères sous couverture.

### ---- 9. Sauvegarde --------------------------------------------------

saveRDS(out, here("data", "processed", "bdlisa_instruments_ABCD.rds"))



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Tester 1st, reduced form et 2SLS pour les instruments A à D ------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Instrument de la version v :  z_v = géologie_v (part de surface) x part de communes irriguées du département
#
# Pour chaque outcome et chaque version, on estime :
#   1. Premier étage :  ENDOG ~ z_v + contrôles | FE
#   2. Forme réduite :  outcome ~ z_v + contrôles | FE
#   3. 2SLS          :  outcome ~ contrôles | FE | ENDOG ~ z_v
#
# Choix méthodologiques:
#   - F de premier étage = t^2 cluster-robuste du coefficient de l'instrument
#     (modèle juste identifié : un instrument, un régresseur endogène).
#   - Instruments standardisés (écart-type 1) pour que premier étage et forme
#     réduite soient comparables entre versions (A couvre plus de surface que D).
#     Le coefficient 2SLS est invariant à cette normalisation.
#   - Forme réduite = test robuste aux instruments faibles (équivalent d'un
#     test d'Anderson-Rubin dans le cas juste identifié) : à regarder en priorité
#     si le F est faible.
#
### ---- 0. Paramètres ----------------------------------------------------

PANEL_RDS <- here("data", "processed", "panel_loc_constant_tier.rds")
INST_RDS  <- here("data", "processed", "bdlisa_instruments_ABCD.rds")

ID      <- "zone_stable"
YEAR    <- "annee"
REGION  <- "region"
CLUSTER <- "DEP"

ENDOG   <- "nb_points_IRR"
S_VAR   <- "pct_communes_irr_dep"

# Outcomes : emploi en niveau et en part, par secteur
OUTCOMES <- c("log_emploi", "log_agri", "log_indus", "log_services",
              "agriculture_share", "secondary_share", "tertiaire_share")

CONTROLS <- c("precip_cumul_season", "swi_mean_season")
SLOPES   <- c("dist_nearest_over_20k_1968", "agriculture_share_1968",
              "secondary_share_1968", "tertiaire_share_1968")

GEO_SUFFIX    <- "pct"   # "pct" (part de surface), "b25" ou "b50" (binaires)
STANDARDISE   <- TRUE    # z / sd(z)
GEO_X_CLIMATE <- FALSE   # TRUE : ajoute géologie x (précipitations, SWI) en contrôle

variantes <- c(A = "inst_A", B = "inst_B", C = "inst_C", D = "inst_D")
geo_cols  <- setNames(paste0(variantes, "_", GEO_SUFFIX), names(variantes))

vc <- as.formula(paste0("~", CLUSTER))

dir.create(here("output", "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(here("output", "figures"), recursive = TRUE, showWarnings = FALSE)

### ---- 1. Données ---------------------------------------------------------

panel <- readRDS(PANEL_RDS) |>
  mutate(
    across(all_of(ID), as.character),
    log_emploi   = log(emploi_total + 1),
    log_agri     = log(agriculture_total + 1),
    log_indus    = log(secondary_total + 1),
    log_services = log(tertiaire_total + 1)
  )

inst <- readRDS(INST_RDS) |> mutate(across(all_of(ID), as.character))

dat <- panel |>
  left_join(select(inst, all_of(c(ID, unname(geo_cols)))), by = ID)

stopifnot(all(OUTCOMES %in% names(dat)),
          all(c(ENDOG, S_VAR, CONTROLS, SLOPES, REGION, YEAR, CLUSTER) %in% names(dat)))

# Instruments = géologie x S_dt
for (v in names(variantes)) {
  z <- dat[[geo_cols[[v]]]] * dat[[S_VAR]]
  if (STANDARDISE) z <- z / sd(z, na.rm = TRUE)
  dat[[paste0("z_", v)]] <- z
}

# Même échantillon pour les 4 versions : les NA doivent coïncider
na_pattern <- dat |>
  summarise(across(starts_with("z_"), ~ sum(is.na(.x))))
print(na_pattern)
stopifnot(n_distinct(unlist(na_pattern)) == 1)

### ---- 2. Effets fixes et contrôles -----------------------------------

# region^annee absorbe annee seul ; pentes variables = covariable 1968 x année
fe_rhs <- paste(c(paste0(REGION, "^", YEAR), ID,
                  paste0(SLOPES, "[", YEAR, "]")), collapse = " + ")

ctrl_rhs <- function(v) {
  ctr <- CONTROLS
  if (GEO_X_CLIMATE) ctr <- c(ctr, paste0(geo_cols[[v]], ":", CONTROLS))
  paste(ctr, collapse = " + ")
}

### ---- 3. Estimation d'un couple (outcome, version) ---------------------

fit_one <- function(y, v) {
  z   <- paste0("z_", v)
  rhs <- ctrl_rhs(v)
  
  rf <- feols(as.formula(sprintf("%s ~ %s + %s | %s", y, z, rhs, fe_rhs)),
              data = dat, vcov = vc)
  iv <- feols(as.formula(sprintf("%s ~ %s | %s | %s ~ %s", y, rhs, fe_rhs, ENDOG, z)),
              data = dat, vcov = vc)
  list(rf = rf, iv = iv)
}

row_of <- function(model, term, stage, y, v, F_fs) {
  ct <- coeftable(model, vcov = vc)
  tibble(
    outcome = y, variant = v, stage = stage,
    est = unname(ct[term, "Estimate"]),
    se  = unname(ct[term, "Std. Error"]),
    p   = unname(ct[term, 4]),
    n   = nobs(model),
    F_first_stage = F_fs
  )
}

tidy_fit <- function(fit, y, v) {
  z  <- paste0("z_", v)
  fs <- fit$iv$iv_first_stage[[ENDOG]]
  ct_fs <- coeftable(fs, vcov = vc)
  F_fs  <- unname((ct_fs[z, "Estimate"] / ct_fs[z, "Std. Error"])^2)
  
  bind_rows(
    row_of(fs,     z,                   "1. Premier étage",  y, v, F_fs),
    row_of(fit$rf, z,                   "2. Forme réduite",  y, v, F_fs),
    row_of(fit$iv, paste0("fit_", ENDOG), "3. 2SLS",         y, v, F_fs)
  )
}

### ---- 4. Boucle sur outcomes x versions --------------------------

fits <- list()
res  <- list()

for (y in OUTCOMES) {
  fits[[y]] <- list()
  for (v in names(variantes)) {
    message(sprintf("-> %s | version %s", y, v))
    fits[[y]][[v]] <- fit_one(y, v)
    res[[paste(y, v)]] <- tidy_fit(fits[[y]][[v]], y, v)
  }
}

res <- bind_rows(res) |>
  mutate(ci_lo = est - 1.96 * se,
         ci_hi = est + 1.96 * se,
         variant = factor(variant, levels = names(variantes)))

write.csv(res, here("output", "tables", "iv_variants_all_stages.csv"), row.names = FALSE)

### ---- 5. Tableaux de synthèse ----------------------------------------------

#### ---- 5a. 1st stage -------------------------------------------------------
first_stage_tab <- res |>
  filter(stage == "1. Premier étage", outcome == OUTCOMES[1]) |>
  select(variant, est, se, p, F_first_stage, n)
print(first_stage_tab)

#### ---- 5b. Estimations 2SLS et reduced form --------------------------------
wide <- res |>
  filter(stage != "1. Premier étage") |>
  mutate(cell = sprintf("%.3f (%.3f)%s", est, se,
                        case_when(p < 0.01 ~ "***", p < 0.05 ~ "**",
                                  p < 0.1 ~ "*", TRUE ~ ""))) |>
  select(outcome, stage, variant, cell) |>
  pivot_wider(names_from = variant, values_from = cell) |>
  arrange(stage, outcome)
print(wide, n = Inf)
write.csv(wide, here("output", "tables", "iv_variants_wide.csv"), row.names = FALSE)

#### ---- 5c. Stabilité du 2SLS entre versions --------------------------------
stability <- res |>
  filter(stage == "3. 2SLS") |>
  group_by(outcome) |>
  summarise(
    beta_min   = min(est),
    beta_max   = max(est),
    spread_in_se = (max(est) - min(est)) / mean(se),  # écart max / se moyen
    same_sign  = n_distinct(sign(est)) == 1,
    ci_overlap = max(ci_lo) <= min(ci_hi),
    F_min      = min(F_first_stage),
    .groups = "drop"
  )
print(stability)
write.csv(stability, here("output", "tables", "iv_variants_stability.csv"), row.names = FALSE)

# Lecture :
#  - spread_in_se petit (< 1) et same_sign TRUE : estimations proches, rassurant.
#  - écart important entre A et B/C/D : une partie du signal de A vient
#    d'aquifères sous couverture, peu accessibles. Si le 2SLS "accessible"
#    (C ou D) est plus fort ou plus stable, c'est cohérent avec un mécanisme
#    d'accès à l'eau ; l'inverse serait suspect.
#  - F_min faible pour D : version trop restrictive (peu de variation).
#  - Les 4 versions sont emboîtées donc corrélées : leur accord est moins
#    informatif que leur désaccord.
#  - Fixer la version principale AVANT de regarder ces résultats (conceptuel :
#    accessibilité), puis reporter les autres en robustesse.

### ---- 6. Graphique : forme réduite et 2SLS par version --------------------

p <- res |>
  filter(stage %in% c("2. Forme réduite", "3. 2SLS")) |>
  ggplot(aes(x = variant, y = est, ymin = ci_lo, ymax = ci_hi)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(size = 0.35) +
  facet_grid(stage ~ outcome, scales = "free_y") +
  labs(x = "Version de l'instrument (A: toutes couches ... D: accessible, hors karst)",
       y = "Coefficient (IC 95 %)",
       title = "Forme réduite et 2SLS selon la définition de l'instrument géologique") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(size = 8))

ggsave(here("output", "figures", "iv_variants_coefplot.png"), p,
       width = 14, height = 6, dpi = 200)

### ---- 7. Tables de régression complètes (first + second stage) -------------

for (y in OUTCOMES) {
  tryCatch(
    etable(map(fits[[y]], "iv"), stage = 1:2, vcov = vc,
           headers = names(variantes),
           file = here("output", "tables", paste0("etable_iv_", y, ".tex")),
           replace = TRUE),
    error = function(e) message("etable ignorée pour ", y, " : ", conditionMessage(e))
  )
}

saveRDS(res, here("output", "tables", "iv_variants_results.rds"))


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Diagnostic: Décomposition A = B (accessible) + (A - B) (profond) ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1. Création des deux composantes (non chevauchantes) x S_dt
dat <- dat |>
  mutate(
    geo_B       = .data[[geo_cols[["B"]]]],
    geo_profond = .data[[geo_cols[["A"]]]] - .data[[geo_cols[["B"]]]],
    z_B_raw     = geo_B * .data[[S_VAR]],
    z_prof_raw  = geo_profond * .data[[S_VAR]]
  )

# Standardisation optionnelle (cohérente avec votre paramètre STANDARDISE)
if (STANDARDISE) {
  dat <- dat |>
    mutate(
      z_B_dec    = z_B_raw / sd(z_B_raw, na.rm = TRUE),
      z_prof_dec = z_prof_raw / sd(z_prof_raw, na.rm = TRUE)
    )
} else {
  dat <- dat |>
    mutate(
      z_B_dec    = z_B_raw,
      z_prof_dec = z_prof_raw
    )
}

# Construction des blocs de formule à partir de vos paramètres
ctrl_str  <- paste(CONTROLS, collapse = " + ")
slope_str <- paste0(YEAR, "[", paste(SLOPES, collapse = ", "), "]")
fe_str    <- paste(ID, paste0(REGION, "^", YEAR), slope_str, sep = " + ")

# ~~~~ Test 1a : Forme réduite avec B et (A - B) ensemble ~~~~~~~~~~~~~~~~
f_rf_dec <- as.formula(sprintf(
  "log_agri ~ z_B_dec + z_prof_dec + %s | %s",
  ctrl_str, fe_str
))
mod_rf_dec <- feols(f_rf_dec, data = dat, cluster = ~DEP)

# ~~~~ Test 1b : 2SLS suridentifié (instruments = B et A - B) ~~~~~~~~~~~~
f_2sls_dec <- as.formula(sprintf(
  "log_agri ~ %s | %s | %s ~ z_B_dec + z_prof_dec",
  ctrl_str, fe_str, ENDOG
))
mod_2sls_dec <- feols(f_2sls_dec, data = dat, cluster = ~DEP)

# ~~~~ Test 2 : Premier étage de la composante profonde seule ~~~~~~~~~~~~
f_fs_prof <- as.formula(sprintf(
  "%s ~ z_prof_dec + %s | %s",
  ENDOG, ctrl_str, fe_str
))
mod_fs_prof <- feols(f_fs_prof, data = dat, cluster = ~DEP)

# Forme réduite de la composante profonde seule (pour comparaison directe)
f_rf_prof <- as.formula(sprintf(
  "log_agri ~ z_prof_dec + %s | %s",
  ctrl_str, fe_str
))
mod_rf_prof <- feols(f_rf_prof, data = dat, cluster = ~DEP)

# ~~~~ Affichage des résultats ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Tableau 1 : Premiers étages (Profond seul vs B + Profond)
etable(
  mod_fs_prof,
  mod_2sls_dec, stage = 1,
  cluster = ~DEP,
  headers = c("FS : Profond seul", "FS : B + Profond"),
  keep = "z_",
  fitstat = ~ n + f + ivf
)

# Tableau 2 : Formes réduites et 2SLS suridentifié (avec test de Sargan)
etable(
  mod_rf_prof,
  mod_rf_dec,
  mod_2sls_dec,
  cluster = ~DEP,
  headers = c("RF : Profond seul", "RF : B + Profond", "2SLS : B + Profond"),
  keep = c("z_", ENDOG),
  fitstat = ~ n + ivf + sargan + sargan.p
)

