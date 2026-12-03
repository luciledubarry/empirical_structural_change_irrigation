# //////////////////////////////////////////////////////////////////////
# Instrument alternatif: marge intensive de l'irrigation ---------------
# //////////////////////////////////////////////////////////////////////

# à tester après 2006 (quand la base est complète)
# Instrument = nombre de points d'irrigation dans le département ou dans un proche périmètre proche (hors commune i)

here::i_am("R/alternative_instruments/instrument_post2006.R")
library(readr); library(fixest); library(dplyr); library(tidyr)
library(sf); library(Matrix); library(purrr); library(here)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ---- 0. Paramètres -----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Y0 <- 2006
Y1 <- 2022
Y_PLACEBO <- c(1999, 2006)    # variation d'emploi antérieure à l'instrument

R_NEAR <- 20e3          # voisines proches (contrôle), en mètres
RINGS  <- list(         # donuts [rayon interne, rayon externe], en mètres
  "20-50"  = c(20e3, 50e3),    # votre version initiale
  "50-80"  = c(50e3, 80e3),    # hors portée supposée des spillovers
  "50-100" = c(50e3, 100e3)
)

TREAT          <- "d_pts_w"   # variation de points, winsorisée
WINSOR         <- 0.01
USE_WEIGHTS    <- TRUE        # pondération par l'emploi initial
DROP_ENTRY_DEP <- TRUE        # exclure les départements 0 point en Y0 et > 0 en Y1
DO_CONLEY      <- TRUE        # Conley sur les outcomes principaux

SECT <- c(emp = "log_employment", agri = "log_agriculture",
          ind = "log_industry",   serv = "log_services")
OUTCOMES_MAIN <- paste0("dhs_", names(SECT))   # croissance symétrique (principal)
OUTCOMES_ROB  <- paste0("ihs_", names(SECT))   # différence d'IHS (robustesse)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ---- 1. Données --------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

panel_loc <- readRDS(here("data", "processed", "panel_loc_constant_tier.rds")) |>
  mutate(zone_stable = as.character(zone_stable))

sf_obj <- st_read(here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE) |>
  mutate(zone_stable = as.character(zone_stable))

static <- panel_loc |>
  distinct(zone_stable, .keep_all = TRUE) |>
  transmute(zone_stable, DEP, region,
            dist_20k = dist_nearest_over_20k_1968,
            agri_68  = agriculture_share_1968,
            sec_68   = secondary_share_1968,
            tert_68  = tertiaire_share_1968)

calc_dhs <- function(a, b) {
  if_else(is.na(a) | is.na(b), NA_real_,
          if_else(a + b == 0, 0, 2 * (b - a) / (b + a)))
}

winsor <- function(x, p) {
  q <- quantile(x, c(p, 1 - p), na.rm = TRUE)
  pmin(pmax(x, q[1]), q[2])
}

# Différence longue entre deux années (outcomes, points, météo)
make_ld <- function(y0, y1) {
  wide <- panel_loc |>
    mutate(annee_num = as.numeric(as.character(annee))) |>
    filter(annee_num %in% c(y0, y1)) |>
    mutate(per = if_else(annee_num == y0, "t0", "t1")) |>
    select(zone_stable, per, nb_points_IRR, all_of(unname(SECT)),
           precip_cumul_season, swi_mean_season) |>
    pivot_wider(names_from = per, values_from = !c(zone_stable, per),
                names_sep = "__") |>
    drop_na(all_of(paste0(SECT[["emp"]], c("__t0", "__t1"))))
  
  out <- wide |> select(zone_stable)
  for (s in names(SECT)) {
    a <- wide[[paste0(SECT[[s]], "__t0")]]
    b <- wide[[paste0(SECT[[s]], "__t1")]]
    out[[paste0("dhs_", s)]] <- calc_dhs(sinh(a), sinh(b))
    out[[paste0("ihs_", s)]] <- b - a
    if (s == "emp") out$w0 <- sinh(a)          # emploi initial (poids)
  }
  out$pts0     <- wide$nb_points_IRR__t0
  out$pts1     <- wide$nb_points_IRR__t1
  out$d_pts    <- out$pts1 - out$pts0
  out$d_precip <- wide$precip_cumul_season__t1 - wide$precip_cumul_season__t0
  out$d_swi    <- wide$swi_mean_season__t1     - wide$swi_mean_season__t0
  
  inner_join(out, static, by = "zone_stable")
}

ld <- make_ld(Y0, Y1)

# Départements "entrants" : 0 point en Y0 mais des points en Y1 (artefact de couverture)
dep_tab <- ld |>
  group_by(DEP) |>
  summarise(tot0 = sum(pts0, na.rm = TRUE), tot1 = sum(pts1, na.rm = TRUE), .groups = "drop")
dep_entry <- dep_tab |> filter(tot0 == 0, tot1 > 0)
cat("Départements 'entrants' (0 point en", Y0, "puis > 0) :", nrow(dep_entry), "\n")
if (DROP_ENTRY_DEP) ld <- ld |> filter(!DEP %in% dep_entry$DEP)

ld[[TREAT]] <- winsor(ld$d_pts, WINSOR)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ---- 2. Géographie : points, matrices de voisinage ---------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

pts <- sf_obj |>
  select(zone_stable) |>
  distinct(zone_stable, .keep_all = TRUE) |>
  st_transform(2154) |>
  st_point_on_surface()

ld  <- ld |> semi_join(st_drop_geometry(pts), by = "zone_stable")
pts <- pts[match(ld$zone_stable, pts$zone_stable), ]
stopifnot(identical(ld$zone_stable, pts$zone_stable))

xy <- st_coordinates(st_transform(pts, 4326))
ld$lon <- xy[, 1]
ld$lat <- xy[, 2]

n   <- nrow(ld)
I_n <- Diagonal(n)

# Matrice binaire "j à moins de r mètres de i" (i inclus)
nbmat <- function(pts, r) {
  nb <- st_is_within_distance(pts, dist = r)
  sparseMatrix(i = rep(seq_along(nb), lengths(nb)), j = unlist(nb), x = 1,
               dims = c(length(nb), length(nb)))
}

# Moyenne de x sur la couronne ]r_in, r_out] (NA ignorés, i exclu)
ring_mean <- function(W_out, W_in, x) {
  ok  <- as.numeric(!is.na(x))
  x0  <- ifelse(is.na(x), 0, x)
  num <- as.numeric(W_out %*% x0) - as.numeric(W_in %*% x0)
  den <- as.numeric(W_out %*% ok) - as.numeric(W_in %*% ok)
  ifelse(den > 0.5, num / den, NA_real_)
}

# Voisines proches (<= R_NEAR, i exclu) : contrôle
W_near    <- nbmat(pts, R_NEAR)
ld$E_near <- ring_mean(W_near, I_n, ld[[TREAT]])

# Donuts : instrument (moyenne de la variation de points) + météo moyenne du donut
for (nm in names(RINGS)) {
  k <- gsub("-", "_", nm)
  r <- RINGS[[nm]]
  W_out <- nbmat(pts, r[2])
  W_in  <- if (r[1] == R_NEAR) W_near else nbmat(pts, r[1])
  ld[[paste0("z_",   k)]] <- ring_mean(W_out, W_in, ld[[TREAT]])
  ld[[paste0("pre_", k)]] <- ring_mean(W_out, W_in, ld$d_precip)
  ld[[paste0("swi_", k)]] <- ring_mean(W_out, W_in, ld$d_swi)
  ld[[paste0("n_",   k)]] <- Matrix::rowSums(W_out) - Matrix::rowSums(W_in)
  rm(W_out, W_in); invisible(gc())
}

# Comparaison "sans spillovers" : moyenne départementale hors commune i (LOO)
ld <- ld |>
  group_by(DEP) |>
  mutate(
    .s = sum(.data[[TREAT]], na.rm = TRUE),
    .k = sum(!is.na(.data[[TREAT]])),
    z_dep = if_else(!is.na(.data[[TREAT]]) & .k > 1,
                    (.s - .data[[TREAT]]) / (.k - 1), NA_real_)
  ) |>
  ungroup() |>
  select(-.s, -.k)

cat("\n--- Contrôle de couverture des donuts ---\n")
for (nm in names(RINGS)) {
  k <- gsub("-", "_", nm)
  cat(sprintf("%-7s : voisines min = %d | médiane = %d | communes sans voisine = %d\n",
              nm, min(ld[[paste0("n_", k)]]), as.integer(median(ld[[paste0("n_", k)]])),
              sum(ld[[paste0("n_", k)]] == 0)))
}
cat("Communes :", nrow(ld), "| Départements :", n_distinct(ld$DEP), "\n")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ---- 3. Estimation : une fonction, une table ---------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

base_ctrl <- c("d_precip", "d_swi", "dist_20k", "agri_68", "sec_68", "tert_68")

specs <- list()
specs[["dep_LOO"]] <- list(z = "z_dep", ctrl = base_ctrl, fes = "region", cut = NA_real_)
for (nm in names(RINGS)) {
  k   <- gsub("-", "_", nm)
  cut <- 2 * RINGS[[nm]][2] / 1000            # km : 2 x rayon externe
  ctr <- c(base_ctrl, paste0(c("pre_", "swi_"), k))
  specs[[paste0("ring_", k)]]          <- list(z = paste0("z_", k), ctrl = ctr,
                                               fes = c("region", "DEP"), cut = cut)
  specs[[paste0("ring_", k, "_near")]] <- list(z = paste0("z_", k), ctrl = c(ctr, "E_near"),
                                               fes = c("region", "DEP"), cut = cut)
}
# Note : dep_LOO n'est pas estimé avec effets fixes DEP (premier étage mécanique).

run_iv <- function(y, z, ctrl, fe, cut_km) {
  f <- as.formula(sprintf("%s ~ %s | %s | %s ~ %s",
                          y, paste(ctrl, collapse = " + "), fe, TREAT, z))
  m <- feols(f, data = ld, cluster = ~DEP,
             weights = if (USE_WEIGHTS) ~w0 else NULL)
  
  tn  <- paste0("fit_", TREAT)
  ct  <- coeftable(m)
  fs  <- m$iv_first_stage[[TREAT]]
  Fst <- unname(wald(fs, keep = paste0("^", z, "$"), print = FALSE)$stat)  # F cluster-robuste (1 instrument)
  
  se_c <- NA_real_
  if (DO_CONLEY && !is.na(cut_km) && y %in% OUTCOMES_MAIN) {
    se_c <- tryCatch(unname(coeftable(m, vcov = conley(cut_km))[tn, "Std. Error"]),
                     error = function(e) NA_real_)
  }
  tibble(outcome = y,
         est = unname(ct[tn, "Estimate"]), se_dep = unname(ct[tn, "Std. Error"]),
         p_dep = unname(ct[tn, 4]), se_conley = se_c,
         F_fs = Fst, n = nobs(m))
}

outcomes <- c(OUTCOMES_MAIN, OUTCOMES_ROB)

res <- map_dfr(names(specs), function(sn) {
  sp <- specs[[sn]]
  map_dfr(sp$fes, function(fe) {
    message("-> ", sn, " | FE ", fe)
    map_dfr(outcomes, ~ run_iv(.x, sp$z, sp$ctrl, fe, sp$cut)) |>
      mutate(spec = sn, fe = fe)
  })
})

dir.create(here("output", "tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(res, here("output", "tables", "iv_intensive_margin_results.csv"), row.names = FALSE)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ---- 4. Tables ---------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

stars <- function(p) case_when(p < 0.01 ~ "***", p < 0.05 ~ "**", p < 0.1 ~ "*", TRUE ~ "")

cat("\n--- PREMIER ÉTAGE : F cluster-robuste (département) ---\n")
print(res |> filter(outcome == "dhs_emp") |> select(spec, fe, F_fs, n), n = Inf)

cat("\n--- 2SLS (DHS) : estimation (SE département) [SE Conley] ---\n")
tab <- res |>
  filter(outcome %in% OUTCOMES_MAIN) |>
  mutate(cell = sprintf("%.3f (%.3f)%s%s", est, se_dep, stars(p_dep),
                        if_else(is.na(se_conley), "", sprintf(" [%.3f]", se_conley)))) |>
  select(spec, fe, outcome, cell) |>
  pivot_wider(names_from = outcome, values_from = cell)
print(tab, n = Inf, width = Inf)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ---- 5. Placebo : l'instrument "prédit-il" l'emploi AVANT ? ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Forme réduite : variation d'emploi Y_PLACEBO ~ z (instrument Y0 -> Y1).
# Un coefficient significatif signale des tendances locales préexistantes.

ld_pl <- make_ld(Y_PLACEBO[1], Y_PLACEBO[2]) |>
  select(-any_of(c("DEP", "region"))) |>
  inner_join(ld |> select(zone_stable, DEP, region, starts_with("z_")),
             by = "zone_stable")

zvars <- grep("^z_", names(ld), value = TRUE)
zvars <- setdiff(zvars, c("z_dep"))
zvars <- c("z_dep", zvars)

placebo <- map_dfr(zvars, function(z) {
  map_dfr(c("region", "DEP"), function(fe) {
    if (z == "z_dep" && fe == "DEP") return(NULL)
    map_dfr(OUTCOMES_MAIN, function(y) {
      f <- as.formula(sprintf("%s ~ %s + %s | %s", y, z, paste(base_ctrl, collapse = " + "), fe))
      m <- feols(f, data = ld_pl, cluster = ~DEP,
                 weights = if (USE_WEIGHTS) ~w0 else NULL)
      ct <- coeftable(m)
      tibble(z = z, fe = fe, outcome = y,
             est = unname(ct[z, "Estimate"]), se = unname(ct[z, "Std. Error"]),
             p = unname(ct[z, 4]))
    })
  })
})

cat("\n--- PLACEBO : forme réduite sur la variation d'emploi", Y_PLACEBO[1], "->", Y_PLACEBO[2], "---\n")
print(placebo |>
        mutate(cell = sprintf("%.3f (%.3f)%s", est, se, stars(p))) |>
        select(z, fe, outcome, cell) |>
        pivot_wider(names_from = outcome, values_from = cell),
      n = Inf, width = Inf)

write.csv(placebo, here("output", "tables", "iv_intensive_margin_placebo.csv"), row.names = FALSE)

# ~~~~ Lecture ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  - Stabilité de l'estimation quand le rayon interne passe de 20 à 50 km et
#    quand E_near est ajouté : argument de validité (dérive = contamination).
#  - F_fs < 10 : instrument faible ; les SE 2SLS ne sont pas fiables.
#  - Placebo significatif : tendances préexistantes corrélées à l'instrument.
#  - Les effets fixes DEP retirent la variation entre départements : si le
#    premier étage s'effondre, le F venait de cette variation.
#  - Le 2SLS mesure l'effet d'un point supplémentaire (winsorisé) chez les
#    communes dont les points suivent ceux des voisines (LATE).



###########################################################

# /////////////////////////////////////////////////////////////
# Baseline: without spatial heterogeneity ---------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 1. Préparer les données post-2006 -------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Panel post-2006 (4 vagues : 2006, 2011, 2016/2017, 2022)
# Autre méthode : différence longue 2006 -> 2022 (cumule les 6 016 nouveaux points)

# Add a period index (from 1-9) to fix irregular year gaps
panel_post06 <- panel_loc |>
  mutate(
    annee_num = as.numeric(as.character(annee))) |>
  
  # Sélectionner l'année 2006
  filter(annee_num >= 2006) |>
  group_by(DEP, annee_num) |>
  
  mutate(
    # Nombre total de points dans le département (leave-one-out : hors commune i)
    z_dep_sum     = sum(nb_points_IRR, na.rm = TRUE) - nb_points_IRR,
    # Variante normalisée par le nombre de communes du département (moyenne LOO)
    z_dep_mean     = z_dep_sum / (n() - 1)
  ) |>
  ungroup()


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 2.  Estimation IV post-2006 -------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# nb_points_IRR instrumenté par la somme dép. LOO

iv_panel <- feols(
  c(log_employment, log_agriculture, log_industry, log_services) ~
    precip_cumul_season + swi_mean_season |
    zone_stable + region^annee +
    annee[dist_nearest_over_20k_1968, agriculture_share_1968, secondary_share_1968, tertiaire_share_1968] |
    nb_points_IRR ~ z_dep_sum,
  data    = panel_post06,
  cluster = ~DEP
)

cat("\n--- PANEL POST-2006 : Première étape ---\n")
etable(
  summary(iv_panel[[1]], stage = 1),
  keep_raw    = "z_dep_",
  fitstat = ~ n + r2 + wr2
)

cat("\n--- PANEL POST-2006 : Seconde étape 2SLS ---\n")
etable(iv_panel, stage = 2, keep_raw = "fit_nb_points_IRR", fitstat = ~ n + r2 + ivwald)


# /////////////////////////////////////////////////////////////
# With spatial heterogeneity ----------------------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## 0. Parameters ---------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

sf_obj   <- st_read(here::here("data", "working", "zonal_map_constant_tier.gpkg"), quiet = TRUE)

r_inner_m   <- 20000         # rayon interne exclu (20 km) : coupe les spillovers locaux
r_outer_m   <- 50000         # rayon externe du Donut (50 km)

calc_dhs <- function(y0, y1) {
  if_else(
    is.na(y0) | is.na(y1),
    NA_real_,
    if_else(y0 + y1 == 0, 0, 2 * (y1 - y0) / (y1 + y0))
  )
}

# ======================================================================
# 1. Construction de la base en Différence Longue (2006 -> 2022)
#    (Toutes les variables log_* étant en IHS, les niveaux exacts = sinh())
# ======================================================================
df_ld <- panel_base |>
  filter(annee_num %in% c(2006, 2022)) |>
  arrange(zone_stable, annee_num) |>
  mutate(
    emp_niv  = sinh(log_employment),
    agri_niv = sinh(log_agriculture),
    ind_niv  = sinh(log_industry),
    serv_niv = sinh(log_services),
    sh_agri  = if_else(emp_niv > 0, agri_niv / emp_niv, NA_real_)
  ) |>
  summarise(
    n_obs       = n(),
    DEP         = first(DEP),
    region      = first(region),
    # --- Traitement (marge intensive) ---
    pts_2006    = first(nb_points_IRR),
    d_pts       = last(nb_points_IRR) - first(nb_points_IRR),
    # --- Outcomes IHS (différences d'arcsinh) ---
    d_emp_ihs   = last(log_employment)  - first(log_employment),
    d_agri_ihs  = last(log_agriculture) - first(log_agriculture),
    d_ind_ihs   = last(log_industry)    - first(log_industry),
    d_serv_ihs  = last(log_services)    - first(log_services),
    # --- Outcomes DHS (taux de croissance symétrique, invariant à l'échelle) ---
    dhs_emp     = calc_dhs(first(emp_niv),  last(emp_niv)),
    dhs_agri    = calc_dhs(first(agri_niv), last(agri_niv)),
    dhs_ind     = calc_dhs(first(ind_niv),  last(ind_niv)),
    dhs_serv    = calc_dhs(first(serv_niv), last(serv_niv)),
    # --- Outcomes complémentaires Agriculture ---
    d_agri_niv  = last(agri_niv) - first(agri_niv),
    d_sh_agri   = last(sh_agri)  - first(sh_agri),
    # --- Contrôles météo et structure initiale 1968 ---
    d_precip    = last(precip_cumul_season) - first(precip_cumul_season),
    d_swi       = last(swi_mean_season)     - first(swi_mean_season),
    dist_20k    = first(dist_nearest_over_20k_1968),
    agri_68     = first(agriculture_share_1968),
    sec_68      = first(secondary_share_1968),
    tert_68     = first(tertiaire_share_1968),
    .by = zone_stable
  ) |>
  filter(n_obs == 2)

# ======================================================================
# 2. Construction rapide du Donut IV spatial [20, 50] km via matrices creuses
# ======================================================================
pts_sf <- sf_obj |>
  select(zone_stable) |>
  distinct(zone_stable, .keep_all = TRUE) |>
  st_transform(2154) |>            # Lambert-93 (distances exactes en mètres)
  st_point_on_surface()            # garanti à l'intérieur du polygone

# Aligner strictement df_ld et pts_sf sur les mêmes communes et le même ordre
df_ld_sp <- df_ld |>
  semi_join(st_drop_geometry(pts_sf), by = "zone_stable")

pts_sf <- pts_sf |>
  slice(match(df_ld_sp$zone_stable, zone_stable))

stopifnot(identical(df_ld_sp$zone_stable, pts_sf$zone_stable))

# Extraire lon/lat (WGS84) pour pouvoir tester des SE de Conley en bonus
coords_wgs <- st_coordinates(st_transform(pts_sf, 4326))
df_ld_sp$lon <- coords_wgs[, 1]
df_ld_sp$lat <- coords_wgs[, 2]

# Listes de voisinage (index spatial R-tree -> rapide et léger en RAM)
nb_inner <- st_is_within_distance(pts_sf, dist = r_inner_m)
nb_outer <- st_is_within_distance(pts_sf, dist = r_outer_m)

n_comm <- nrow(df_ld_sp)

W_inner <- sparseMatrix(
  i    = rep(seq_len(n_comm), lengths(nb_inner)),
  j    = unlist(nb_inner),
  x    = 1,
  dims = c(n_comm, n_comm)
)

W_outer <- sparseMatrix(
  i    = rep(seq_len(n_comm), lengths(nb_outer)),
  j    = unlist(nb_outer),
  x    = 1,
  dims = c(n_comm, n_comm)
)

# Matrice d'adjacence stricte de la couronne ]20 km, 50 km] (exclut i et <= 20 km)
W_donut <- drop0(W_outer - W_inner)
stopifnot(all(W_donut@x == 1))

# Calcul des instruments Donut (gestion propre des éventuels NA sur d_pts)
valid_pts     <- !is.na(df_ld_sp$d_pts)
v_dpts        <- ifelse(valid_pts, df_ld_sp$d_pts, 0)
n_donut_valid <- as.numeric(W_donut %*% as.numeric(valid_pts))

df_ld_sp <- df_ld_sp |>
  mutate(
    n_donut      = n_donut_valid,
    # Somme des nouveaux points d'irrigation dans la couronne [20, 50] km
    z_donut_sum  = as.numeric(W_donut %*% v_dpts),
    # Moyenne par commune dans la couronne [20, 50] km (évite le biais de taille)
    z_donut_mean = if_else(n_donut > 0, z_donut_sum / n_donut, NA_real_)
  )

cat("\n--- Contrôle de couverture du Donut [20, 50] km ---\n")
cat("Communes alignées       :", nrow(df_ld_sp), "\n")
cat("Voisins dans le Donut   : min =", min(df_ld_sp$n_donut),
    "| médiane =", median(df_ld_sp$n_donut),
    "| max =", max(df_ld_sp$n_donut), "\n")
cat("Communes avec 0 voisin  :", sum(df_ld_sp$n_donut == 0), "\n")

# ======================================================================
# 3. Première étape : comparaison Moyenne vs Somme et FE region vs FE DEP
# ======================================================================
fs_reg_mean <- feols(
  d_pts ~ z_donut_mean + d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region,
  data = df_ld_sp, cluster = ~DEP
)
fs_dep_mean <- feols(
  d_pts ~ z_donut_mean + d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | DEP,
  data = df_ld_sp, cluster = ~DEP
)
fs_reg_sum <- feols(
  d_pts ~ z_donut_sum + d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region,
  data = df_ld_sp, cluster = ~DEP
)
fs_dep_sum <- feols(
  d_pts ~ z_donut_sum + d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | DEP,
  data = df_ld_sp, cluster = ~DEP
)

cat("\n--- PREMIÈRE ÉTAPE : Donut IV [20, 50] km ---\n")
etable(
  fs_reg_mean, fs_dep_mean, fs_reg_sum, fs_dep_sum,
  headers  = c("Mean | FE region", "Mean | FE DEP", "Sum | FE region", "Sum | FE DEP"),
  keep_raw = "z_donut",
  fitstat  = ~ n + r2 + wr2
)

cat(sprintf(
  "F-stat clusterisé DEP -> Mean(reg): %.2f | Mean(DEP): %.2f | Sum(reg): %.2f | Sum(DEP): %.2f\n",
  wald(fs_reg_mean, "z_donut_mean")$stat,
  wald(fs_dep_mean, "z_donut_mean")$stat,
  wald(fs_reg_sum,  "z_donut_sum")$stat,
  wald(fs_dep_sum,  "z_donut_sum")$stat
))

# ======================================================================
# 4. Seconde étape 2SLS : Agriculture (DHS, IHS, Emplois bruts, Part agri)
#    Instrument principal : z_donut_mean (moyenne dans la couronne 20-50 km)
# ======================================================================
iv_agri_reg <- feols(
  c(dhs_agri, d_agri_ihs, d_agri_niv, d_sh_agri) ~
    d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_donut_mean,
  data    = df_ld_sp,
  cluster = ~DEP
)

iv_agri_dep <- feols(
  c(dhs_agri, d_agri_ihs, d_agri_niv, d_sh_agri) ~
    d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | DEP |
    d_pts ~ z_donut_mean,
  data    = df_ld_sp,
  cluster = ~DEP
)

cat("\n--- 2SLS AGRICULTURE : Donut [20-50 km] | FE region ---\n")
etable(
  iv_agri_reg, stage = 2,
  headers  = c("DHS [-2,2]", "IHS", "Emplois bruts", "Part agri"),
  keep_raw = "fit_d_pts",
  fitstat  = ~ n + r2 + ivwald
)

cat("\n--- 2SLS AGRICULTURE : Donut [20-50 km] | FE DEP ---\n")
etable(
  iv_agri_dep, stage = 2,
  headers  = c("DHS [-2,2]", "IHS", "Emplois bruts", "Part agri"),
  keep_raw = "fit_d_pts",
  fitstat  = ~ n + r2 + ivwald
)

# ======================================================================
# 5. Seconde étape 2SLS : Les 4 secteurs (DHS puis IHS)
# ======================================================================
iv_4sec_dhs_reg <- feols(
  c(dhs_emp, dhs_agri, dhs_ind, dhs_serv) ~
    d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_donut_mean,
  data    = df_ld_sp,
  cluster = ~DEP
)

iv_4sec_dhs_dep <- feols(
  c(dhs_emp, dhs_agri, dhs_ind, dhs_serv) ~
    d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | DEP |
    d_pts ~ z_donut_mean,
  data    = df_ld_sp,
  cluster = ~DEP
)

iv_4sec_ihs_reg <- feols(
  c(d_emp_ihs, d_agri_ihs, d_ind_ihs, d_serv_ihs) ~
    d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_donut_mean,
  data    = df_ld_sp,
  cluster = ~DEP
)

iv_4sec_ihs_dep <- feols(
  c(d_emp_ihs, d_agri_ihs, d_ind_ihs, d_serv_ihs) ~
    d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | DEP |
    d_pts ~ z_donut_mean,
  data    = df_ld_sp,
  cluster = ~DEP
)

cat("\n--- 2SLS 4 SECTEURS (DHS) : FE region ---\n")
etable(iv_4sec_dhs_reg, stage = 2, keep_raw = "fit_d_pts", fitstat = ~ n + r2 + ivwald)

cat("\n--- 2SLS 4 SECTEURS (DHS) : FE DEP ---\n")
etable(iv_4sec_dhs_dep, stage = 2, keep_raw = "fit_d_pts", fitstat = ~ n + r2 + ivwald)

cat("\n--- 2SLS 4 SECTEURS (IHS) : FE region ---\n")
etable(iv_4sec_ihs_reg, stage = 2, keep_raw = "fit_d_pts", fitstat = ~ n + r2 + ivwald)

cat("\n--- 2SLS 4 SECTEURS (IHS) : FE DEP ---\n")
etable(iv_4sec_ihs_dep, stage = 2, keep_raw = "fit_d_pts", fitstat = ~ n + r2 + ivwald)

# ======================================================================
# 6. Bonus inférence spatiale : Erreurs-types de Conley (seuil 50 km)
#    (Important car les couronnes [20, 50] km se chevauchent entre communes)
# ======================================================================
cat("\n--- ROBUSTESSE CONLEY (50 km) sur Agriculture (DHS & IHS) ---\n")
etable(
  summary(iv_agri_reg[[1]], vcov = conley(50)),
  summary(iv_agri_reg[[2]], vcov = conley(50)),
  summary(iv_agri_dep[[1]], vcov = conley(50)),
  summary(iv_agri_dep[[2]], vcov = conley(50)),
  headers  = c("DHS | FE reg", "IHS | FE reg", "DHS | FE DEP", "IHS | FE DEP"),
  keep_raw = "fit_d_pts",
  fitstat  = ~ n + r2 + ivwald
)

# ======================================================================
# 7. Test Placebo (Forme réduite) : Donut IV 2006-2022 -> Emploi 1999-2006
#    (Utilise la météo propre à la période placebo 1999-2006)
# ======================================================================
df_placebo <- panel_base |>
  filter(annee_num %in% c(1999, 2006)) |>
  arrange(zone_stable, annee_num) |>
  mutate(
    emp_niv  = sinh(log_employment),
    agri_niv = sinh(log_agriculture),
    ind_niv  = sinh(log_industry),
    serv_niv = sinh(log_services),
    sh_agri  = if_else(emp_niv > 0, agri_niv / emp_niv, NA_real_)
  ) |>
  summarise(
    n_obs           = n(),
    dhs_emp_9906    = calc_dhs(first(emp_niv),  last(emp_niv)),
    dhs_agri_9906   = calc_dhs(first(agri_niv), last(agri_niv)),
    dhs_ind_9906    = calc_dhs(first(ind_niv),  last(ind_niv)),
    dhs_serv_9906   = calc_dhs(first(serv_niv), last(serv_niv)),
    d_agri_ihs_9906 = last(log_agriculture) - first(log_agriculture),
    d_agri_niv_9906 = last(agri_niv)        - first(agri_niv),
    d_sh_agri_9906  = last(sh_agri)         - first(sh_agri),
    d_precip_9906   = last(precip_cumul_season) - first(precip_cumul_season),
    d_swi_9906      = last(swi_mean_season)     - first(swi_mean_season),
    .by = zone_stable
  ) |>
  filter(n_obs == 2) |>
  inner_join(
    select(df_ld_sp, zone_stable, DEP, region, z_donut_mean, z_donut_sum,
           dist_20k, agri_68, sec_68, tert_68, lon, lat),
    by = "zone_stable"
  )

placebo_reg <- feols(
  c(dhs_emp_9906, dhs_agri_9906, dhs_ind_9906, dhs_serv_9906,
    d_agri_ihs_9906, d_agri_niv_9906, d_sh_agri_9906) ~
    z_donut_mean + d_precip_9906 + d_swi_9906 + dist_20k + agri_68 + sec_68 + tert_68 | region,
  data    = df_placebo,
  cluster = ~DEP
)

placebo_dep <- feols(
  c(dhs_emp_9906, dhs_agri_9906, dhs_ind_9906, dhs_serv_9906,
    d_agri_ihs_9906, d_agri_niv_9906, d_sh_agri_9906) ~
    z_donut_mean + d_precip_9906 + d_swi_9906 + dist_20k + agri_68 + sec_68 + tert_68 | DEP,
  data    = df_placebo,
  cluster = ~DEP
)

cat("\n--- PLACEBO 1999-2006 (Forme réduite Donut IV) | FE region ---\n")
etable(placebo_reg, keep_raw = "z_donut_mean")

cat("\n--- PLACEBO 1999-2006 (Forme réduite Donut IV) | FE DEP ---\n")
etable(placebo_dep, keep_raw = "z_donut_mean")


###################################################

# 1. Identifier les départements qui font passer p >= 0.05 dans le LODO
lodo_agri |>
  filter(pval >= 0.05) |>
  arrange(desc(pval)) |>
  print()

# 2. Reconstruire les vrais niveaux avec sinh() (inverse exact de asinh / IHS)
#    (Si tu as déjà les colonnes brutes dans panel_base, tu peux les utiliser directement)
df_check <- panel_base |>
  filter(annee_num %in% c(2006, 2022)) |>
  arrange(zone_stable, annee_num) |>
  mutate(
    emp_niv  = sinh(log_employment),
    agri_niv = sinh(log_agriculture),
    sh_agri  = if_else(emp_niv > 0, agri_niv / emp_niv, NA_real_)
  ) |>
  summarise(
    n_obs      = n(),
    agri_2006  = first(agri_niv),
    agri_2022  = last(agri_niv),
    d_agri_niv = agri_2022 - agri_2006,
    d_sh_agri  = last(sh_agri) - first(sh_agri),
    # Taux de croissance symétrique DHS (invariant à l'échelle, borné dans [-2, +2])
    dhs_agri   = if_else(
      agri_2006 + agri_2022 == 0,
      0,
      2 * (agri_2022 - agri_2006) / (agri_2022 + agri_2006)
    ),
    exit_agri  = as.numeric(agri_2006 > 0 & agri_2022 == 0),
    .by = zone_stable
  ) |>
  filter(n_obs == 2) |>
  inner_join(df_ld, by = "zone_stable")

# 3. Mesures insensibles à l'échelle de l'IHS
iv_niv_brut <- feols(
  d_agri_niv ~ d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_d_sum,
  data = df_check, cluster = ~DEP
)

iv_sh_agri <- feols(
  d_sh_agri ~ d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_d_sum,
  data = df_check, cluster = ~DEP
)

iv_dhs <- feols(
  dhs_agri ~ d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_d_sum,
  data = df_check, cluster = ~DEP
)

iv_exit <- feols(
  exit_agri ~ d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_d_sum,
  data = filter(df_check, agri_2006 > 0), cluster = ~DEP
)

# 4. Vérification du seuil réel en IHS : < 10 vs >= 10 emplois (vrais effectifs)
iv_ihs_lt10 <- feols(
  d_agri ~ d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_d_sum,
  data = filter(df_check, agri_2006 < 10), cluster = ~DEP
)

iv_ihs_ge10 <- feols(
  d_agri ~ d_precip + d_swi + dist_20k + agri_68 + sec_68 + tert_68 | region |
    d_pts ~ z_d_sum,
  data = filter(df_check, agri_2006 >= 10), cluster = ~DEP
)

etable(
  iv_niv_brut, iv_sh_agri, iv_dhs, iv_exit, iv_ihs_lt10, iv_ihs_ge10,
  headers  = c("Emplois bruts", "Part agri", "DHS [-2,2]", "Sortie (Y22=0)", "IHS | <10", "IHS | >=10"),
  keep_raw = "fit_d_pts",
  fitstat  = ~ n + r2 + ivwald
)

###################################################


