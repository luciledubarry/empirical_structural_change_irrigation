# =============================================================
# utils_shared.R — Fonctions partagées entre tous les scripts
# =============================================================

library(dplyr)
library(stringr)
library(data.table)
library(tidyr)
library(purrr)
library(lubridate)

# ---- Codes à exclure (DOM-TOM, Corse, Paris) ----------------

CODES_TO_EXCLUDE <- c(
  "971", "972", "973", "974", "976",  # DOM-TOM
  "2A", "2B", "20",                   # Corse
  "75056", "13055", "69123","31555", "06088"                          # Grandes villes : Paris, Marseille, Lyon, Toulouse, Nice
)

# ---- Mapping département → région ---------------------------

DEPARTEMENTS_REGIONS <- tibble(
  dep = c(
    "01","03","07","15","26","38","42","43","63","69","73","74",
    "75","77","78","91","92","93","94","95",
    "21","25","39","58","70","71","89","90",
    "22","29","35","56",
    "18","28","36","37","41","45",
    "08","10","51","52","54","55","57","67","68","88",
    "02","59","60","62","80",
    "14","27","50","61","76",
    "16","17","19","23","24","33","40","47","64","79","86","87",
    "09","11","12","30","31","32","34","46","48","65","66","81","82",
    "44","49","53","72","85",
    "04","05","06","13","83","84"
  ),
  region = c(
    rep("Auvergne-Rhône-Alpes", 12),
    rep("Île-de-France", 8),
    rep("Bourgogne-Franche-Comté", 8),
    rep("Bretagne", 4),
    rep("Centre-Val de Loire", 6),
    rep("Grand Est", 10),
    rep("Hauts-de-France", 5),
    rep("Normandie", 5),
    rep("Nouvelle-Aquitaine", 12),
    rep("Occitanie", 13),
    rep("Pays de la Loire", 5),
    rep("Provence-Alpes-Côte d'Azur", 6)
  )
) |>
  mutate(region_num = as.integer(factor(region, levels = unique(region))))

# ---- Filtrage codes INSEE -----------------------------------

remove_insee_codes <- function(df,
                               codes = CODES_TO_EXCLUDE,
                               insee_column = c("COM", "zone_id", "CODE_GEO", "Code INSEE")) {
  col <- intersect(insee_column, colnames(df))[1]
  if (is.na(col)) stop("Aucune colonne INSEE trouvée")

  result <- df |>
    mutate(!!sym(col) := str_trim(as.character(!!sym(col)))) |>
    filter(!sapply(!!sym(col), \(x) any(startsWith(x, codes))))

  message("Supprimé : ", nrow(df) - nrow(result), " | Restant : ", nrow(result))
  result
}

# ---- Cluster département + région ---------------------------

add_cluster <- function(df, code_col = NULL) {
  if (is.null(code_col)) {
    code_col <- intersect(c("zone_stable", "zone_id", "COM", "code_insee_2020"),
                          names(df))[1]
    if (is.na(code_col)) stop("Colonne géographique introuvable")
  }
  df |>
    mutate(
      !!sym(code_col) := as.character(!!sym(code_col)),
      cluster_dep = as.integer(substr(!!sym(code_col), 1, 2))
    )
}

add_region <- function(df) {
  df |>
    mutate(dep_key = sprintf("%02d", cluster_dep)) |>
    left_join(
      DEPARTEMENTS_REGIONS |> filter(!dep %in% c("2A", "2B")) |>
        select(dep, region, region_num),
      by = c("dep_key" = "dep")
    ) |>
    select(-cluster_dep)
}

add_nb_ref <- function(df, annee_col = "annee") {
  annees <- sort(unique(df[[annee_col]]))
  mapping <- setNames(seq_along(annees), annees)
  df |> mutate(NB_REF = mapping[as.character(.data[[annee_col]])])
}

# ---- Données prélèvements -----------------------------------

process_exploitation_dates <- function(
    df,
    col_debut = "Date de début d'exploitation d'un ouvrage de prélèvement",
    col_fin   = "Date de fin d'exploitation d'un ouvrage de prélèvement") {

  df[[col_debut]] <- as.Date(as.character(df[[col_debut]]), "%d/%m/%Y")
  df[[col_fin]]   <- as.Date(as.character(df[[col_fin]]),   "%d/%m/%Y")

  if (all(is.na(df[[col_debut]]))) stop("Toutes les dates de début sont invalides !")

  df$annee_construction <- as.integer(year(df[[col_debut]]))
  df$annee_fin_exploit  <- as.integer(year(df[[col_fin]]))
  df$annee_fin_exploit[is.na(df$annee_fin_exploit)] <- 9999

  df[!is.na(df$annee_construction) & df$annee_construction <= 2020, ]
}

aggregate_water_data <- function(df, years) {
  dt <- as.data.table(df)

  setnames(dt,
    old = c("Code INSEE", "Code usage BNPE", "Type d'eau",
            "Code Sandre de l'ouvrage"),
    new = c("code_insee_2020", "code_usage_BNPE", "type_eau",
            "code_sandre_ouvrage"),
    skip_absent = TRUE
  )

  dt[, code_insee_2020   := as.character(code_insee_2020)]
  dt[, annee_construction := as.integer(annee_construction)]
  dt[, annee_fin_exploit  := as.integer(annee_fin_exploit)]
  setkeyv(dt, "code_insee_2020")

  usages <- na.omit(unique(dt$code_usage_BNPE))
  eaux   <- na.omit(unique(dt$type_eau))
  all_nb_cols <- c(paste0("nb_points_", usages),
                   paste0("nb_points_", eaux, "_total"),
                   paste0("nb_points_IRR_", eaux))

  result_list <- vector("list", length(years))

  for (i in seq_along(years)) {
    annee    <- years[i]
    dt_a     <- dt[annee_construction <= annee & annee_fin_exploit >= annee]

    res <- dt_a[, {
      irr <- .SD[code_usage_BNPE == "IRR"]
      list(
        ANNREF                     = annee,
        nb_points_total            = uniqueN(code_sandre_ouvrage),
        premiere_date_construction = {d <- min(annee_construction, na.rm=TRUE); if(is.finite(d)) d else NA_integer_},
        liste_dates_construction   = list(sort(unique(na.omit(annee_construction)))),
        premiere_annee_IRR         = if (nrow(irr)>0) min(irr$annee_construction,na.rm=TRUE) else NA_integer_,
        liste_annees_IRR           = list(if(nrow(irr)>0) sort(unique(na.omit(irr$annee_construction))) else integer()),
        types_eau_IRR              = list(if(nrow(irr)>0) sort(unique(na.omit(irr$type_eau)))         else character()),
        type_eau_majoritaire_IRR   = if (nrow(irr)>0) names(which.max(table(irr$type_eau))) else NA_character_
      )
    }, by = code_insee_2020]

    for (u in usages) {
      cn <- paste0("nb_points_", u)
      ct <- dt_a[code_usage_BNPE == u, .(count = uniqueN(code_sandre_ouvrage)), by = code_insee_2020]
      res[ct, (cn) := i.count, on = "code_insee_2020"]
    }
    for (e in eaux) {
      ct <- dt_a[, .(
        count_total = if(any(type_eau==e)) uniqueN(code_sandre_ouvrage[type_eau==e]) else 0L,
        count_irr   = if(any(type_eau==e & code_usage_BNPE=="IRR")) uniqueN(code_sandre_ouvrage[type_eau==e & code_usage_BNPE=="IRR"]) else 0L
      ), by = code_insee_2020]
      res[ct, c(paste0("nb_points_",e,"_total"), paste0("nb_points_IRR_",e)) :=
            .(i.count_total, i.count_irr), on = "code_insee_2020"]
    }

    res[, (all_nb_cols) := lapply(.SD, \(x) fifelse(is.na(x), 0L, x)),
        .SDcols = all_nb_cols]
    result_list[[i]] <- res
    message("Année ", annee, " (", i, "/", length(years), ") OK")
  }

  as_tibble(rbindlist(result_list, fill = TRUE))
}

join_df_water_data <- function(df_list, results_water, code_commune) {
  df_combined <- bind_rows(df_list)

  missing <- setdiff(unique(results_water[[code_commune]]),
                     unique(df_combined[[code_commune]]))
  if (length(missing) > 0)
    warning("Codes eau absents des données agricoles : ",
            paste(missing, collapse = ", "))

  water_num_cols <- setdiff(select(results_water, where(is.numeric)) |> colnames(), "ANNREF")

  df_combined |>
    left_join(results_water, by = c(code_commune, "ANNREF"), relationship = "many-to-one") |>
    mutate(across(all_of(water_num_cols), ~ replace_na(.x, 0)))
}

# ---- Agrégation prélèvements vers zones stables -------------

parse_rvec <- function(x) {
  x |> na.omit() |>
    str_remove_all('c\\(|\\)|"') |>
    str_split(",\\s*") |> unlist() |> str_trim() |>
    (\(v) v[v != ""])()
}
.min_na <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_real_ else as.numeric(min(x)) }

aggregate_water_to_zones <- function(com_treated, correspondance_longue, annees) {
  
  t0 <- Sys.time()
  .elapsed <- function() round(as.numeric(Sys.time() - t0, units = "secs"), 1)
  
  # ---- 1. Préparation des clés --------------------------------
  message("▶ [1/5] Préparation des clés...")
  cols_nb <- names(com_treated) |> str_subset("^nb_points_")
  
  dt <- as.data.table(com_treated)
  dt[, code_insee_2020 := str_pad(as.character(code_insee_2020), 5, pad = "0")]
  
  dc <- as.data.table(correspondance_longue)
  dc[, code_annee := str_pad(as.character(code_annee), 5, pad = "0")]
  setkeyv(dc, c("code_annee", "annee"))
  setkeyv(dt, c("code_insee_2020", "ANNREF"))
  message("  ✓ (", .elapsed(), " sec)")
  
  # ---- 2. Jointure commune × année ----------------------------
  message("▶ [2/5] Jointure commune × année (", nrow(dt), " lignes)...")
  annote <- dc[dt, on = c("code_annee" = "code_insee_2020", "annee" = "ANNREF"),
               nomatch = NA]
  annote[is.na(zone_stable), zone_stable := code_annee]
  setnames(annote, c("code_annee", "annee"), c("code_insee_2020", "ANNREF"))
  setkeyv(annote, c("zone_stable", "ANNREF"))
  message("  ✓ (", .elapsed(), " sec)")
  
  # ---- 3. Agrégation numérique (data.table, rapide) -----------
  message("▶ [3/5] Agrégation numérique (", length(cols_nb), " colonnes nb_points)...")
  num_agg <- annote[, c(
    lapply(.SD, sum, na.rm = TRUE),
    list(
      premiere_annee_IRR         = as.numeric(.min_na(premiere_annee_IRR)),
      premiere_date_construction = as.numeric(.min_na(premiere_date_construction)),
      n_communes                 = .N
    )
  ), by = .(zone_id = zone_stable, ANNREF), .SDcols = cols_nb]
  
  num_agg[is.infinite(premiere_annee_IRR),         premiere_annee_IRR         := NA_real_]
  num_agg[is.infinite(premiere_date_construction),  premiere_date_construction := NA_real_]
  message("  ✓ (", .elapsed(), " sec)")
  
  # ---- 4. Agrégation texte (colonnes liste, traitement séparé)
  message("▶ [4/5] Agrégation colonnes texte...")
  txt_agg <- annote[, .(
    types_eau_IRR = {
      v <- parse_rvec(types_eau_IRR)
      if (!length(v)) NA_character_ else paste(sort(unique(v)), collapse = ";")
    },
    liste_dates_construction = {
      v <- parse_rvec(liste_dates_construction)
      if (!length(v)) NA_character_ else paste(sort(unique(v)), collapse = ";")
    },
    liste_annees_IRR = {
      v <- parse_rvec(liste_annees_IRR)
      if (!length(v)) NA_character_ else paste(sort(unique(v)), collapse = ";")
    },
    type_eau_majoritaire_IRR = {
      v <- na.omit(type_eau_majoritaire_IRR)
      if (!length(v)) NA_character_ else names(sort(table(v), decreasing = TRUE))[1]
    }
  ), by = .(zone_id = zone_stable, ANNREF)]
  
  stable <- num_agg[txt_agg, on = c("zone_id", "ANNREF")]
  setkeyv(stable, c("zone_id", "ANNREF"))
  message("  ✓ (", .elapsed(), " sec)")
  
  # ---- 5. Grille complète zones × années ---------------------
  message("▶ [5/5] Complétion grille zones × années (", length(annees), " années)...")
  toutes_les_zones <- union(unique(dc$zone_stable), unique(annote$zone_stable))
  grille <- as.data.table(expand_grid(zone_id = toutes_les_zones, ANNREF = annees))
  setkeyv(grille, c("zone_id", "ANNREF"))
  
  result <- stable[grille, on = c("zone_id", "ANNREF")]
  result[, (cols_nb)    := lapply(.SD, \(x) fifelse(is.na(x), 0L, x)), .SDcols = cols_nb]
  result[is.na(n_communes), n_communes := 0L]
  
  message("✅ Terminé en ", .elapsed(), " sec | ",
          nrow(result), " lignes × ", ncol(result), " colonnes")
  as_tibble(result)
}


