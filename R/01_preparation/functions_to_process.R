# =============================================================
# FUNCTIONS TO PROCESS RAW DATA
# =============================================================

# =============================================================
# 1. Required functions for pipeline_insee
# =============================================================

# ---- Cleaning columns' names -------------------------------------------------

.clean_col_name <- function(x, year_name, meta_patterns = NULL) {
  if (x == "COM") return(x)
  
  if (!is.null(meta_patterns)) {
    is_meta <- any(sapply(meta_patterns, \(p) grepl(p, x, fixed = TRUE)))
    if (is_meta) {
      return(janitor::make_clean_names(x))
    }
  }
  
  x |>
    janitor::make_clean_names() |>
    stringr::str_remove("^x(?=[0-9]{2})") |>
    stringr::str_remove(paste0("_rp", year_name)) |>
    stringr::str_remove("_$")
}

# ---- Import INSEE databases with cleaning ------------------------------------

import_and_clean_insee <- function(file_name, years, skip_lines, meta_patterns = NULL, data_dir = DATA_DIR) {
  output_list <- list()
  
  for (yr in years) {
    
    # Import databases while removing specific lines
    output_list[[as.character(yr)]] <- read_excel(
      paste0(data_dir, file_name),
      sheet = paste0("COM_", yr), 
      skip = skip_lines
    ) |> 
      (\(df) df[-1, ])() |>  
      janitor::clean_names() |> # Initial cleaning
      
      # Creating city code
      mutate(COM = paste0(departement_en_geographie_courante,
                          commune_en_geographie_courante)) |> 
      
      # Remove specific cities
      #remove_areas(insee_column = "COM") |>
      
      # Apply full cleaning of columns' names
      (\(df) {
        names(df) <- sapply(names(df), \(col) .clean_col_name(col, yr, meta_patterns))
        return(df)
      })()
  }
  
  return(output_list)
}

# ---- Sum arrondissements of Paris together ----------------

aggregate_paris_in_list <- function(data_list, cols_meta) {
  map(data_list, function(df) {
    
    # Select arrondissements of Paris (75101 à 75120)
    paris_rows <- df |> filter(grepl("^751[0-2][0-9]$", COM))
    
    if (nrow(paris_rows) > 0) {
      
      # Sum all the columns except cols_meta
      cols_to_sum <- setdiff(names(df), cols_meta)
      paris_sum <- paris_rows |>
        summarise(across(all_of(cols_to_sum), \(x) sum(x, na.rm = TRUE))) |>
        mutate(
          COM = "75056", 
          libelle_de_commune = "Paris",
          region_en_geographie_courante = first(paris_rows$region_en_geographie_courante),
          departement_en_geographie_courante = "75",
          commune_en_geographie_courante = "75056",
          indicateur_de_stabilite_de_la_commune = first(paris_rows$indicateur_de_stabilite_de_la_commune),
          departement_en_geographie_2024 = "75"
        )
      
      # Remove arrondissements
      df |>
        filter(!grepl("^751[0-2][0-9]$", COM)) |>
        bind_rows(paris_sum)
    } else {
      df
    }
  })
}

# ---- Sum INSEE data by stable geographic zones ------------

# Function to create a list of dataframes: Merge by stable geographic zones
merge_stable_zones <- function(df_list, corresp_longue, cols_exclure) {
  
  # Split per year
  corresp_by_year <- split(corresp_longue, corresp_longue$annee)
  
  results <- map(names(df_list), function(yr) {
    
    df_joined <- df_list[[yr]] |>
      mutate(annee = as.integer(yr)) |>
      left_join(corresp_by_year[[yr]], by = c("annee", "COM" = "code_annee")) |> # Adding stable zones
      filter(!is.na(zone_stable))
    
    cols_a_exclure <- unique(c(cols_exclure, grep("_impute$", names(df_joined), value = TRUE), "annee", "zone_stable"))
    
    # Sum
    df_joined |>
      group_by(annee, zone_stable) |>
      summarise(
        across(
          where(is.numeric) & !any_of(intersect(cols_a_exclure, names(df_joined))),
          \(x) sum(x, na.rm = TRUE)
        ),
        .groups = "drop"
      )
    
  })
  
  # Compile all years together
  return(bind_rows(results))
}

# =============================================================
# 2. Required functions for pipeline_irri
# =============================================================

# ---- Clean exploitation date variables ---------------------------------------

clean_exploitation_dates <- function(
    df, 
    col_debut = "Date de début d'exploitation d'un ouvrage de prélèvement", 
    col_fin   = "Date de fin d'exploitation d'un ouvrage de prélèvement",
    annee_max = 2020) {
  
  df |> 
    mutate(
      # Convert into date
      !!sym(col_debut) := as.Date(as.character(!!sym(col_debut)), "%d/%m/%Y"),
      !!sym(col_fin)   := as.Date(as.character(!!sym(col_fin)), "%d/%m/%Y"),
      
      # Create exploitation dates
      annee_construction = as.integer(year(!!sym(col_debut))),
      annee_fin_exploit  = as.integer(year(!!sym(col_fin))),
      annee_fin_exploit  = replace_na(annee_fin_exploit, 9999L)
    ) |> 
    
    # Remove empty dates and those after the maximum year
    filter(!is.na(annee_construction), annee_construction <= annee_max)
}

# ---- Compile irrigation points per year --------------------------------------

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
        annee                      = as.integer(annee),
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

# ---- Merge years together ----------------------------------------------------

join_df_water_data <- function(df_list, results_water, code_commune) {
  df_combined <- bind_rows(df_list)
  
  missing <- setdiff(unique(results_water[[code_commune]]),
                     unique(df_combined[[code_commune]]))
  if (length(missing) > 0)
    warning("Codes eau absents des données agricoles : ",
            paste(missing, collapse = ", "))
  
  water_num_cols <- setdiff(select(results_water, where(is.numeric)) |> colnames(), "annee")
  
  df_combined |>
    left_join(results_water, by = c(code_commune, "annee"), relationship = "many-to-one") |>
    mutate(across(all_of(water_num_cols), ~ replace_na(.x, 0)))
}

# ---- Building stable geographic zones ----------------------------------------

# Clean dates
parse_rvec <- function(x) {
  if (is.list(x)) {
    v <- unlist(x)
  } 
  else {
    v <- x |> 
      na.omit() |>
      str_remove_all('c\\(|\\)|"') |>
      str_split(",\\s*") |> 
      unlist() |> 
      str_trim()
  }
  
  v <- as.character(v)
  v <- v[!is.na(v) & v != ""]
  
  return(v)
}

.min_na <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_real_ else as.numeric(min(x)) }

aggregate_water_to_zones <- function(com_treated, correspondance_longue, annees) {
  
  t0 <- Sys.time()
  .elapsed <- function() round(as.numeric(Sys.time() - t0, units = "secs"), 1)
  
  # ---- 1. Préparation des clés --------------------------------
  message("▶ [1/5] Préparation des clés...")
  cols_nb <- names(com_treated) |> str_subset("^nb_points_")
  
  dt <- as.data.table(com_treated)
  dt[, code_insee_2020 := str_pad(as.character(code_insee_2020), 5, pad = "0")] # Keep the 0 in the INSEE codes
  
  dc <- as.data.table(correspondance_longue)
  dc[, code_annee := str_pad(as.character(code_annee), 5, pad = "0")]
  setkeyv(dc, c("code_annee", "annee"))
  setkeyv(dt, c("code_insee_2020", "annee"))
  message("  ✓ (", .elapsed(), " sec)")
  
  # ---- 2. Jointure commune × année ----------------------------
  message("▶ [2/5] Jointure commune × année (", nrow(dt), " lignes)...")
  annote <- dc[dt, on = c("code_annee" = "code_insee_2020", "annee" = "annee"),
               nomatch = NA]
  annote[is.na(zone_stable), zone_stable := code_annee]
  setnames(annote, "code_annee", "code_insee_2020")
  setkeyv(annote, c("zone_stable", "annee"))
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
  ), by = .(zone_id = zone_stable, annee), .SDcols = cols_nb]
  
  num_agg[is.infinite(premiere_annee_IRR),          premiere_annee_IRR         := NA_real_]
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
  ), by = .(zone_id = zone_stable, annee)]
  
  stable <- num_agg[txt_agg, on = c("zone_id", "annee")]
  setkeyv(stable, c("zone_id", "annee"))
  message("  ✓ (", .elapsed(), " sec)")
  
  # ---- 5. Grille complète zones × années ---------------------
  message("▶ [5/5] Complétion grille zones × années (", length(annees), " années)...")
  toutes_les_zones <- union(unique(dc$zone_stable), unique(annote$zone_stable))
  grille <- as.data.table(expand_grid(zone_id = toutes_les_zones, annee = annees))
  setkeyv(grille, c("zone_id", "annee"))
  
  result <- stable[grille, on = c("zone_id", "annee")]
  result[, (cols_nb)    := lapply(.SD, \(x) fifelse(is.na(x), 0L, x)), .SDcols = cols_nb]
  result[is.na(n_communes), n_communes := 0L]
  
  message("✅ Terminé en ", .elapsed(), " sec | ",
          nrow(result), " lignes × ", ncol(result), " colonnes")
  as_tibble(result)
}
