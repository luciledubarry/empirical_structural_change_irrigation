# =============================================================
# functions_cleaning.R — Fonctions de nettoyage Agreste
# =============================================================

library(readr); library(dplyr); library(stringr); library(tidyr)
library(purrr); library(data.table); library(stringi); library(igraph)

source("utils_shared.R")

# ---- Chargeur générique multi-années -----------------------

load_years <- function(years, prefix, data_dir,
                       ext = ".txt", delim = ";",
                       col_types_list = list(COM = col_character(),
                                             DEP = col_character())) {
  setNames(lapply(years, \(yr)
    read_delim(paste0(data_dir, prefix, yr, ext),
               delim = delim,
               locale = locale(encoding = "UTF-8"),
               show_col_types = FALSE,
               col_types = do.call(cols, col_types_list))
  ), as.character(years))
}

# ---- Pivot commune / agrégation ----------------------------
process_classic <- function(df, dim2_name, dim3_name, level = "commune") {
  
  # 1) Filtrer par niveau géographique
  if (level == "commune") {
    # Garder seulement les lignes SANS points dans COM
    df <- df %>% 
      filter(!grepl("\\.", COM)) %>%
      filter(COM != "............") %>%
      mutate(COM = str_pad(COM, width = 5, side = "left", pad = "0"))
    
    id_col <- "COM"
    
  } else if (level == "agg") {
    # Garder seulement les lignes AVEC points dans COM
    df <- df %>% 
      filter(grepl("\\.", COM)) %>%
      # Créer une colonne d'identifiant selon le niveau d'agrégation
      mutate(
        id_agg = case_when(
          # Niveau national : points partout
          grepl("\\.", FRDOM) & grepl("\\.", REGION) & grepl("\\.", DEP) & grepl("\\.", COM) ~ "NATIONAL",
          # Niveau métropolitain : points dans REGION, DEP, COM (FRDOM = France métropolitaine)
          !grepl("\\.", FRDOM) & FRDOM == "METRO" & grepl("\\.", REGION) & grepl("\\.", DEP) & grepl("\\.", COM) ~ "METROPOLITAIN",
          # Niveau région
          !grepl("\\.", REGION) & REGION != "" & grepl("\\.", DEP) & grepl("\\.", COM) ~ REGION,
          # Niveau département
          !grepl("\\.", DEP) & DEP != "" & grepl("\\.", COM) ~ str_pad(DEP, width = 2, side = "left", pad = "0"),
          TRUE ~ COM
        )
        
      )
    
    id_col <- "id_agg"
  }
  
  # 2) Info table
  # 2) Info table
  df_info <- df %>%
    select(any_of(c(id_col, "NOM", "ANNREF", "FRANCE", "FRDOM", "REGION", "DEP", "COM"))) %>%
    distinct(.data[[id_col]], .keep_all = TRUE) %>%
    mutate(
      DEP = str_pad(DEP, width = 2, side = "left", pad = "0")
    ) %>%
    rename(geo_id = all_of(id_col))  # ← Renommer en geo_id
  
  # 3) Colonnes pivotables réellement présentes
  pivot_cols <- intersect(
    c("VALEUR", "QUALITE", "VALEUR_EXTRAPOLEE", "IMPUTATION"),
    colnames(df)
  )
  
  if (length(pivot_cols) == 0) {
    stop("Aucune colonne pivotable (VALEUR / QUALITE / VALEUR_EXTRAPOLEE / IMPUTATION).")
  }
  
  # 4) Pivot longer sécurisé
  df_long <- df %>%
    pivot_longer(
      cols = all_of(pivot_cols),
      names_to = "Type",
      values_to = "Valeur",
      values_transform = list(Valeur = as.character)
    )
  
  # 5) Pivot wider générique
  df_wide <- df_long %>%
    pivot_wider(
      id_cols = .data[[id_col]],
      names_from = c(.data[[dim2_name]], .data[[dim3_name]], Type),
      values_from = Valeur,
      values_fn = list(Valeur = ~ .x[1])
    ) %>%
    rename(geo_id = all_of(id_col))  # ← Renommer en geo_id
  
  # 6) Renommage propre des colonnes
  old <- colnames(df_wide)
  
  new <- c(
    old[1],  # ← Garder le premier nom tel quel (COM)
    map_chr(old[-1], ~ {
      p <- str_split(.x, "_", simplify = TRUE)
      sprintf("%s - %s [%s]", p[1], p[2], p[3])
    })
  )
  
  colnames(df_wide) <- new
  
  # 7) Join final
  df_info %>% left_join(df_wide, by = "geo_id")
}
############## Pivot by year ############## 
process_by_years <- function(df_list, years, dim2, dim3, special_fun = NULL) {
  
  out_commune <- list()
  out_agg <- list()
  
  # Traitement standard pour communes ET agrégations
  for (yr in years) {
    out_commune[[as.character(yr)]] <- process_classic(
      df_list[[as.character(yr)]],
      dim2_name = dim2,
      dim3_name = dim3,
      level = "commune"
    )
    
    out_agg[[as.character(yr)]] <- process_classic(
      df_list[[as.character(yr)]],
      dim2_name = dim2,
      dim3_name = dim3,
      level = "agg"
    )
  }
  
  # Ajout éventuel du traitement spécial (ex: 2020)
  if (!is.null(special_fun)) {
    res_special <- special_fun(df_list)
    out_commune <- c(out_commune, res_special$commune)
    out_agg <- c(out_agg, res_special$agg)
  }
  
  return(list(commune = out_commune, agg = out_agg))
}



special_2020 <- function(df_list) {
  
  df20 <- df_list[["2020"]]
  
  # Fonction interne pour traiter commune ou agg
  process_2020_level <- function(df, level) {
    
    # 1) Filtrer par niveau géographique basé sur GEOGRAPHIE
    if (level == "commune") {
      df <- df %>% 
        filter(GEOGRAPHIE == "COM") %>%
        mutate(
          COM = str_pad(CODE_GEO, width = 5, side = "left", pad = "0"),
          DEP = str_sub(CODE_GEO, start = 1, end = 2)  # Extraire les 2 premiers chiffres
        )
      
    } else if (level == "agg") {
      df <- df %>% 
        filter(GEOGRAPHIE == "DEP") %>%
        mutate(
          DEP = str_pad(CODE_GEO, width = 2, side = "left", pad = "0"),
          id_agg = DEP  # Pour les agrégations au niveau département
        )
    }
    
    # 2) Table info
    if (level == "commune") {
      df_info_20 <- df %>%
        select(any_of(c("NOM", "ANNREF", "COM", "DEP"))) %>%
        distinct(COM, .keep_all = TRUE)
      
      id_col <- "COM"
      
    } else {
      df_info_20 <- df %>%
        select(any_of(c("NOM", "ANNREF", "DEP"))) %>%
        distinct(DEP, .keep_all = TRUE)
      
      id_col <- "DEP"
    }
    
    # 3) Colonne à garder (VALEUR_EXTRAPOLEE uniquement)
    cols_to_pivot <- "VALEUR_EXTRAPOLEE"
    
    if (!cols_to_pivot %in% colnames(df)) {
      stop("La colonne VALEUR_EXTRAPOLEE n'a pas été trouvée.")
    }
    
    # 4) Pivot longer
    df_long <- df %>%
      pivot_longer(
        cols = all_of(cols_to_pivot),
        names_to = "Type",
        values_to = "Valeur",
        values_transform = list(Valeur = as.character)
      )
    
    # 5) Pivot wider
    df_wide_20 <- df_long %>%
      pivot_wider(
        id_cols = all_of(id_col),
        names_from = c(
          N122_MOD,
          N110d_MOD,
          RA2020_001_DIM3_MOD
        ),
        values_from = Valeur,
        values_fn = list(Valeur = ~ .x[1])
      )
    
    # 6) Renommage propre des colonnes (comme dans process_classic)
    if (ncol(df_wide_20) > 1) {
      old <- colnames(df_wide_20)
      new <- c(
        old[1],  # ← Garder le premier nom (id_col)
        map_chr(old[-1], ~ {
          p <- str_split(.x, "_", simplify = TRUE)
          sprintf("%s - %s [%s]", p[1], p[2], p[3])
        })
      )
      colnames(df_wide_20) <- new
    }
    
    # 7) Return - joindre info et données larges
    df_info_20 %>% left_join(df_wide_20, by = id_col)
  }
  
  # Appliquer pour commune et agg
  return(list(
    commune = list("2020" = process_2020_level(df20, "commune")),
    agg = list("2020" = process_2020_level(df20, "agg"))
  ))
}

# ---- Secret statistique ------------------------------------
# =============================================================
# ventilation.R — Fonctions ventilation + application
# =============================================================
# ---- Constantes colonnes -----------------------------------

.SIZE_COLS <- c(
  "Moins de 20 hectares (ha) y compris sans SAU - Exploitations [VALEUR]",
  "De 20 à moins de 50 ha - Exploitations [VALEUR]",
  "De 50 à moins de 100 ha - Exploitations [VALEUR]",
  "De 100 à moins de 200 ha - Exploitations [VALEUR]",
  "200 ha ou plus - Exploitations [VALEUR]"
)

.OTEX_COLS <- c(
  "Grandes cultures (Otex 15, 16) - Exploitations [VALEUR]",
  "Maraîchage et horticulture (Otex 21, 22) - Exploitations [VALEUR]",
  "Ovins, caprins et autres herbivores (Otex 48) - Exploitations [VALEUR]",
  "Polyculture, polyélevage, autres (Otex 61, 73, 83, 84, 90) - Exploitations [VALEUR]",
  "Bovins viande (Otex 46) - Exploitations [VALEUR]",
  "Elevages hors sol  (Otex 51, 52, 53, 74) - Exploitations [VALEUR]",
  "Bovins lait (Otex 45) - Exploitations [VALEUR]",
  "Bovins mixte (Otex 47) - Exploitations [VALEUR]",
  "Cultures fruitières et autres cultures permanentes (Otex 36, 37, 38) - Exploitations [VALEUR]",
  "Viticulture (Otex 35) - Exploitations [VALEUR]"
)

# ---- Helpers -----------------------------------------------

.to_num <- function(x) {
  suppressWarnings(as.numeric(gsub(",", ".", gsub(" ", "", as.character(x)))))
}

string_to_numeric <- .to_num

# ---- Étape 1 : Secret statistique --------------------------
# QUALITE == NA  → VALEUR = 0 (exploitation inexistante, confirmé)
# QUALITE == OUI → VALEUR = 0 (exploitation inexistante, masquée)
# QUALITE == NON → VALEUR = NA, sera imputée à l'étape 3

# Replace NA with 0 in VALUE columns when corresponding QUALITY is NA
remplacer_na_par_zero <- function(df) {
  # Identifier toutes les colonnes [VALEUR]
  colonnes_valeur <- grep("\\[VALEUR\\]$", names(df), value = TRUE)
  
  # Pour chaque colonne [VALEUR], vérifier la colonne [QUALITE] correspondante
  for (col_valeur in colonnes_valeur) {
    col_qualite <- sub("\\[VALEUR\\]$", "[QUALITE]", col_valeur)
    
    # Si la colonne [QUALITE] existe
    if (col_qualite %in% names(df)) {
      # Remplacer NA par 0 dans [VALEUR] quand [QUALITE] est NA
      df[[col_valeur]][is.na(df[[col_qualite]])] <- 0
    }
  }
  
  return(df)
}

# ---- Étape 2 : Remplir l'ensemble depuis le département ----
remplir_ensemble_na <- function(df_area_com, df_area_agg, col_ens) {
  
  cols_ensemble <- col_ens
  
  annees <- intersect(names(df_area_com), names(df_area_agg))
  
  df_area_com[annees] <- lapply(annees, function(annee) {
    
    df_com <- df_area_com[[annee]]
    df_agg <- df_area_agg[[annee]]
    
    # Convertir en numérique
    
    df_com[[cols_ensemble]] <- as.numeric(df_com[[cols_ensemble]])
    
    # Pour chaque département unique
    for (dep_unique in unique(df_com$DEP)) {
      
      # Communes du département avec Ensemble NA
      communes_vides_idx <- which(is.na(df_com[[cols_ensemble]]) & df_com$DEP == dep_unique)
      
      if (length(communes_vides_idx) == 0) next
      
      # Obtenir les données département
      df_dep <- df_agg[df_agg$geo_id == dep_unique, ]
      if (nrow(df_dep) == 0) next
      
      # Somme des Ensemble remplis dans ce département
      communes_remplies_idx <- which(!is.na(df_com[[cols_ensemble]]) & df_com$DEP == dep_unique)
      somme_ensemble_rempli <- sum(df_com[communes_remplies_idx, cols_ensemble], na.rm = TRUE)
      
      # Total département agrégé
      total_dept_agg <- as.numeric(df_dep[1, cols_ensemble])
      
      if (is.na(total_dept_agg) || total_dept_agg == 0) next
      
      # Différence totale à répartir
      diff_total <- total_dept_agg - somme_ensemble_rempli
      
      if (diff_total <= 0) next
      
      # Répartition uniforme : diff_total / nombre_communes_vides
      diff_par_commune <- diff_total / length(communes_vides_idx)
      
      # Remplir chaque commune vide avec sa part
      for (idx in communes_vides_idx) {
        df_com[idx, cols_ensemble] <- diff_par_commune
      }
    }
    
    return(df_com)
  })
  
  return(df_area_com)
}

preparer_df_area <- function(df_list, years) {
  
  lapply(years, function(yr) {
    
    df <- df_list[[as.character(yr)]]
    
    # 1) Remplacer NA par 0 quand QUALITE est NA
    colonnes_valeur <- grep("\\[VALEUR\\]$", names(df), value = TRUE)
    
    for (col_valeur in colonnes_valeur) {
      col_qualite <- sub("\\[VALEUR\\]$", "[QUALITE]", col_valeur)
      
      if (col_qualite %in% names(df)) {
        df[[col_valeur]][is.na(df[[col_qualite]])] <- 0
      }
    }
    
    # 2) Ajouter colonne SOMME des 5 catégories d'exploitations
    cols_size <- c(
      "Moins de 20 hectares (ha) y compris sans SAU - Exploitations [VALEUR]",
      "De 20 à moins de 50 ha - Exploitations [VALEUR]",
      "De 50 à moins de 100 ha - Exploitations [VALEUR]",
      "De 100 à moins de 200 ha - Exploitations [VALEUR]",
      "200 ha ou plus - Exploitations [VALEUR]"
    )
    
    cols_size <- intersect(cols_size, names(df))
    
    if (length(cols_size) > 0) {
      # Convertir en numérique et faire la somme
      valeurs_numeriques <- sapply(df[cols_size], function(x) {
        as.numeric(gsub(",", ".", gsub(" ", "", x)))
      })
      
      df[["Ensemble - Exploitations [SOMME]"]] <- rowSums(valeurs_numeriques, na.rm = TRUE)
      
      # Mettre NA où toutes les catégories étaient NA
      toutes_na <- rowSums(is.na(valeurs_numeriques)) == length(cols_size)
      df[["Ensemble - Exploitations [SOMME]"]][toutes_na] <- NA_real_
    }
    
    # 3) Calculer diff
    valeur_ensemble <- as.numeric(gsub(",", ".", gsub(" ", "", df[["Ensemble - Exploitations [VALEUR]"]])))
    somme_categories <- df[["Ensemble - Exploitations [SOMME]"]]
    
    df$diff <- valeur_ensemble - somme_categories
    
    return(df)
  }) %>%
    setNames(as.character(years))
  
  
}

ventiler_diff_par_annee_area <- function(df_area_com, df_area_agg) {
  
  cols_valeurs <- c(
    "Moins de 20 hectares (ha) y compris sans SAU - Exploitations [VALEUR]",
    "De 20 à moins de 50 ha - Exploitations [VALEUR]",
    "De 50 à moins de 100 ha - Exploitations [VALEUR]",
    "De 100 à moins de 200 ha - Exploitations [VALEUR]",
    "200 ha ou plus - Exploitations [VALEUR]"
  )
  
  cols_qualites <- c(
    "Moins de 20 hectares (ha) y compris sans SAU - Exploitations [QUALITE]",
    "De 20 à moins de 50 ha - Exploitations [QUALITE]",
    "De 50 à moins de 100 ha - Exploitations [QUALITE]",
    "De 100 à moins de 200 ha - Exploitations [QUALITE]",
    "200 ha ou plus - Exploitations [QUALITE]"
  )
  
  cols_impute <- sub("\\[VALEUR\\]", "[IMPUTE]", cols_valeurs)
  
  annees <- intersect(names(df_area_com), names(df_area_agg))
  
  df_area_com[annees] <- lapply(annees, function(annee) {
    
    df_com <- df_area_com[[annee]]
    df_agg <- df_area_agg[[annee]]
    
    # --- conversion VALEUR en numérique ---
    df_com[, cols_valeurs] <- lapply(df_com[, cols_valeurs], as.numeric)
    
    # --- initialisation colonnes IMPUTE ---
    for (col in cols_impute) {
      df_com[[col]] <- "NON"
    }
    
    # --- cellules à imputer ---
    a_imputer <- is.na(df_com[, cols_valeurs]) &
      df_com[, cols_qualites] != ""
    
    # --- ventilation par ligne ---
    for (i in 1:nrow(df_com)) {
      diff <- df_com$diff[i]
      
      if (is.na(diff) || diff == 0) next
      
      # Identifier les catégories imputables pour cette ligne
      imputable_j <- which(a_imputer[i, ])
      
      if (length(imputable_j) == 0) next
      
      # Récupérer le département
      dep <- df_com$DEP[i]
      
      # Chercher la ligne département dans df_agg
      df_dep <- df_agg[df_agg$geo_id == dep, ]
      
      
      
      if (nrow(df_dep) == 0) next
      
      # --- coefficients départementaux ---
      valeurs_dep <- as.numeric(df_dep[1, cols_valeurs])
      total_dep <- as.numeric(df_dep[1, "Ensemble - Exploitations [VALEUR]"])
      
      if (is.na(total_dep) || total_dep == 0) next
      
      coeffs <- valeurs_dep / total_dep
      
      # Récupérer les coefficients des catégories imputables
      coeffs_locaux <- coeffs[imputable_j]
      
      # Renormaliser pour que la somme = 1
      coeffs_renorm <- coeffs_locaux / sum(coeffs_locaux)
      
      # Ventiler la différence selon les coefficients renormalisés
      ventil <- diff * coeffs_renorm
      
      # Injecter les valeurs et marquer comme imputées
      for (j in seq_along(imputable_j)) {
        col_val <- cols_valeurs[imputable_j[j]]
        col_imp <- cols_impute[imputable_j[j]]
        
        df_com[i, col_val] <- ventil[j]
        df_com[i, col_imp] <- "OUI"
      }
    }
    
    return(df_com)
  })
  
  return(df_area_com)
}

preparer_df_opex <- function(df_list, years) {
  
  lapply(years, function(yr) {
    
    df <- df_list[[as.character(yr)]]
    
    # 1) Remplacer NA par 0 quand QUALITE est NA
    colonnes_valeur <- grep("\\[VALEUR\\]$", names(df), value = TRUE)
    
    for (col_valeur in colonnes_valeur) {
      col_qualite <- sub("\\[VALEUR\\]$", "[QUALITE]", col_valeur)
      
      if (col_qualite %in% names(df)) {
        df[[col_valeur]][is.na(df[[col_qualite]])] <- 0
      }
    }
    
    # 2) Ajouter colonne SOMME des 5 catégories d'exploitations
    otex_categories <- c(
      "Grandes cultures (Otex 15, 16) - Exploitations [VALEUR]",
      "Maraîchage et horticulture (Otex 21, 22) - Exploitations [VALEUR]",
      "Ovins, caprins et autres herbivores (Otex 48) - Exploitations [VALEUR]",
      "Polyculture, polyélevage, autres (Otex 61, 73, 83, 84, 90) - Exploitations [VALEUR]",
      "Bovins viande (Otex 46) - Exploitations [VALEUR]",
      "Elevages hors sol  (Otex 51, 52, 53, 74) - Exploitations [VALEUR]",
      "Bovins lait (Otex 45) - Exploitations [VALEUR]",
      "Bovins mixte (Otex 47) - Exploitations [VALEUR]",
      "Cultures fruitières et autres cultures permanentes (Otex 36, 37, 38) - Exploitations [VALEUR]",
      "Viticulture (Otex 35) - Exploitations [VALEUR]"
    )
    
    otex_categories <- intersect(otex_categories, names(df))
    
    if (length(otex_categories) > 0) {
      # Convertir en numérique et faire la somme
      valeurs_numeriques <- sapply(df[otex_categories], function(x) {
        as.numeric(gsub(",", ".", gsub(" ", "", x)))
      })
      
      df[["Ensemble - Exploitations [SOMME]"]] <- rowSums(valeurs_numeriques, na.rm = TRUE)
      
      # Mettre NA où toutes les catégories étaient NA
      toutes_na <- rowSums(is.na(valeurs_numeriques)) == length(otex_categories)
      df[["Ensemble - Exploitations [SOMME]"]][toutes_na] <- NA_real_
    }
    
    # 3) Calculer diff
    valeur_ensemble <- as.numeric(gsub(",", ".", gsub(" ", "", df[["Ensemble - Exploitations [VALEUR]"]])))
    somme_categories <- df[["Ensemble - Exploitations [SOMME]"]]
    
    df$diff <- valeur_ensemble - somme_categories
    
    return(df)
  }) %>%
    setNames(as.character(years))
  
  
}

ventiler_diff_par_annee_opex <- function(df_com_opex, df_agg_opex, years= NULL) {
  
  cols_valeurs <- c(
    "Grandes cultures (Otex 15, 16) - Exploitations [VALEUR]",
    "Maraîchage et horticulture (Otex 21, 22) - Exploitations [VALEUR]",
    "Ovins, caprins et autres herbivores (Otex 48) - Exploitations [VALEUR]",
    "Polyculture, polyélevage, autres (Otex 61, 73, 83, 84, 90) - Exploitations [VALEUR]",
    "Bovins viande (Otex 46) - Exploitations [VALEUR]",
    "Elevages hors sol  (Otex 51, 52, 53, 74) - Exploitations [VALEUR]",
    "Bovins lait (Otex 45) - Exploitations [VALEUR]",
    "Bovins mixte (Otex 47) - Exploitations [VALEUR]",
    "Cultures fruitières et autres cultures permanentes (Otex 36, 37, 38) - Exploitations [VALEUR]",
    "Viticulture (Otex 35) - Exploitations [VALEUR]"
  )
  
  cols_qualites <- sub("\\[VALEUR\\]", "[QUALITE]", cols_valeurs)
  cols_impute <- sub("\\[VALEUR\\]", "[IMPUTE]", cols_valeurs)
  
  if (is.null(years)) {
    annees <- intersect(names(df_com_opex), names(df_agg_opex))
  } else {
    annees <- years
  }
  
  df_com_opex[annees] <- lapply(annees, function(annee) {
    
    df_com <- as.data.frame(df_com_opex[[annee]])
    df_agg <- as.data.frame(df_agg_opex[[annee]])
    
    # --- conversion VALEUR en numérique ---
    df_com[, cols_valeurs] <- lapply(df_com[, cols_valeurs], function(x) {
      as.numeric(gsub(",", ".", gsub(" ", "", as.character(x))))
    })
    
    # --- initialisation colonnes IMPUTE ---
    for (col in cols_impute) {
      df_com[[col]] <- "NON"
    }
    
    # --- cellules à imputer ---
    a_imputer <- is.na(df_com[, cols_valeurs]) &
      df_com[, cols_qualites] != ""
    
    # --- ventilation par ligne ---
    for (i in 1:nrow(df_com)) {
      diff <- df_com$diff[i]
      
      if (is.na(diff) | diff == 0) next
      
      # Identifier les catégories imputables pour cette ligne
      imputable_j <- which(a_imputer[i, ])
      
      if (length(imputable_j) == 0) next
      
      # Récupérer le département
      dep <- df_com$DEP[i]
      
      # Chercher la ligne département dans df_agg
      df_dep <- df_agg[df_agg$geo_id == dep, ]
      
      if (nrow(df_dep) == 0) next
      
      # --- coefficients départementaux ---
      valeurs_dep <- sapply(cols_valeurs[imputable_j], function(col) {
        as.numeric(gsub(",", ".", gsub(" ", "", as.character(df_dep[1, col]))))
      })
      total_dep <- as.numeric(gsub(",", ".", gsub(" ", "", as.character(df_dep[1, "Ensemble - Exploitations [VALEUR]"]))))
      
      if (is.na(total_dep) || total_dep == 0) next
      
      coeffs <- valeurs_dep / total_dep
      
      # Renormaliser pour que la somme = 1
      coeffs_renorm <- coeffs / sum(coeffs)
      
      # Ventiler la différence selon les coefficients renormalisés
      ventil <- diff * coeffs_renorm
      
      # Injecter les valeurs et marquer comme imputées
      for (j in seq_along(imputable_j)) {
        col_val <- cols_valeurs[imputable_j[j]]
        col_imp <- cols_impute[imputable_j[j]]
        
        df_com[i, col_val] <- ventil[j]
        df_com[i, col_imp] <- "OUI"
      }
    }
    
    return(df_com)
  })
  
  return(df_com_opex)
}




simplify_area_names <- function(df) {
  df <- as.data.frame(df)
  colnames(df) <- str_trim(colnames(df))
  
  cols_rm <- grep("\\[QUALITE\\]", names(df), value = TRUE)
  df <- df |> select(-all_of(cols_rm))
  
  rename_col <- function(x) {
    if (x %in% c("COM", "NOM", "ANNREF", "zone_id")) return(x)
    if (x == "Ensemble - Exploitations [SOMME]") return("all_farms_sum")
    if (x == "diff") return("diff")
    is_imp <- grepl("\\[IMPUTE\\]", x)
    size <- case_when(
      grepl("^Ensemble", x)             ~ "all",
      grepl("Moins de 20", x)           ~ "under_20ha",
      grepl("De 20 à moins de 50", x)   ~ "20_50ha",
      grepl("De 50 à moins de 100", x)  ~ "50_100ha",
      grepl("De 100 à moins de 200", x) ~ "100_200ha",
      grepl("200 ha ou plus", x)        ~ "over_200ha",
      TRUE                               ~ NA_character_
    )
    metric <- case_when(
      grepl("Exploitations", x)            ~ "farms",
      grepl("Superficie agricole", x)      ~ "area_ha",
      grepl("Unités de travail annuel", x) ~ "uta",
      TRUE                                  ~ NA_character_
    )
    if (is.na(size) || is.na(metric)) return(NA_character_)
    paste0(size, "_", metric, if (is_imp) "_impute" else "")
  }
  
  new_names <- map_chr(names(df), rename_col)
  keep      <- !is.na(new_names)
  df        <- df[, keep, drop = FALSE]
  names(df) <- new_names[keep]
  
  # Conversion robuste : gère virgules et espaces (format FR)
  num_cols <- setdiff(names(df), c("COM", "NOM", "ANNREF", "zone_id"))
  df[num_cols] <- lapply(df[num_cols], \(x)
                         suppressWarnings(as.numeric(gsub(",", ".", gsub(" ", "", as.character(x)))))
  )
  df
}

.OTEX_MAP <- list(
  "Grandes cultures \\(Otex 15"                            = "15",
  "Maraîchage et horticulture \\(Otex 21"                  = "21",
  "Ovins, caprins et autres herbivores \\(Otex 48"         = "48",
  "Polyculture, polyélevage, autres \\(Otex 61"            = "61",
  "Bovins viande \\(Otex 46"                               = "46",
  "Elevages hors sol.*\\(Otex 51"                          = "51",
  "Bovins lait \\(Otex 45"                                 = "45",
  "Bovins mixte \\(Otex 47"                                = "47",
  "Cultures fruitières et autres cultures permanentes \\(Otex 36" = "36",
  "Viticulture \\(Otex 35"                                 = "35"
)

.otex_code <- function(x) {
  for (pat in names(.OTEX_MAP)) if (grepl(pat, x)) return(.OTEX_MAP[[pat]])
  if (grepl("^Ensemble", x)) return("ensemble")
  NA_character_
}

simplify_opex_names <- function(df) {
  df <- as.data.frame(df)
  colnames(df) <- trimws(colnames(df))
  cols_rm <- grep("\\[QUALITE\\]", names(df), value = TRUE)
  if (length(cols_rm)) df <- df |> select(-all_of(cols_rm))

  rename_col <- function(x) {
    if (x %in% c("COM", "ANNREF")) return(x)
    if (x == "Ensemble - Exploitations [SOMME]") return("ensemble_exploit_sum")
    if (x == "diff") return("diff")
    is_imp <- grepl("\\[IMPUTE\\]", x)
    code   <- .otex_code(x)
    if (is.na(code)) return(NA_character_)
    metric <- case_when(
      grepl("Exploitations", x) & !grepl("Superficie|UTA|Production", x) ~ "exploit",
      grepl("Superficie agricole", x)    ~ "area",
      grepl("Unités de travail annuel", x) ~ "uta",
      grepl("Production brute standard", x) ~ "prod",
      TRUE ~ NA_character_
    )
    if (is.na(metric)) return(NA_character_)
    paste0(code, "_", metric, if (is_imp) "_impute" else "")
  }

  new_names <- map_chr(names(df), rename_col)
  idx <- which(!names(df) %in% c("COM", "ANNREF") & !is.na(new_names))
  names(df)[idx] <- new_names[idx]
  # À la fin de simplify_opex_names, avant le return implicite :
  num_cols <- setdiff(names(df), c("COM", "ANNREF", "annee"))
  df[num_cols] <- lapply(df[num_cols], \(x)
                         if (is.character(x)) suppressWarnings(as.numeric(gsub(",", ".", gsub(" ", "", x))))
                         else x
  )
  df
}

simplify_opex_2020_names <- function(df) {
  df <- as.data.frame(df)
  colnames(df) <- trimws(colnames(df))

  otex_map_2020 <- list(
    "grandes cultures"                              = "15",
    "maraichage ou horticulture"                    = "21",
    "viticulture"                                   = "35",
    "cultures fruitieres"                           = "36",
    "bovines specialisees - orientation lait"       = "45",
    "bovines specialisees - orientation elevage"    = "46",
    "ovins et-ou caprins"                           = "48",
    "porcins et-ou volailles"                       = "51",
    "polyculture et-ou polyelevage"                 = "61"
  )

  rename_col <- function(x) {
    if (x %in% c("COM", "ANNREF")) return(x)
    if (!grepl("^Ensemble des exploitations", x)) return(NA_character_)
    code <- NA_character_
    for (pat in names(otex_map_2020))
      if (grepl(pat, x, ignore.case = TRUE)) { code <- otex_map_2020[[pat]]; break }
    if (is.na(code)) {
      if (grepl("Toutes exploitations", x)) code <- "ensemble" else return(NA_character_)
    }
    metric <- case_when(
      grepl("Nombre d exploitations", x)          ~ "exploit",
      grepl("Superficie agricole utilise", x)     ~ "area",
      grepl("ETP \\(Equivalent Temps Plein", x)   ~ "etp",
      grepl("Production brute standard", x)       ~ "prod",
      TRUE ~ NA_character_
    )
    if (is.na(metric)) return(NA_character_)
    paste0(code, "_", metric)
  }

  new_names <- map_chr(names(df), rename_col)
  keep <- !is.na(new_names) | names(df) %in% c("COM", "ANNREF")
  df   <- df[, keep, drop = FALSE]
  names(df)[!is.na(new_names[keep])] <- new_names[keep][!is.na(new_names[keep])]

  num_cols <- setdiff(names(df), c("COM", "ANNREF"))
  df[num_cols] <- lapply(df[num_cols], \(x) suppressWarnings(as.numeric(x)))

  # Fusionner doublons
  dups <- unique(names(df)[duplicated(names(df))])
  for (col in dups) {
    idx <- which(names(df) == col)
    df[[idx[1]]] <- Reduce(\(a, b) ifelse(is.na(a), 0, a) + ifelse(is.na(b), 0, b),
                            lapply(idx, \(i) df[[i]]))
    df <- df[, -idx[-1], drop = FALSE]
  }
  df
}

# ---- Variables relatives -----------------------------------

create_relative_variables_area <- function(df) {
  for (col in names(df)) {
    denom <- NULL
    if (endsWith(col, "_area_ha") && col != "all_area_ha") denom <- "all_area_ha"
    else if (endsWith(col, "_farms") && col != "all_farms") denom <- "all_farms"
    else if (endsWith(col, "_uta")   && col != "all_uta")   denom <- "all_uta"
    if (!is.null(denom) && denom %in% names(df))
      df[[paste0(col, "_pct")]] <- ifelse(df[[denom]] == 0 | is.na(df[[denom]]),
                                          0, df[[col]] / df[[denom]])
  }
  df
}

create_relative_variables_opex <- function(df) {
  norm <- function(num, den) ifelse(den == 0 | is.na(den), 0, num / den)
  for (col in names(df)) {
    if (endsWith(col, "_exploit") && !col %in% c("ensemble_exploit", "ensemble_exploit_sum"))
      df[[paste0(col, "_pct")]] <- norm(df[[col]], df[["ensemble_exploit"]])
    else if (endsWith(col, "_area") && col != "ensemble_area")
      df[[paste0(col, "_pct")]] <- norm(df[[col]], df[["ensemble_area"]])
    else if (endsWith(col, "_work") && col != "ensemble_work")
      df[[paste0(col, "_per_ha")]] <- norm(df[[col]], df[["ensemble_area"]])
    else if (endsWith(col, "_prod")) {
      df[[paste0(col, "_per_uta")]]  <- norm(df[[col]], df[["ensemble_work"]])
      df[[paste0(col, "_per_area")]] <- norm(df[[col]], df[["ensemble_area"]])
    }
  }
  df
}

create_aggregated_variables_opex <- function(df) {
  cats <- list(
    livestock      = c("51","48","47","46","45"),
    livestock_crop = "61",
    crop           = "15",
    vegetable      = c("21","36"),
    wine           = "35"
  )
  for (cat in names(cats)) {
    codes <- cats[[cat]]
    for (sfx in c("_exploit_pct", "_exploit", "_area")) {
      nc   <- paste0(cat, sfx)
      cols <- paste0(codes, sfx)
      ex   <- intersect(cols, names(df))
      if (length(ex)) df[[nc]] <- rowSums(df[, ex, drop = FALSE], na.rm = TRUE)
    }
  }
  df
}

# ---- Territoires stables -----------------------------------

create_stable_territories <- function(events_df, data_list, verbose = FALSE) {
  dt_ev   <- as.data.table(events_df)
  dt_fus  <- dt_ev[MOD %in% c(31,32,33), .(COM_AV, COM_AP)]

  edges <- as.matrix(dt_fus)
  g     <- graph_from_edgelist(edges, directed = FALSE)
  comp  <- components(g, mode = "weak")
  vn    <- names(comp$membership)

  unstable <- data.table(COM = vn, group_id = as.integer(comp$membership))
  reps     <- unstable[, .(TERRITOIRE_STABLE = min(COM)), by = group_id]
  unstable <- unstable[reps, on = "group_id"][, .(COM, TERRITOIRE_STABLE)]

  all_com <- unique(unlist(lapply(data_list, \(d) d$COM)))
  stable  <- setdiff(all_com, unique(c(dt_fus$COM_AV, dt_fus$COM_AP)))
  stable_dt <- data.table(COM = stable, TERRITOIRE_STABLE = stable)

  result <- rbind(as.data.frame(stable_dt), as.data.frame(unstable))
  result[!duplicated(result$COM), ]
}

# ---- Fonctions panel équilibré (stables) -------------------

identify_column_types <- function(dt) {
  ignore <- c("COM","NOM","ANNREF","FRANCE","FRDOM","REGION","DEP","QUALITE","diff")
  nms <- names(dt)
  list(
    valeur_cols = nms[grepl("\\[VALEUR\\]|\\[Nombre d exploitations\\]|\\[Superficie agricole utilise\\]|\\[ETP \\(Equivalent Temps Plein|\\[Production brute standard \\(|\\[SOMME\\]", nms) &
                      !sapply(nms, \(n) any(sapply(ignore, \(p) grepl(p, n, fixed=TRUE))))],
    impute_cols = nms[grepl("\\[IMPUTE\\]", nms)],
    ignore_cols = nms[sapply(nms, \(n) any(sapply(ignore, \(p) grepl(p, n, fixed=TRUE))))]
  )
}

aggregate_year_by_territories <- function(dt_data, year_value, stable_mapping) {
  dt <- as.data.table(dt_data)
  dm <- as.data.table(stable_mapping)
  setkeyv(dt, "COM"); setkeyv(dm, "COM")
  joined <- dm[dt, on = "COM"]
  joined[is.na(TERRITOIRE_STABLE), TERRITOIRE_STABLE := COM]

  ci  <- identify_column_types(dt)
  res <- joined[, lapply(.SD, sum, na.rm=TRUE), by=.(COM=TERRITOIRE_STABLE), .SDcols=ci$valeur_cols]

  for (col in ci$impute_cols) {
    agg <- joined[, .(v = if(any(get(col)=="NON",na.rm=TRUE)) "NON" else "OUI"), by=.(COM=TERRITOIRE_STABLE)]
    setnames(agg, "v", col)
    res <- res[agg, on="COM"]
  }
  res[, ANNREF := year_value]
  res
}

create_panel_from_data <- function(data_list, stable_mapping, verbose = FALSE) {
  # 1. Convertir colonnes [VALEUR] en numeric
  agg_list <- lapply(names(data_list), \(yr) {
    dt <- as.data.table(data_list[[yr]])
    vcols <- grep("\\[VALEUR\\]", names(dt), value=TRUE)
    for (col in vcols)
      set(dt, j=col, value=as.numeric(gsub(",",".",gsub("\\s","",as.character(dt[[col]])))))
    aggregate_year_by_territories(dt, as.integer(yr), stable_mapping)
  })
  names(agg_list) <- names(data_list)

  # 2. Panel équilibré
  all_ter  <- unique(stable_mapping$TERRITOIRE_STABLE)
  all_yrs  <- as.integer(names(agg_list))
  panel    <- expand.grid(COM=all_ter, ANNREF=all_yrs, stringsAsFactors=FALSE) |>
    as.data.table()
  combined <- rbindlist(agg_list, fill=TRUE)
  setkeyv(combined, c("COM","ANNREF")); setkeyv(panel, c("COM","ANNREF"))
  combined[panel, on=c("COM","ANNREF")]
}

# ---- Ajout codes manquants 2020 ----------------------------

add_missing_codes <- function(df_2020, df_ref) {
  missing <- setdiff(unique(df_ref$code_insee_2020), unique(df_2020$code_insee_2020))
  if (!length(missing)) return(df_2020)
  template <- df_2020[1, ]
  template[, ] <- NA
  new_rows <- do.call(rbind, lapply(missing, \(code) {
    r <- template
    r$code_insee_2020 <- code
    r$ANNREF <- df_2020$ANNREF[1]
    num_cols <- which(sapply(df_2020, is.numeric))
    r[, num_cols] <- 0
    r
  }))
  rbind(df_2020, new_rows)[order(c(df_2020$code_insee_2020, missing)), ]
}

fill_na_by_annref <- function(df) {
  if (is_tibble(df)) df <- as.data.frame(df)
  na_rows <- is.na(df$ANNREF)
  if (!any(na_rows)) return(df)
  for (col in grep("\\[IMPUTE\\]$", names(df), value=TRUE)) df[na_rows, col] <- "NON"
  for (col in grep("\\[VALEUR\\]$", names(df), value=TRUE)) df[na_rows, col] <- 0
  df
}

fill_annref_from_other_rows <- function(df) {
  vals <- unique(df$ANNREF[!is.na(df$ANNREF)])
  if (!length(vals)) { warning("Aucune valeur ANNREF non-NA"); return(df) }
  df$ANNREF[is.na(df$ANNREF)] <- vals[1]
  df
}

# ---- Validation ventilation --------------------------------

test_ventilation <- function(df_list, years = NULL) {
  if (is.null(years)) years <- names(df_list)
  for (yr in as.character(years)) {
    df  <- df_list[[yr]]
    avl <- intersect(.SIZE_COLS, names(df))
    if (!length(avl)) { cat("Pas de colonnes taille pour", yr, "\n"); next }
    nums   <- sapply(df[avl], string_to_numeric)
    sum_c  <- rowSums(nums, na.rm=TRUE)
    tot    <- string_to_numeric(df[["Ensemble - Exploitations [VALEUR]"]])
    resid  <- tot - sum_c
    rc     <- resid[!is.na(resid)]
    pct    <- 100 * mean(abs(rc) <= 10)
    status <- if(pct>99) "✓ EXCELLENT" else if(pct>95) "✓ GOOD" else if(pct>90) "⚠ ACCEPTABLE" else "✗ REVIEW"
    cat(sprintf("Année %s | Match: %.1f%% | Max résidu: %.2f | %s\n",
                yr, pct, max(abs(rc), na.rm=TRUE), status))
  }
}

# ---- Simplification des noms de colonnes -------------------

.clean_col_name <- function(x, year_name, meta_patterns = NULL) {
  if (x %in% c("COM", "ANNREF")) return(x)
  if (!is.null(meta_patterns)) {
    is_meta <- any(sapply(meta_patterns, \(p) grepl(p, x, fixed=TRUE)))
    if (is_meta) {
      x <- str_replace_all(x, "\\r?\\n", "_") |> str_trim() |>
        str_replace_all(" ", "_") |>
        stri_trans_general("Latin-ASCII") |>
        str_replace_all("[^A-Za-z0-9_]", "") |>
        str_replace_all("_+", "_") |> str_remove("_$")
      return(x)
    }
  }
  x |>
    str_replace_all("\\r?\\n", "_") |>
    str_remove(paste0("_RP", year_name)) |>
    str_trim() |>
    str_replace_all(" ", "_") |>
    stri_trans_general("Latin-ASCII") |>
    str_replace_all("[^A-Za-z0-9_]", "") |>
    str_replace_all("_+", "_") |>
    str_remove("_$")
}

simplify_labor_names <- function(data_list, verbose = FALSE) {
  lapply_named(data_list, \(df, yr) {
    names(df) <- sapply(names(df), \(x) .clean_col_name(x, yr))
    df
  }, verbose = verbose, label = "labor")
}

simplify_pop_names <- function(data_list, verbose = FALSE) {
  meta <- c("géographie courante", "géographie 2024", "Indicateur de stabilité",
            "Libellé de commune", "Région", "Département", "Commune")
  lapply_named(data_list, \(df, yr) {
    names(df) <- sapply(names(df), \(x) .clean_col_name(x, yr, meta))
    df
  }, verbose = verbose, label = "pop")
}

# Helper interne : lapply avec nom d'année passé en argument
lapply_named <- function(lst, fn, verbose = FALSE, label = "") {
  if (verbose) cat("Simplification noms", label, "...\n")
  setNames(lapply(names(lst), \(yr) fn(lst[[yr]], yr)), names(lst))
}

# ---- Agrégation labor/pop par territoire stable ------------

.aggregate_to_territories <- function(data_list, stable_mapping, ignore_patterns) {
  dm <- as.data.table(stable_mapping)
  
  lapply(names(data_list), \(yr) {
    dt   <- as.data.table(data_list[[yr]])
    year <- as.integer(yr)
    
    num_cols <- setdiff(
      names(dt)[!sapply(names(dt), \(c) any(sapply(ignore_patterns, \(p) grepl(p, c, fixed=TRUE))))],
      c("COM", "ANNREF")
    )
    for (col in num_cols)
      if (!is.numeric(dt[[col]]))
        suppressWarnings(dt[, (col) := as.numeric(as.character(get(col)))])
    
    setkeyv(dm, "COM"); setkeyv(dt, "COM")
    joined <- dm[dt, on = "COM"]
    joined[is.na(TERRITOIRE_STABLE), TERRITOIRE_STABLE := COM]
    
    res <- joined[, lapply(.SD, sum, na.rm=TRUE),
                  by = .(TERRITOIRE_STABLE), .SDcols = num_cols]
    
    all_ter <- data.table(TERRITOIRE_STABLE = unique(dm$TERRITOIRE_STABLE))
    setkeyv(res, "TERRITOIRE_STABLE"); setkeyv(all_ter, "TERRITOIRE_STABLE")
    res <- res[all_ter, on = "TERRITOIRE_STABLE"]
    res[, ANNREF := year]
    as.data.frame(res)
  }) |> setNames(names(data_list))
}

aggregate_labor_to_territories <- function(data_list, stable_mapping, verbose = FALSE) {
  ignore <- c("Région","Département","Commune","Indicateur de stabilité",
              "Libellé de commune","géographie","COM","ANNREF")
  .aggregate_to_territories(data_list, stable_mapping, ignore)
}

aggregate_pop_to_territories <- function(data_list, stable_mapping, verbose = FALSE) {
  ignore <- c("Region_en_geographie_courante","Departement_en_geographie_courante",
              "Commune_en_geographie_courante","Indicateur_de_stabilite_de_la_commune",
              "Departement_en_geographie_2024","Libelle_de_commune","COM")
  .aggregate_to_territories(data_list, stable_mapping, ignore)
}

