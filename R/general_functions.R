# =============================================================
# Overall functions - shared among files
# =============================================================

library(dplyr)
library(stringr)
library(data.table)
library(tidyr)
library(purrr)
library(lubridate)

# ---- Excluding specific areas ------------------------------------------------

CODES_TO_EXCLUDE <- c(
  "971", "972", "973", "974", "976",            # DOM-TOM
  "2A", "2B", "20",                             # Corse
  "75056", "13055", "69123","31555", "06088"    # Major cities : Paris, Marseille, Lyon, Toulouse, Nice
)

remove_areas <- function(df,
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

# ---- Add department and region ---------------------------

add_cluster <- function(df) {
  if (!"zone_stable" %in% names(df)) {
    stop("Erreur : variable 'zone_stable' introuvable")
  }
  
  df |>
    mutate(
      zone_stable = as.character(zone_stable),
      cluster_dep = substr(zone_stable, 1, 2)
    )
}

add_region <- function(df) {
  df |>
    mutate(dep_key = str_pad(cluster_dep, width = 2, pad = "0")) |>
    left_join(
      DEPARTEMENTS_REGIONS |> select(dep, region, region_num),
      by = c("dep_key" = "dep")
    ) |>
    select(-cluster_dep)
}

# ---- NB_REF for DID analysis -------------------------------

add_nb_ref <- function(df, annee_col = "annee") {
  annees <- sort(unique(df[[annee_col]]))
  mapping <- setNames(seq_along(annees), annees)
  df |> mutate(NB_REF = mapping[as.character(.data[[annee_col]])])
}
