# =============================================================================
# ZONES STABLES DE COMMUNES FRANÇAISES (1968-2024)
# =============================================================================
# Principe : on construit des "super-communes" stables dans le temps en
# regroupant toutes les communes qui ont partage une histoire administrative.
# La cle de zone = code INSEE 2024 de la commune survivante.
#
# Pour chaque annee d'observation, on produit un tableau de correspondance :
#   code_annee  ->  zone_stable
# =============================================================================


library(tidyverse)
library(igraph)
conflicted::conflicts_prefer(igraph::union)
# Working directory
work_dir <- "C:/Users/emili/Desktop/Thèse/Chap1/R_clean"
setwd(work_dir)

# Census years of interest
years <- c(1968, 1970, 1975, 1979, 1982, 1988, 1990, 1999,
           2000, 2006, 2010, 2011, 2016, 2020, 2022)


# =============================================================================
# STEP 1 — DOWNLOAD INSEE COG FILES
# =============================================================================

url_mvt <- "https://www.insee.fr/fr/statistiques/fichier/7766585/v_mvt_commune_2024.csv"
url_com <- "https://www.insee.fr/fr/statistiques/fichier/7766585/v_commune_2024.csv"

mvt_raw <- read_csv(url_mvt, locale = locale(encoding = "UTF-8"), show_col_types = FALSE)
com_2024 <- read_csv(url_com, locale = locale(encoding = "UTF-8"), show_col_types = FALSE)

cat("Movement records loaded:", nrow(mvt_raw), "\n")
cat("Communes 2024 loaded:", nrow(com_2024), "\n")



# =============================================================================
# ETAPE 2 - COMMUNES ORDINAIRES 2024
#
# On filtre strictement TYPECOM == "COM".
#
# Les COMD (communes deleguees) et COMA (communes associees) sont des statuts
# administratifs internes a une commune nouvelle : leur territoire est deja
# represente par la COM qui les contient. Les ARM (arrondissements de Paris,
# Lyon, Marseille) n'ont jamais ete des communes autonomes.
#
# Les communes stables depuis 1968 n'apparaissent pas dans mvt : elles seront
# ajoutees comme noeuds isoles dans le graphe (etape 4), ce qui leur attribue
# automatiquement leur propre code comme zone_stable.
# =============================================================================

communes_2024 <- com_2024 |>
  filter(TYPECOM == "COM") |>
  select(COM, LIBELLE)

all_codes_2024 <- communes_2024$COM

cat("Communes ordinaires 2024 :", nrow(communes_2024), "\n")

# =============================================================================
# ETAPE 3 - MOUVEMENTS PERTINENTS (COM -> COM uniquement)
#
# On filtre strictement TYPECOM_AV == "COM" et TYPECOM_AP == "COM".
# Cela suffit car :
#   - MOD 32 (fusion simple) et MOD 31 (fusion-association) : la commune
#     absorbee disparait (COM_AV = "COM") et la commune resultante existe
#     (COM_AP = "COM"). Le lien territorial est complet.
#   - MOD 34 (commune nouvelle) : les communes fondatrices (COM) fusionnent
#     en une nouvelle commune (COM). Le MOD 41 associe (COM -> COMD) est
#     redondant : il confirme que l'ancienne commune subsiste comme deleguee
#     dans la nouvelle, ce qui est deja capture par MOD 34.
#   - MOD 33 (retablissement / scission) : COM_AV = commune scindee (COM),
#     COM_AP = nouveau fragment (COM). Lien correct.
#   - MOD 50/51 (rattachement/detachement) : idem, COM->COM.
#
# Codes MOD exclus :
#   10 = changement de nom       -> pas de changement territorial
#   20 = changement de dep.      -> idem
#   21 = changement de code      -> idem
#   41 = COM -> COMD             -> redondant avec MOD 34, exclu par le filtre
# =============================================================================

mvt <- mvt_raw |>
  filter(
    TYPECOM_AV == "COM",
    TYPECOM_AP == "COM",
    DATE_EFF >= as.Date("1943-01-01"),
    MOD %in% c(31, 32, 33, 34, 50, 51)
  ) |>
  select(MOD, DATE_EFF, COM_AV, COM_AP) |>
  filter(COM_AV != COM_AP)

cat("Mouvements territoriaux COM->COM :", nrow(mvt), "\n")

# =============================================================================
# ETAPE 4 - CONSTRUCTION DU GRAPHE DE CONNEXITE
#
# Noeuds : tous les codes communes connus (mvt + 2024, y compris les communes
#           stables qui n'apparaissent que dans communes_2024)
# Aretes : chaque mouvement COM_AV <-> COM_AP (non oriente)
#
# Les composantes connexes = zones stables.
# Une commune sans aucun mouvement = noeud isole = composante singleton
# -> zone_stable = son propre code 2024. Ces communes stables sont bien
#    presentes car on force all_codes_2024 dans all_nodes.
# =============================================================================

all_codes_mvt <- union(mvt$COM_AV, mvt$COM_AP)
all_nodes     <- union(all_codes_mvt, all_codes_2024)

g <- graph_from_data_frame(
  d        = mvt |> select(from = COM_AV, to = COM_AP),
  directed = FALSE,
  vertices = data.frame(name = all_nodes)
)

components_list <- components(g)

composantes <- tibble(
  COM        = names(components_list$membership),
  composante = as.integer(components_list$membership)
)

cat("Composantes connexes (zones candidates) :", components_list$no, "\n")

# =============================================================================
# ETAPE 5 - CLE DE ZONE STABLE
#
# Pour chaque composante, la cle = le code COM 2024 present dans la composante.
# - Cas normal (fusion) : une seule COM 2024 -> c'est la cle.
# - Scission : plusieurs COM 2024 dans la meme composante -> on prend min()
#   (arbitraire ; remplacer par un critere population si disponible).
# - Cas theorique (aucune COM 2024) : prend le COM_AP le plus recent.
# =============================================================================

composantes_avec_2024 <- composantes |>
  left_join(tibble(COM = all_codes_2024, en_2024 = TRUE), by = "COM")

cle_zone <- composantes_avec_2024 |>
  group_by(composante) |>
  summarise(
    zone_stable = {
      codes_2024 <- COM[!is.na(en_2024)]
      if (length(codes_2024) > 0) {
        min(codes_2024)
      } else {
        codes_ap <- mvt$COM_AP[mvt$COM_AP %in% COM]
        if (length(codes_ap) > 0) max(codes_ap) else min(COM)
      }
    },
    .groups = "drop"
  )

correspondance_totale <- composantes |>
  left_join(cle_zone, by = "composante") |>
  select(COM, zone_stable) |>
  filter(!is.na(zone_stable)) |>
  distinct(COM, .keep_all = TRUE)

# Filet de securite : verifier qu'aucune COM 2024 n'est absente
com_manquants <- setdiff(all_codes_2024, correspondance_totale$COM)
if (length(com_manquants) > 0) {
  warning(length(com_manquants), " codes COM 2024 absents - ajout comme zones stables autonomes.")
  correspondance_totale <- bind_rows(
    correspondance_totale,
    tibble(COM = com_manquants, zone_stable = com_manquants)
  )
}

cat("Total codes dans la correspondance :", nrow(correspondance_totale), "\n")
cat("Zones stables distinctes           :", n_distinct(correspondance_totale$zone_stable), "\n")

# =============================================================================
# ETAPE 6 - CODES PAR ANNEE D'OBSERVATION
#
# Pour l'annee t, on "remonte" les mouvements posterieurs a t en remplacant
# COM_AP par COM_AV (on defusionne), du plus recent au plus ancien.
# Les communes stables traversent la boucle sans etre modifiees.
# =============================================================================

annees_obs <- c(1968, 1970, 1975, 1979, 1982, 1988, 1990, 1999,
                2000, 2006, 2010, 2011, 2016, 2020, 2022)

mvt_trie <- mvt |> arrange(DATE_EFF)

get_codes_annee <- function(annee, mvt_trie, correspondance_totale) {
  
  date_ref       <- as.Date(paste0(annee, "-01-01"))
  mvt_a_remonter <- mvt_trie |>
    filter(DATE_EFF > date_ref) |>
    arrange(desc(DATE_EFF))
  
  etat <- tibble(
    COM_courant = correspondance_totale$COM,
    zone_stable = correspondance_totale$zone_stable
  )
  
  for (i in seq_len(nrow(mvt_a_remonter))) {
    com_ap <- mvt_a_remonter$COM_AP[i]
    com_av <- mvt_a_remonter$COM_AV[i]
    etat <- etat |>
      mutate(COM_courant = if_else(COM_courant == com_ap, com_av, COM_courant))
  }
  
  etat |>
    distinct(COM_courant, zone_stable) |>
    rename(!!paste0("COM_", annee) := COM_courant)
}

# =============================================================================
# ETAPE 7 - GENERATION PAR ANNEE ET FORMAT LONG
# =============================================================================

cat("\nGeneration des correspondances par annee...\n")

correspondances_par_annee <- list()

for (an in annees_obs) {
  df_an <- get_codes_annee(an, mvt_trie, correspondance_totale)
  correspondances_par_annee[[as.character(an)]] <- df_an
  cat(sprintf("  %d : %d codes -> %d zones\n", an, nrow(df_an), n_distinct(df_an$zone_stable)))
}

# Format long (tidy) pour jointures directes
table_longue <- map2_dfr(
  names(correspondances_par_annee),
  correspondances_par_annee,
  function(an, df) {
    df |>
      rename(code_annee = !!sym(paste0("COM_", an))) |>
      mutate(annee = as.integer(an)) |>
      select(annee, code_annee, zone_stable)
  }
)

# =============================================================================
# ETAPE 8:  EXCLUSIONS : DOM, Corse, grandes villes
# =============================================================================

prefixes_exclus <- c("971", "972", "973", "974", "976",  # DOM
                     "2A", "2B", "20")                   # Corse (dont ancien dept 20)

communes_exclues <- c("75056", "13055", "69123", "31555", "06088")  # grandes villes

zones_a_exclure <- correspondance_totale |>
  filter(
    COM %in% communes_exclues |
      str_starts(COM, paste(prefixes_exclus, collapse = "|"))
  ) |>
  pull(zone_stable) |>
  unique()

# Appliquer sur la correspondance globale
correspondance_totale <- correspondance_totale |>
  filter(!zone_stable %in% zones_a_exclure)

# Appliquer sur chaque annee
correspondances_par_annee <- map(correspondances_par_annee, function(df) {
  df |> filter(!zone_stable %in% zones_a_exclure)
})

# Appliquer sur la table longue (si deja construite, sinon elle herite du filtre)
table_longue <- table_longue |>
  filter(!zone_stable %in% zones_a_exclure)

cat("Zones exclues (DOM + Corse + grandes villes) :", length(zones_a_exclure), "\n")
cat("Zones stables restantes :", n_distinct(correspondance_totale$zone_stable), "\n")
# =============================================================================
# ETAPE 9 - SAUVEGARDE
# =============================================================================


# Table globale
write_csv(correspondance_totale, "correspondance_zones_stables.csv")
cat("\nSauvegarde : correspondance_zones_stables.csv\n")

# Un fichier par annee
dir.create("correspondances_par_annee", showWarnings = FALSE)
for (an in names(correspondances_par_annee)) {
  write_csv(
    correspondances_par_annee[[an]],
    file.path("correspondances_par_annee", paste0("correspondance_", an, ".csv"))
  )
}
cat("Sauvegarde : correspondances_par_annee/\n")

write_rds(table_longue, "correspondance_longue.rds")
write_csv(table_longue, "correspondance_longue.csv")
cat("Sauvegarde : correspondance_longue.csv\n")


# =============================================================================
# VERIFICATION : nombre de zones stables identique pour toutes les annees
# =============================================================================

nb_zones_par_annee <- map_dfr(
  names(correspondances_par_annee),
  function(an) {
    tibble(
      annee     = as.integer(an),
      nb_codes  = nrow(correspondances_par_annee[[an]]),
      nb_zones  = n_distinct(correspondances_par_annee[[an]]$zone_stable)
    )
  }
)

print(nb_zones_par_annee)

# Test
nb_zones_unique <- n_distinct(nb_zones_par_annee$nb_zones)

if (nb_zones_unique == 1) {
  cat("\nOK : toutes les annees ont le meme nombre de zones stables (",
      nb_zones_par_annee$nb_zones[1], ")\n")
} else {
  cat("\nATTENTION : le nombre de zones varie entre les annees !\n")
  print(nb_zones_par_annee |> filter(nb_zones != nb_zones_par_annee$nb_zones[1]))
}

