---
title: "README.md"
output: html_document
date: "2026-12-03"
---

# Projet 

Code R de préparation des données, d'estimation et d'analyse pour estimer l'effet de l'irrigation sur le travail par secteur en France, au niveau communal.

---

## 1. Prérequis et environnement R

- Projet **R** à ouvrir via `LUCE_IRRI.Rproj`.
- Tous les chemins sont relatifs grâce au package `{here}` : ne pas définir de `setwd()`.

Les packages spécifiques utilisés dans le code : 

```{r}
install.packages(c("here", "exactextractr", "terra", "sf", "sf", "data.table"))
```

---

## 2. Données

Les données ne sont pas hébergées sur GitHub.
- Télécharger l'archive data.zip ici : [Lien vers Nextcloud / OneDrive / Drive]
- Décompresser le dossier data/ directement à la racine du projet (au même niveau que LUCE_IRRI.Rproj).

Structure des données :
- data/raw/ : données brutes.
- data/working/ : bases de travail. 
- data/processed/ : panels prêts.

Si data/processed/ est présent, il n'est pas nécessaire de faire tourner les scripts préparation et localisation qui servent à créer les panels. 

---

## 3. Ordre des scripts

faire tourner main.R
Possible de sauter la partie préparation des données

