# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Build IV (intensive margin) from panel_iv -------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

here::i_am("R/alternative_instruments/inst_intensive_margin.R")

library(dplyr)

#   Extensive margin (build_panel.R): share of zones with at least one
#                                     irrigation point in the department
#   Intensive margin (this script)  : number of irrigation points in the
#                                     rest of the department

# All instruments are computed LEAVE-ONE-OUT: the zone studied is
# excluded from its own department aggregate.

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Import -----------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Sample used to compute the department aggregates:
#   "final" -> panel_iv_constant_tier.rds: major cities, DOM-TOM and Corse
#              are already excluded (department totals/denominators change)

dir_processed <- here::here("data", "processed")
panel_iv <- readRDS(file.path(dir_processed, "panel_loc_constant_tier.rds"))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Compute IV -------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Missing nb_points_IRR is treated as 0 (no irrigation point),
# as done for the initial instrument (build_panel.R)

df_iv <- panel_iv |>
  mutate(
    irr_points   = coalesce(nb_points_IRR, 0),
    irr_presence = as.integer(irr_points > 0)
  ) |>
  group_by(DEP, annee) |>
  mutate(
    # Department totals (all zones, own zone included)
    dep_n_zones    = n(),
    dep_irr_points = sum(irr_points),
    dep_irr_zones  = sum(irr_presence),
    dep_surf_km2   = sum(surf_km2, na.rm = TRUE),
    
    # Leave-one-out: department minus the zone itself
    dep_n_zones    = dep_n_zones - 1L,
    dep_irr_points = dep_irr_points - irr_points,
    dep_irr_zones  = dep_irr_zones - irr_presence,
    dep_surf_km2   = dep_surf_km2 - surf_km2,
    
    # ---- Instruments ----
    # Extensive margin (LOO): share of the OTHER zones with irrigation
    iv_ext = if_else(
      dep_n_zones > 0,
      dep_irr_zones / dep_n_zones,
      NA_real_
    ),
    
    # Intensive margin (main): average number of irrigation points per OTHER zone
    iv_int_mean = if_else(
      dep_n_zones > 0,
      dep_irr_points / dep_n_zones,
      NA_real_
    ),
    
    # Intensive margin (variant 1): total points in the rest of the department (IHS)
    iv_int_asinh = asinh(dep_irr_points)
  ) |>
  ungroup() |>
  select(zone_stable, annee, starts_with("iv_"))

cat("BUILT : IV extensive (LOO) and intensive margin (LOO)\n")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Merge onto panel_iv ---------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

n_before <- nrow(panel_iv)

panel_iv <- panel_iv |>
  left_join(df_iv, by = c("zone_stable", "annee"))

stopifnot(nrow(panel_iv) == n_before)

cat("JOIN : IV merged onto panel_iv\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Verifications ----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

iv_vars <- grep("^iv_", names(panel_iv), value = TRUE)

# 1. Distribution and missing values
cat("--- Summary of the instruments ---\n")
print(summary(panel_iv[iv_vars]))

# 2. Departments with a single zone in a given year (LOO undefined -> NA)
n_na <- panel_iv |>
  filter(is.na(iv_int_mean)) |>
  distinct(DEP) |>
  nrow()
cat("--- Departments with at least one NA (single-zone department):", n_na, "---\n")

# 3. Correlation between extensive and intensive margins
cat("--- Correlation between the instruments ---\n")
print(round(cor(panel_iv[iv_vars], use = "pairwise.complete.obs"), 2))

# 4. Leave-one-out check: the IV must differ across zones of the same department-year
cat("--- Within department-year variation of iv_int_mean (share of dep-years with > 1 value) ---\n")
panel_iv |>
  group_by(DEP, annee) |>
  summarise(n_values = n_distinct(iv_int_mean), .groups = "drop") |>
  summarise(share_varying = mean(n_values > 1)) |>
  print()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Save -------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(panel_iv, file.path(dir_processed, "panel_iv_intensive.rds"))
cat("SAVING : panel_iv with IV (extensive LOO + intensive margin)\n")






