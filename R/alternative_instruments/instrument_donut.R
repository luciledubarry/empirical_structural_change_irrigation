# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Build IV with a spatial exclusion radius ---------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

here::i_am("R/alternative_instruments/instrument_donut.R")

library(dplyr); library(sf); library(fixest)

# For each zone i and year t, the department aggregate excludes:
#   (1) the zone itself (leave-one-out), and
#   (2) every other zone of the SAME department whose centroid lies
#       within `radius_km` of the centroid of zone i.
#
#   Extensive margin: share of the remaining zones with >= 1 irrigation point
#   Intensive margin: mean number of irrigation points per remaining zone
#                     (+ IHS of the total number of points in the remaining zones)
#
# Zones of other departments are never part of the aggregate, so the radius
# only matters inside the department.

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Settings ---------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Exclusion radius(es) in km (several values possible, e.g. c(10, 20, 40))
radii_km <- c(20)

# Name of the department column in the panel
dep_var <- "DEP"

# Input: panel_loc with the previous IV (adapt to the file where panel_iv was saved)
path_panel_in  <- here::here("data", "processed", "panel_iv_intensive.rds")
# Zone geometries saved by build_panel_loc_constant.R
path_zonal_map <- here::here("data", "working", "zonal_map_constant_tier.gpkg")
# Output
path_panel_out <- here::here("data", "processed", "panel_iv_donut.rds")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Import -----------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

panel_iv <- readRDS(path_panel_in)

stopifnot(all(c("zone_stable", "annee", "nb_points_IRR", dep_var) %in% names(panel_iv)))
stopifnot(!anyDuplicated(panel_iv[c("zone_stable", "annee")]))

# One row per zone: department + centroid coordinates (Lambert-93, in metres)
zones <- panel_iv |>
  transmute(
    zone_stable = as.character(zone_stable),
    dep         = as.character(.data[[dep_var]])
  ) |>
  distinct()

stopifnot(!anyDuplicated(zones$zone_stable))  # one department per zone
stopifnot(!anyNA(zones$dep))

zonal_map <- st_read(path_zonal_map, quiet = TRUE) |>
  select(zone_stable) |>
  st_transform(2154)

xy_all <- st_coordinates(st_centroid(st_geometry(zonal_map)))
zone_xy <- tibble(
  zone_stable = as.character(zonal_map$zone_stable),
  x = xy_all[, 1],
  y = xy_all[, 2]
)
stopifnot(!anyDuplicated(zone_xy$zone_stable))

zones <- zones |>
  left_join(zone_xy, by = "zone_stable") |>
  arrange(dep, zone_stable)

if (anyNA(zones$x)) {
  stop(sum(is.na(zones$x)), " zones of the panel have no geometry in ", basename(path_zonal_map))
}

cat("IMPORT : panel and centroids for", nrow(zones), "zones\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Zone x year matrices ---------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# NB: missing nb_points_IRR is treated as 0 (same convention as the other IV)

N    <- nrow(zones)
yrs  <- sort(unique(panel_iv$annee))
Tn   <- length(yrs)
xy   <- as.matrix(zones[c("x", "y")])

# Position of each panel row in the (zone x year) matrices
i_row <- match(as.character(panel_iv$zone_stable), zones$zone_stable)
t_col <- match(panel_iv$annee, yrs)
ij    <- cbind(i_row, t_col)

irr_points <- coalesce(panel_iv$nb_points_IRR, 0)

fill <- function(v) {
  m <- matrix(0, nrow = N, ncol = Tn)
  m[ij] <- v
  m
}

# Three blocks of Tn columns: [zone present | irrigation points | irrigation presence]
X <- cbind(
  fill(1),
  fill(irr_points),
  fill(as.numeric(irr_points > 0))
)

# Row indices of the zones of each department
dep_groups <- split(seq_len(N), zones$dep)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Compute IV -------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

compute_iv_radius <- function(radius_km) {
  
  # Remaining sums = department total - sums over the excluded zones
  rem <- matrix(NA_real_, nrow = N, ncol = ncol(X))
  
  for (idx in dep_groups) {
    d  <- as.matrix(dist(xy[idx, , drop = FALSE]))
    W  <- (d <= radius_km * 1000) * 1            # includes the zone itself (d = 0)
    Xd <- X[idx, , drop = FALSE]
    
    dep_total  <- matrix(colSums(Xd), nrow = length(idx), ncol = ncol(Xd), byrow = TRUE)
    rem[idx, ] <- dep_total - W %*% Xd
  }
  
  n_rem    <- rem[, 1:Tn][ij]
  pts_rem  <- rem[, Tn + 1:Tn][ij]
  pres_rem <- rem[, 2 * Tn + 1:Tn][ij]
  
  # No remaining zone -> no comparison group -> NA (not 0)
  ok <- n_rem > 0
  
  out <- tibble(
    iv_ext       = if_else(ok, pres_rem / n_rem, NA_real_),
    iv_int_mean  = if_else(ok, pts_rem / n_rem, NA_real_),
    iv_int_asinh = if_else(ok, asinh(pts_rem), NA_real_),
    n_zones_rem  = n_rem
  )
  
  names(out) <- paste0(names(out), "_r", radius_km)
  out
}

df_iv_r <- bind_cols(lapply(radii_km, compute_iv_radius))

# Rows are in the same order as panel_iv: bind directly (drop old versions if re-run)
panel_iv <- panel_iv |>
  select(-any_of(names(df_iv_r))) |>
  bind_cols(df_iv_r)

cat("BUILT : IV (extensive + intensive) excluding zones within", paste(radii_km, collapse = "/"), "km\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Verifications ----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1. Distribution and missing values
cat("--- Summary of the new instruments ---\n")
print(summary(panel_iv[names(df_iv_r)]))

# 2. How many comparison zones are left? (small departments can be nearly emptied)
for (r in radii_km) {
  n_rem <- panel_iv[[paste0("n_zones_rem_r", r)]]
  cat("--- Remaining zones, radius", r, "km ---\n")
  print(summary(n_rem))
  cat("Share of obs. with < 10 remaining zones:", round(mean(n_rem < 10), 4), "\n")
  cat("Share of obs. with NA instrument (0 remaining zones):", round(mean(n_rem == 0), 4), "\n")
}

# 3. Correlation with the previous (leave-one-out only) instruments
iv_vars <- grep("^iv_", names(panel_iv), value = TRUE)
cat("--- Correlation between the instruments ---\n")
print(round(cor(panel_iv[iv_vars], use = "pairwise.complete.obs"), 2))

# 4. Brute-force check of the matrix computation on a few random zone-years
check_one <- function(z, yr, radius_km) {
  zi   <- zones[zones$zone_stable == z, ]
  dist_to_zi <- sqrt((zones$x - zi$x)^2 + (zones$y - zi$y)^2)
  rest <- zones[zones$dep == zi$dep & dist_to_zi > radius_km * 1000, ]   # zi itself has d = 0 -> excluded
  p    <- panel_iv[as.character(panel_iv$zone_stable) %in% rest$zone_stable & panel_iv$annee == yr, ]
  pts  <- coalesce(p$nb_points_IRR, 0)
  c(n = nrow(p), mean = mean(pts), ext = mean(pts > 0))
}

set.seed(42)
r1  <- radii_km[1]
chk <- panel_iv |>
  filter(.data[[paste0("n_zones_rem_r", r1)]] > 0) |>
  slice_sample(n = 5)

for (k in seq_len(nrow(chk))) {
  bf <- check_one(as.character(chk$zone_stable[k]), chk$annee[k], r1)
  stopifnot(
    bf[["n"]] == chk[[paste0("n_zones_rem_r", r1)]][k],
    isTRUE(all.equal(bf[["mean"]], chk[[paste0("iv_int_mean_r", r1)]][k])),
    isTRUE(all.equal(bf[["ext"]],  chk[[paste0("iv_ext_r", r1)]][k]))
  )
}
cat("CHECK : matrix computation matches brute force on", nrow(chk), "random zone-years\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Save -------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(panel_iv, path_panel_out)
cat("SAVING : panel with IV excluding zones within", paste(radii_km, collapse = "/"), "km\n")


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- IV regressions ----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

source(here::here("R", "03_estimations", "functions_iv.R"))

# Same sample for every instrument (the r20 versions are NA when no zone remains)
panel_iv <- readRDS(here::here("data", "processed", "panel_iv_donut.rds"))
panel_cmp <- panel_iv |> dplyr::filter(n_zones_rem_r20 > 0)

instruments <- c("pct_communes_irr_dep", "iv_ext", "iv_ext_r20",
                 "iv_int_mean", "iv_int_mean_r20", "iv_int_asinh_r20")

param_weights <- ~ density_1968
have_weights   <- ifelse(is.null(param_weights), "No", "Yes")

param_cluster <- ~ DEP 
param_fe <- "region^annee + zone_stable + annee[dist_nearest_over_20k_1968] + annee[agriculture_share_1968] + annee[secondary_share_1968]"
controls <- c(
  "precip_cumul_season",
  "swi_mean_season")

### ---- Without spatial heterogeneity ----------------

for (iv in instruments) {
  run_baseline_iv(df = panel_cmp, outcome_type = "share",
                  indep_var = "nb_points_IRR", instrument_var = iv)
}

### ---- With spatial heterogeneity --------------------

for (iv in instruments) {
  regressions <- run_spatial_bins(
    df = panel_cmp, 
    tier_var = "dist_nearest_over_20k",
    tier_label = "Cities over 20k",
    ref_year = 1968,
    dist_breaks = c(-Inf, 25, 50, Inf),
    dist_labels = c("<25", "25_50", ">50"),
    outcome_type = "asinh",
    indep_var = "nb_points_IRR",
    instrument_var = iv,
    controls = controls
  )
}


