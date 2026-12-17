# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Build IV: intensive and extensive margin with localisation ----
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

here::i_am("R/02_localisation/add_iv.R")

# All instruments are computed LEAVE-ONE-OUT: the zone studied is
# excluded from its own department aggregate.

#   Extensive margin: share of zones with at least one irrigation point in the department
#   Intensive margin : average number of irrigation points per zone in the rest of the department

# Exclusion radius : exclude every zone who lies within a radius 
#   radius = 0   -> leave-one-out (LOO): only zone i is removed
#                   instrument: iv_ext (extenvise) and iv_int (intensive)
#   radius > 0   -> "donut": zone i and its neighbours within `radius` km are removed
#                   instrument: iv_ext_r20 and iv_int_r20 (for radius 20 km)

# Missing nb_points_IRR is treated as 0 (no irrigation point).
# No remaining zone -> no comparison group -> NA.

library(dplyr); library(sf)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Settings ---------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Exclusion radius in km (0 = LOO)
radii_km <- c(0, 20, 40)

path_panel_in  <- here::here("data", "processed", "panel_loc_constant_tier.rds")
path_zonal_map <- here::here("data", "working", "zonal_map_constant_tier.gpkg")
path_panel_out <- here::here("data", "processed", "panel_iv_donut.rds")

suffix <- function(radius_km) if (radius_km == 0) "" else paste0("_r", radius_km)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Import -----------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

panel_iv <- readRDS(path_panel_in)

stopifnot(all(c("zone_stable", "annee", "nb_points_IRR", "DEP") %in% names(panel_iv)))
stopifnot(!anyDuplicated(panel_iv[c("zone_stable", "annee")]))

# One row per zone: department + centroid coordinates (Lambert-93, in metres)
zones <- panel_iv |>
  distinct(zone_stable = as.character(zone_stable), dep = as.character(DEP))

stopifnot(!anyDuplicated(zones$zone_stable))  # one department per zone
stopifnot(!anyNA(zones$dep))

zonal_map <- st_read(path_zonal_map, quiet = TRUE) |> st_transform(2154)
xy_all    <- st_coordinates(st_centroid(st_geometry(zonal_map)))
zone_xy   <- tibble(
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
# Radius 0 = LOO only if no other zone sits exactly on the same centroid
stopifnot(!anyDuplicated(zones[c("x", "y")]))

cat("IMPORT : panel and centroids for", nrow(zones), "zones\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Zone x year matrices ---------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

N   <- nrow(zones)
yrs <- sort(unique(panel_iv$annee))
Tn  <- length(yrs)
xy  <- as.matrix(zones[c("x", "y")])

# Position of each panel row in the (zone x year) matrices
ij <- cbind(
  match(as.character(panel_iv$zone_stable), zones$zone_stable),
  match(panel_iv$annee, yrs)
)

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

compute_iv <- function(radius_km) {
  
  # Remaining sums = department total - sums over the excluded zones
  rem <- matrix(NA_real_, nrow = N, ncol = ncol(X))
  
  for (idx in dep_groups) {
    d  <- as.matrix(dist(xy[idx, , drop = FALSE]))
    W  <- (d <= radius_km * 1000) * 1            # always includes the zone itself (d = 0)
    Xd <- X[idx, , drop = FALSE]
    
    dep_total  <- matrix(colSums(Xd), nrow = length(idx), ncol = ncol(Xd), byrow = TRUE)
    rem[idx, ] <- dep_total - W %*% Xd
  }
  
  n_rem    <- rem[, 1:Tn][ij]
  pts_rem  <- rem[, Tn + 1:Tn][ij]
  pres_rem <- rem[, 2 * Tn + 1:Tn][ij]
  ok       <- n_rem > 0
  
  out <- tibble(
    iv_ext       = if_else(ok, pres_rem / n_rem, NA_real_),
    iv_int_mean  = if_else(ok, pts_rem / n_rem, NA_real_),
    iv_int_asinh = if_else(ok, asinh(pts_rem), NA_real_),
    n_zones_rem  = n_rem
  )
  names(out) <- paste0(names(out), suffix(radius_km))
  out
}

df_iv <- bind_cols(lapply(radii_km, compute_iv))

# Rows are in the same order as panel_iv: bind directly (drop old versions if re-run)
panel_iv <- panel_iv |>
  select(-any_of(names(df_iv))) |>
  bind_cols(df_iv)

cat("BUILT : IV (extensive + intensive), radii (km):", paste(radii_km, collapse = " / "), "\n")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Verifications ----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 1. Distribution and missing values
cat("--- Summary of the instruments ---\n")
print(summary(panel_iv[names(df_iv)]))

# 2. How many comparison zones are left? (small departments can be emptied)
for (r in radii_km) {
  n_rem <- panel_iv[[paste0("n_zones_rem", suffix(r))]]
  cat("--- Remaining zones, radius", r, "km ---\n")
  print(summary(n_rem))
  cat("Share of obs. with < 10 remaining zones:", round(mean(n_rem < 10), 4), "\n")
  cat("Share of obs. with NA instrument (0 remaining zones):", round(mean(n_rem == 0), 4), "\n")
}

# 3. Correlation between the instruments
iv_vars <- grep("^iv_", names(df_iv), value = TRUE)
cat("--- Correlation between the instruments ---\n")
print(round(cor(panel_iv[iv_vars], use = "pairwise.complete.obs"), 2))

# 4. Brute-force check of the matrix computation on a few random zone-years
check_one <- function(z, yr, radius_km) {
  zi         <- zones[zones$zone_stable == z, ]
  dist_to_zi <- sqrt((zones$x - zi$x)^2 + (zones$y - zi$y)^2)
  rest <- zones[zones$dep == zi$dep & dist_to_zi > radius_km * 1000, ]   # zi itself has d = 0 -> excluded
  p    <- panel_iv[as.character(panel_iv$zone_stable) %in% rest$zone_stable & panel_iv$annee == yr, ]
  pts  <- coalesce(p$nb_points_IRR, 0)
  c(n = nrow(p), mean = mean(pts), ext = mean(pts > 0))
}

set.seed(42)
for (r in radii_km) {
  s   <- suffix(r)
  chk <- panel_iv |>
    filter(.data[[paste0("n_zones_rem", s)]] > 0) |>
    slice_sample(n = 5)
  
  for (k in seq_len(nrow(chk))) {
    bf <- check_one(as.character(chk$zone_stable[k]), chk$annee[k], r)
    stopifnot(
      bf[["n"]] == chk[[paste0("n_zones_rem", s)]][k],
      isTRUE(all.equal(bf[["mean"]], chk[[paste0("iv_int_mean", s)]][k])),
      isTRUE(all.equal(bf[["ext"]],  chk[[paste0("iv_ext", s)]][k]))
    )
  }
  cat("CHECK : radius", r, "km matches brute force on", nrow(chk), "random zone-years\n")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Save -------------------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

saveRDS(panel_iv, path_panel_out)
cat("SAVING : panel with IV (LOO + donut) ->", basename(path_panel_out), "\n")
