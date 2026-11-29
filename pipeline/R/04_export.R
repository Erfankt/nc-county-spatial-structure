# 04_export.R -- package one state's results as the small, public files the web app reads.
# Output: app/data/<ST>/*  (committed to git; everything under data/ and outputs/ is regenerated)
#
# Run after 01-03:  STATE=TX Rscript pipeline/R/04_export.R   (or Rscript pipeline/run_all.R TX)
#
# States with fewer than MIN_COUNTIES_SPATIAL counties get a "values only" export: boundaries,
# indicator values and margins of error, and no neighbour-based statistics.

source("pipeline/R/00_config.R")
source("pipeline/R/helpers.R")
suppressPackageStartupMessages(library(jsonlite))

ind    <- load_indicators()
geoms  <- load_geoms()
scope  <- analysis_scope(geoms)
LATEST <- max(YEARS)
geom   <- geom_of(geoms, LATEST)
vintage <- attr(geoms, "vintage")
message("=== ", STATE$name, " (", STATE$abbr, "): exporting ",
        if (scope$spatial) "full results" else "values only", " ===")

# Result tables are read back as text for the identifier columns: county GEOIDs start with the
# state FIPS code, and a leading zero (Alabama is 01, California 06) must survive.
tab <- function(f) {
  path <- tab_path(f)
  ids  <- intersect(names(read_csv(path, n_max = 0, show_col_types = FALSE)), c("GEOID", "linked_to"))
  read_csv(path, show_col_types = FALSE,
           col_types = do.call(cols, c(setNames(rep(list(col_character()), length(ids)), ids),
                                       list(.default = col_guess()))))
}
has_tab <- function(f) file.exists(tab_path(f))

# Build in a scratch folder and swap it in at the end, so a failed export never leaves the app
# with half of a state, and files from an earlier build of the state cannot linger.
DIR_BUILD <- file.path("app", "data", paste0(".", STATE$abbr, "_building"))
unlink(DIR_BUILD, recursive = TRUE)
dir.create(DIR_BUILD, recursive = TRUE, showWarnings = FALSE)
out_path <- function(f) file.path(DIR_BUILD, f)

# ---- County boundaries: WGS84, simplified so the app map stays light ------------------------
# The tolerance is about a third of a screen pixel at the scale the app draws the whole state
# (250 m for North Carolina, more for Texas or Alaska, less for small states).
bb  <- st_bbox(geom)
tol <- max(50, signif(max(bb[["xmax"]] - bb[["xmin"]], bb[["ymax"]] - bb[["ymin"]]) / 3200, 2))
write_geojson <- function(g, f) {
  g      <- g %>% select(GEOID, NAME)
  simple <- st_simplify(g, preserveTopology = TRUE, dTolerance = tol)
  # a county-equivalent smaller than the tolerance keeps its original outline
  lost <- st_is_empty(simple) | !(st_geometry_type(simple) %in% c("POLYGON", "MULTIPOLYGON"))
  if (any(lost)) st_geometry(simple)[lost] <- st_geometry(g)[lost]
  simple %>%
    st_transform(4326) %>%
    st_write(out_path(f), driver = "GeoJSON", quiet = TRUE, layer_options = "COORDINATE_PRECISION=4")
}
# Queen-contiguity neighbour list, including the island links (lets the app and the tests
# rebuild spatial lags exactly as the pipeline used them).
write_neighbors <- function(g, f) {
  nb <- build_queen_nb(g)
  write_csv(tibble(GEOID = rep(g$GEOID, times = card(nb)), neighbor = g$GEOID[unlist(nb)]), out_path(f))
}

# The latest boundaries serve every window that was analysed on them; a window analysed on the
# boundary file of its own vintage (see 01_data.R) gets its own pair of files.
boundary_files <- list()
neighbor_files <- list()
for (yr in YEARS) {
  own <- vintage[[as.character(yr)]] != vintage[[as.character(LATEST)]]
  gf  <- if (own) sprintf("counties_%d.geojson", yr) else "counties.geojson"
  nf  <- if (own) sprintf("neighbors_%d.csv", yr)    else "neighbors.csv"
  if (!file.exists(out_path(gf))) {
    write_geojson(geom_of(geoms, yr), gf)
    if (scope$spatial) write_neighbors(geom_of(geoms, yr), nf)
  }
  boundary_files[[as.character(yr)]] <- gf
  if (scope$spatial) neighbor_files[[as.character(yr)]] <- nf
}

# ---- Indicator values with margins of error ---------------------------------------------
write_csv(ind, out_path("indicators.csv"))

# How noisy are the latest-window estimates? (margin of error as a % of the estimate)
latest <- ind[ind$year == LATEST, ]
rel_moe <- function(v, f) {
  r <- latest[[paste0(v, "_moe")]] / abs(latest[[v]])
  r <- r[is.finite(r)]
  if (length(r)) 100 * f(r) else NA_real_
}
moe_summary <- INDICATORS %>%
  mutate(median_rel_moe_pct = map_dbl(name, rel_moe, f = median),
         max_rel_moe_pct    = map_dbl(name, rel_moe, f = max))
write_csv(moe_summary, out_path("acs_moe_summary.csv"))

islands <- tibble(year = integer(), GEOID = character(), NAME = character(),
                  linked_to = character(), linked_to_NAME = character())
has_models <- FALSE

if (scope$spatial) {
  # ---- Spatial-structure results ----------------------------------------------------------
  write_csv(tab("global_moran_by_year.csv"),            out_path("global_moran.csv"))
  write_csv(tab("global_moran_weights_sensitivity.csv"), out_path("weights_sensitivity.csv"))
  write_csv(tab("local_moran_clusters_all_years.csv") %>%
              select(GEOID, NAME, year, indicator, value, local_I, p_value, p_fdr,
                     quadrant, cluster_raw, cluster_fdr),
            out_path("local_clusters.csv"))
  write_csv(tab("cluster_persistence.csv"),             out_path("cluster_persistence.csv"))
  islands <- tab("island_links.csv")

  # ---- Margin-of-error robustness ---------------------------------------------------------
  write_csv(tab("moe_cluster_stability_county.csv"),    out_path("stability_county.csv"))
  write_csv(tab("moe_global_moran_uncertainty.csv"),    out_path("moe_global_moran.csv"))
  write_csv(tab("perm_vs_analytic_agreement.csv"),      out_path("perm_vs_analytic_agreement.csv"))

  # ---- CV tiers, evidence grades, correlogram, bivariate LISA -------------------------
  write_csv(tab("cv_tiers.csv")       %>% select(year, indicator, GEOID, NAME, cv_pct, cv_tier),
            out_path("cv_tiers.csv"))
  write_csv(tab("cv_tier_summary.csv"), out_path("cv_tier_summary.csv"))
  write_csv(tab("evidence_grades.csv") %>%
              select(year, indicator, GEOID, NAME, cv_tier, cluster_raw, cluster_fdr,
                     cluster_analytic, share_draws_same_raw_class, grade),
            out_path("evidence_grades.csv"))
  write_csv(tab("correlogram.csv") %>% select(year, indicator, label, order, moran_I, p_value, n_pairs),
            out_path("correlogram.csv"))

  # Bivariate LISA covers every pair of indicators in every window, which is far too many rows
  # to ship in full (the complete table stays in outputs/<ST>/tables/). The app gets the list of
  # pairs that were tested and, for each, only the counties significant before FDR correction
  # with their labels; every county not listed is "Not significant".
  bv <- tab("bivariate_lisa.csv")
  write_csv(bv %>% distinct(x_var, y_var, pair_label), out_path("bivariate_pairs.csv"))
  write_csv(bv %>% filter(cluster_raw != "Not significant") %>%
              select(year, x_var, y_var, GEOID, cluster_raw, cluster_fdr),
            out_path("bivariate_lisa.csv"))

  # ---- Models (present only when 03_spatial_models.R ran for this state) -------------------
  has_models <- all(vapply(c("model_comparison.csv", "model_residual_diagnostics.csv", "model_coefficients_ols.csv",
                             "model_coefficients_spatial.csv", "model_ols_residuals.csv"), has_tab, logical(1)))
  if (has_models) {
    write_csv(tab("model_comparison.csv"),                out_path("model_comparison.csv"))
    write_csv(tab("model_residual_diagnostics.csv"),      out_path("model_diagnostics.csv"))
    write_csv(bind_rows(tab("model_coefficients_ols.csv") %>% mutate(weights = "queen"),
                        tab("model_coefficients_spatial.csv")),
              out_path("model_coefficients.csv"))
    write_csv(tab("model_ols_residuals.csv"),             out_path("model_ols_residuals.csv"))
  }
}

# ---- Metadata: provenance of this build ----------------------------------------------------
pkgs <- c("sf", "spdep", "spatialreg", "dplyr", "tidycensus", "tigris")
meta <- list(
  built_at      = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  state         = list(abbr = STATE$abbr, name = STATE$name, fips = STATE$fips),
  n_counties    = as.list(scope$n_by_year),
  analysis      = if (scope$spatial) "full" else "values_only",
  has_models    = has_models,
  quick_build   = N_SIM < 500 || STAB_PERM < 999 || N_PERM < 9999,
  acs_windows   = YEARS,
  acs_note      = "ACS 5-year estimates; windows end in the listed years",
  boundaries    = list(
    source      = "U.S. Census Bureau cartographic boundary files, 1:500,000",
    vintage     = as.list(vintage),
    files       = boundary_files,
    neighbors   = neighbor_files,
    simplified_to_m = tol
  ),
  weights_note  = paste("Queen contiguity, row-standardised; island counties without a land",
                        "neighbour are linked to the nearest county."),
  island_links  = islands,
  indicators    = INDICATORS,
  parameters    = list(seed = SEED, n_permutations = N_PERM, stability_draws = N_SIM,
                       stability_permutations = STAB_PERM, alpha = ALPHA, moe_confidence = 0.90,
                       min_counties_spatial = MIN_COUNTIES_SPATIAL, min_counties_models = MIN_COUNTIES_MODELS),
  r_version     = R.version.string,
  packages      = as.list(setNames(
    vapply(pkgs, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_),
           character(1)),
    pkgs))
)
write_json(meta, out_path("metadata.json"), auto_unbox = TRUE, pretty = TRUE, na = "null")

# ---- Swap the finished folder in ---------------------------------------------------------
n_files <- length(list.files(DIR_BUILD))
unlink(DIR_APP, recursive = TRUE)
if (!file.rename(DIR_BUILD, DIR_APP)) {
  # A sync client or antivirus can hold the folder for a moment; copy the files instead.
  dir.create(DIR_APP, recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(list.files(DIR_BUILD, full.names = TRUE), DIR_APP, overwrite = TRUE)
  if (!all(ok)) stop("Could not write ", DIR_APP, call. = FALSE)
  unlink(DIR_BUILD, recursive = TRUE)
}
message("Exported ", n_files, " files to ", DIR_APP, "/")
