# 00_config.R -- shared configuration for the county spatial-structure analysis of one U.S. state
# Run everything from the REPOSITORY ROOT:  Rscript pipeline/run_all.R NC
#
# The state is read from the STATE environment variable (two-letter abbreviation, FIPS code or
# full name). run_all.R sets it from the command line; to run a single step for one state:
#   STATE=TX Rscript pipeline/R/02_spatial_structure.R        (Windows cmd:  set STATE=TX  first)

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(ggplot2)
  library(spdep)
  library(spatialreg)
})

# ---- State ---------------------------------------------------------------------
# The 50 states and the District of Columbia. Kept in sync with STATE_NAMES in app/analysis.py
# (tests/test_analysis.py checks that the two lists agree).
STATE_TABLE <- tibble::tribble(
  ~abbr, ~fips, ~name,
  "AL", "01", "Alabama",        "AK", "02", "Alaska",         "AZ", "04", "Arizona",
  "AR", "05", "Arkansas",       "CA", "06", "California",     "CO", "08", "Colorado",
  "CT", "09", "Connecticut",    "DE", "10", "Delaware",       "DC", "11", "District of Columbia",
  "FL", "12", "Florida",        "GA", "13", "Georgia",        "HI", "15", "Hawaii",
  "ID", "16", "Idaho",          "IL", "17", "Illinois",       "IN", "18", "Indiana",
  "IA", "19", "Iowa",           "KS", "20", "Kansas",         "KY", "21", "Kentucky",
  "LA", "22", "Louisiana",      "ME", "23", "Maine",          "MD", "24", "Maryland",
  "MA", "25", "Massachusetts",  "MI", "26", "Michigan",       "MN", "27", "Minnesota",
  "MS", "28", "Mississippi",    "MO", "29", "Missouri",       "MT", "30", "Montana",
  "NE", "31", "Nebraska",       "NV", "32", "Nevada",         "NH", "33", "New Hampshire",
  "NJ", "34", "New Jersey",     "NM", "35", "New Mexico",     "NY", "36", "New York",
  "NC", "37", "North Carolina", "ND", "38", "North Dakota",   "OH", "39", "Ohio",
  "OK", "40", "Oklahoma",       "OR", "41", "Oregon",         "PA", "42", "Pennsylvania",
  "RI", "44", "Rhode Island",   "SC", "45", "South Carolina", "SD", "46", "South Dakota",
  "TN", "47", "Tennessee",      "TX", "48", "Texas",          "UT", "49", "Utah",
  "VT", "50", "Vermont",        "VA", "51", "Virginia",       "WA", "53", "Washington",
  "WV", "54", "West Virginia",  "WI", "55", "Wisconsin",      "WY", "56", "Wyoming"
)
DEFAULT_STATE <- "NC"

# Accepts "TX", "tx", "48" or "Texas"; returns list(abbr, fips, name) or stops with a clear message.
resolve_state <- function(x) {
  x0  <- trimws(as.character(x))
  hit <- which(toupper(x0) == STATE_TABLE$abbr | x0 == STATE_TABLE$fips |
                 tolower(x0) == tolower(STATE_TABLE$name))
  if (length(hit) != 1) {
    stop("Unknown state '", x, "'. Use a two-letter abbreviation such as NC, TX or DC ",
         "(the 50 states and the District of Columbia are supported).", call. = FALSE)
  }
  as.list(STATE_TABLE[hit, ])
}
STATE <- resolve_state(Sys.getenv("STATE", unset = DEFAULT_STATE))

# ---- Analysis parameters ------------------------------------------------------
# The Monte Carlo sizes can be lowered for a fast trial build of a new state, either one by one
# (N_SIM, STAB_PERM, N_PERM environment variables) or together with QUICK=1 / `run_all.R --quick`.
# Whatever was used is written to the state's metadata.json, and the app labels quick builds.
env_int <- function(name, default) {
  v <- suppressWarnings(as.integer(Sys.getenv(name, unset = "")))
  if (is.na(v) || v < 1) default else v
}
QUICK  <- identical(Sys.getenv("QUICK"), "1")

YEARS  <- c(2012, 2017, 2022)  # ACS 5-year end years -> non-overlapping windows 2008-12, 2013-17, 2018-22
SEED   <- 42
N_SIM     <- env_int("N_SIM",     if (QUICK) 50L  else 500L)   # Monte Carlo draws for the margin-of-error stability analysis
STAB_PERM <- env_int("STAB_PERM", if (QUICK) 199L else 999L)   # permutations per draw inside the stability loop
N_PERM    <- env_int("N_PERM",    if (QUICK) 999L else 9999L)  # permutations for Moran's I inference
ALPHA  <- 0.05
Z90    <- 1.645                # ACS margins of error are published at the 90% confidence level

# Neighbour-based statistics need enough counties to mean anything. Below MIN_COUNTIES_SPATIAL
# (DC, Delaware, Hawaii, Rhode Island, Connecticut) the permutation distribution is too coarse to
# reach significance and 8-nearest-neighbour weights are not even defined, so only the values are
# exported. The regression models have up to 12 coefficients and are skipped below
# MIN_COUNTIES_MODELS.
MIN_COUNTIES_SPATIAL <- 10
MIN_COUNTIES_MODELS  <- 30

# Worker processes for the two slow, embarrassingly parallel steps (margin-of-error stability and
# bivariate LISA). Results are identical for any value, including 1 (see 02_spatial_structure.R).
N_CORES <- env_int("N_CORES", max(1L, min(4L, parallel::detectCores() - 1L), na.rm = TRUE))

# ---- ACS variables: detail tables (B/C-prefix) -------------------------------
# Pulled together via get_acs(variables = ACS_VARS); tidycensus hits the
# "detailed tables" endpoint for all of these in one call.
ACS_VARS <- c(
  pop            = "B01003_001",
  med_age        = "B01002_001",
  med_hh_income  = "B19013_001",
  med_home_value = "B25077_001",
  pov_total      = "B17001_001",
  pov_below      = "B17001_002",
  lf_civ         = "B23025_003",
  unemployed     = "B23025_005",
  edu_total      = "B15003_001",
  edu_ba         = "B15003_022",
  edu_ma         = "B15003_023",
  edu_prof       = "B15003_024",
  edu_phd        = "B15003_025",

  # -- Phase 1 additions (see Census Variable Catalog doc) --------------------
  gini           = "B19083_001",   # Gini index of income inequality (ready-made)

  # % 65 and over: sum the 65+ age/sex bins over total population (B01001)
  age_m65_66     = "B01001_020",
  age_m67_69     = "B01001_021",
  age_m70_74     = "B01001_022",
  age_m75_79     = "B01001_023",
  age_m80_84     = "B01001_024",
  age_m85p       = "B01001_025",
  age_f65_66     = "B01001_044",
  age_f67_69     = "B01001_045",
  age_f70_74     = "B01001_046",
  age_f75_79     = "B01001_047",
  age_f80_84     = "B01001_048",
  age_f85p       = "B01001_049",

  med_gross_rent = "B25064_001",   # median gross rent (ready-made)

  # % renters cost-burdened (30%+ of income on rent): B25070 bins
  rentburd_total = "B25070_001",
  rentburd_30_34 = "B25070_007",
  rentburd_35_39 = "B25070_008",
  rentburd_40_49 = "B25070_009",
  rentburd_50p   = "B25070_010",

  # % seasonal/recreational housing units
  vacant_total    = "B25002_001",
  vacant_seasonal = "B25004_006",

  # % mobile homes
  units_total  = "B25024_001",
  units_mobile = "B25024_010",

  # % zero-vehicle households
  veh_total = "B08201_001",
  veh_zero  = "B08201_002",

  # % worked from home
  commute_total = "B08301_001",
  commute_wfh   = "B08301_021",

  # % foreign-born
  foreign_total = "B05002_001",
  foreign_born  = "B05002_013",

  # % non-Hispanic Black
  race_total = "B03002_001",
  race_black = "B03002_004"
)

# ---- ACS variables: subject tables (S-prefix) --------------------------------
# Pre-computed percentages; pulled in a separate get_acs() call because the
# Census API's subject-table endpoint is distinct from the detailed-table one.
# NOTE: the variable ID for "percent uninsured" (S2701) is NOT stable across
# vintages -- it is column C03 in the 2012 ACS5 release and C05 from 2017
# onward. 01_data.R's subject_vars_for_year() picks the right one per window;
# this constant is intentionally not used directly in the pull.

# ---- ACS variables: data profile tables (DP-prefix) --------------------------
# Also pre-computed percentages, also a separate endpoint from detailed tables.
PROFILE_VARS <- c(
  pct_manuf = "DP03_0035P"   # percent of civilian employed 16+ in manufacturing
)

# ---- Indicators analysed ------------------------------------------------------
INDICATORS <- tibble::tibble(
  name    = c("poverty_rate", "unemp_rate", "ba_plus_rate", "med_hh_income", "med_age", "med_home_value",
              "gini_index", "pct_65_plus", "med_gross_rent", "pct_renters_cost_burdened",
              "pct_seasonal_units", "pct_mobile_homes", "pct_zero_vehicle", "pct_work_from_home",
              "pct_uninsured", "pct_manufacturing", "pct_foreign_born", "pct_black"),
  label   = c("Poverty rate", "Unemployment rate", "Bachelor's degree or higher (25+)",
              "Median household income ($)", "Median age (years)", "Median home value ($)",
              "Gini index of income inequality", "Population 65 and over (%)", "Median gross rent ($)",
              "Renters cost-burdened, 30%+ of income (%)", "Seasonal/recreational housing units (%)",
              "Mobile homes (%)", "Zero-vehicle households (%)", "Worked from home (%)",
              "Uninsured (%)", "Employed in manufacturing (%)", "Foreign-born (%)",
              "Non-Hispanic Black (%)"),
  is_rate = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE,
              FALSE, TRUE, FALSE, TRUE,
              TRUE, TRUE, TRUE, TRUE,
              TRUE, TRUE, TRUE, TRUE)
)

# ---- Folders: everything is kept per state --------------------------------------
#   data/derived/<ST>/      downloaded ACS estimates and county boundaries   (git-ignored)
#   outputs/<ST>/tables|figures/   full result tables and figures            (git-ignored)
#   app/data/<ST>/          the small files the web app reads                (tracked in git)
DIR_DERIVED <- file.path("data", "derived", STATE$abbr)
DIR_TABLES  <- file.path("outputs", STATE$abbr, "tables")
DIR_FIGURES <- file.path("outputs", STATE$abbr, "figures")
DIR_APP     <- file.path("app", "data", STATE$abbr)
derived_path <- function(f) file.path(DIR_DERIVED, f)
tab_path     <- function(f) file.path(DIR_TABLES, f)
fig_path     <- function(f) file.path(DIR_FIGURES, f)
app_path     <- function(f) file.path(DIR_APP, f)

# Called by the steps that write (01-03); reading the configuration alone creates nothing.
ensure_dirs <- function() {
  for (d in c(DIR_DERIVED, DIR_TABLES, DIR_FIGURES)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
