# 01_data.R -- pull ACS 5-year county data for one state (with margins of error) for several years
# Output: data/derived/<ST>/county_indicators.rds / .csv, data/derived/<ST>/county_geometry.rds
#
# The state comes from the STATE environment variable (see 00_config.R).

source("pipeline/R/00_config.R")
source("pipeline/R/helpers.R")
ensure_dirs()

# Only the download step needs the Census packages and an API key, so steps 02-04 run offline.
suppressPackageStartupMessages({ library(tidycensus); library(tigris) })
options(tigris_use_cache = TRUE)

# ---- Census API key: read from the environment, never hard-code it ----------
# One-time setup in R:  usethis::edit_r_environ()  and add the line:  CENSUS_API_KEY=your_key
# (Free key: https://api.census.gov/data/key_signup.html)
key <- Sys.getenv("CENSUS_API_KEY")
if (identical(key, "")) {
  stop("CENSUS_API_KEY is not set. Add it to ~/.Renviron (usethis::edit_r_environ()) and restart R.")
}
census_api_key(key)

message("=== ", STATE$name, " (", STATE$abbr, "): downloading ACS 5-year estimates ===")

# The Census API now and then answers a valid request with a temporary server error ("There was an
# error while running your query"). Try each request up to three times before giving up.
get_acs_retry <- function(..., tries = 3) {
  for (i in seq_len(tries)) {
    res <- tryCatch(get_acs(...), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (i < tries) {
      message("   Census API error (", conditionMessage(res), "); trying again in ", 5 * i, " s ...")
      Sys.sleep(5 * i)
    }
  }
  stop(res)
}

# Detail tables (B/C-prefix) -- one endpoint, pulled together as before.
pull_year_detail <- function(yr) {
  message("Downloading ACS 5-year ", yr, " (detail tables) ...")
  get_acs_retry(
    geography = "county", state = STATE$abbr, variables = ACS_VARS,
    year = yr, survey = "acs5", output = "wide"
  ) %>% mutate(year = yr)
}

# Subject tables (S-prefix) -- separate Census API endpoint from detail tables.
# NOTE: the Census Bureau redesigned S2701 between the 2012 and 2017 ACS5
# vintages. "Percent Uninsured" lives at column C03 in 2012 but moved to
# column C05 from 2017 onward (verified against the live API for all three
# windows this app uses). Pick the right variable ID per year rather than
# assuming SUBJECT_VARS is stable across vintages.
subject_vars_for_year <- function(yr) {
  uninsured_col <- if (yr <= 2012) "S2701_C03_001" else "S2701_C05_001"
  c(pct_uninsured = uninsured_col)
}

pull_year_subject <- function(yr) {
  message("Downloading ACS 5-year ", yr, " (subject tables) ...")
  get_acs_retry(
    geography = "county", state = STATE$abbr, variables = subject_vars_for_year(yr),
    year = yr, survey = "acs5", output = "wide"
  ) %>% select(-NAME) %>% mutate(year = yr)
}

# Data profile tables (DP-prefix) -- also a separate endpoint.
pull_year_profile <- function(yr) {
  message("Downloading ACS 5-year ", yr, " (profile tables) ...")
  get_acs_retry(
    geography = "county", state = STATE$abbr, variables = PROFILE_VARS,
    year = yr, survey = "acs5", output = "wide"
  ) %>% select(-NAME) %>% mutate(year = yr)
}

raw_detail  <- map_dfr(YEARS, pull_year_detail)
raw_subject <- map_dfr(YEARS, pull_year_subject)
raw_profile <- map_dfr(YEARS, pull_year_profile)

raw <- raw_detail %>%
  left_join(raw_subject, by = c("GEOID", "year")) %>%
  left_join(raw_profile, by = c("GEOID", "year"))

# Margins of error of the derived shares: moe_prop() is tidycensus's implementation of the Census
# Bureau's formula; moe_rowsum() and moe_controlled() are in helpers.R. A total that the Bureau
# publishes without a margin of error because it is a controlled estimate (county population)
# enters as a denominator with a margin of zero.
ind <- raw %>%
  transmute(
    GEOID, NAME, year,
    pop = popE, pop_moe = popM,

    poverty_rate     = pov_belowE / pov_totalE,
    poverty_rate_moe = moe_prop(pov_belowE, pov_totalE, pov_belowM, pov_totalM),

    unemp_rate     = unemployedE / lf_civE,
    unemp_rate_moe = moe_prop(unemployedE, lf_civE, unemployedM, lf_civM),

    ba_plus_rate = (edu_baE + edu_maE + edu_profE + edu_phdE) / edu_totalE,
    ba_plus_rate_moe = moe_prop(
      edu_baE + edu_maE + edu_profE + edu_phdE, edu_totalE,
      moe_rowsum(edu_baM, edu_maM, edu_profM, edu_phdM), edu_totalM
    ),

    med_hh_income = med_hh_incomeE, med_hh_income_moe = med_hh_incomeM,
    med_age       = med_ageE,       med_age_moe       = med_ageM,
    med_home_value = med_home_valueE, med_home_value_moe = med_home_valueM,

    # -- Phase 1 additions (see Census Variable Catalog doc) --------------------
    gini_index = giniE, gini_index_moe = giniM,

    pct_65_plus = (age_m65_66E + age_m67_69E + age_m70_74E + age_m75_79E + age_m80_84E + age_m85pE +
                   age_f65_66E + age_f67_69E + age_f70_74E + age_f75_79E + age_f80_84E + age_f85pE) / popE,
    pct_65_plus_moe = moe_prop(
      age_m65_66E + age_m67_69E + age_m70_74E + age_m75_79E + age_m80_84E + age_m85pE +
        age_f65_66E + age_f67_69E + age_f70_74E + age_f75_79E + age_f80_84E + age_f85pE,
      popE,
      moe_rowsum(age_m65_66M, age_m67_69M, age_m70_74M, age_m75_79M, age_m80_84M, age_m85pM,
                 age_f65_66M, age_f67_69M, age_f70_74M, age_f75_79M, age_f80_84M, age_f85pM),
      moe_controlled(popE, popM)
    ),

    med_gross_rent = med_gross_rentE, med_gross_rent_moe = med_gross_rentM,

    pct_renters_cost_burdened = (rentburd_30_34E + rentburd_35_39E + rentburd_40_49E + rentburd_50pE) / rentburd_totalE,
    pct_renters_cost_burdened_moe = moe_prop(
      rentburd_30_34E + rentburd_35_39E + rentburd_40_49E + rentburd_50pE, rentburd_totalE,
      moe_rowsum(rentburd_30_34M, rentburd_35_39M, rentburd_40_49M, rentburd_50pM), rentburd_totalM
    ),

    pct_seasonal_units = vacant_seasonalE / vacant_totalE,
    pct_seasonal_units_moe = moe_prop(vacant_seasonalE, vacant_totalE, vacant_seasonalM,
                                      moe_controlled(vacant_totalE, vacant_totalM)),

    pct_mobile_homes = units_mobileE / units_totalE,
    pct_mobile_homes_moe = moe_prop(units_mobileE, units_totalE, units_mobileM,
                                    moe_controlled(units_totalE, units_totalM)),

    pct_zero_vehicle = veh_zeroE / veh_totalE,
    pct_zero_vehicle_moe = moe_prop(veh_zeroE, veh_totalE, veh_zeroM, veh_totalM),

    pct_work_from_home = commute_wfhE / commute_totalE,
    pct_work_from_home_moe = moe_prop(commute_wfhE, commute_totalE, commute_wfhM, commute_totalM),

    # S2701/DP03 percent variables arrive on a 0-100 scale; the app expects 0-1 fractions.
    pct_uninsured = pct_uninsuredE / 100, pct_uninsured_moe = pct_uninsuredM / 100,
    pct_manufacturing = pct_manufE / 100, pct_manufacturing_moe = pct_manufM / 100,

    pct_foreign_born = foreign_bornE / foreign_totalE,
    pct_foreign_born_moe = moe_prop(foreign_bornE, foreign_totalE, foreign_bornM,
                                    moe_controlled(foreign_totalE, foreign_totalM)),

    pct_black = race_blackE / race_totalE,
    pct_black_moe = moe_prop(race_blackE, race_totalE, race_blackM,
                             moe_controlled(race_totalE, race_totalM))
  ) %>%
  # A share with an empty denominator (no renters at all, say) is 0/0: record it as missing.
  mutate(across(where(is.numeric), ~ ifelse(is.finite(.x), .x, NA_real_)))

# ---- County boundaries --------------------------------------------------------------------
# Cartographic boundary files (1:500,000). ACS estimates for a window are tabulated for the
# counties and county-equivalents that existed at the end of that window, and a few states
# changed theirs between the windows used here: Connecticut's nine planning regions replaced
# its eight counties in the 2022 data; Alaska split the Valdez-Cordova Census Area in 2019 and
# recoded Wade Hampton (now Kusilvak) in 2015; Shannon County, SD became Oglala Lakota County
# in 2015; Bedford city, VA was absorbed by Bedford County in 2013. So:
#   * every window whose county list equals the latest one is analysed on the latest boundary
#     file -- in most states that is all three windows;
#   * a window with a different county list is analysed on the boundary file of its own vintage.
# The Census Bureau dates boundaries at January 1 of the reference year. Cartographic boundary
# county files exist for 2013 onward, and no county changed during 2012, so the 2013 file
# serves the 2008-2012 window.
CB_FIRST_YEAR <- 2013
geom_vintage  <- function(yr) max(yr, CB_FIRST_YEAR)

cb_cache <- list()
load_cb <- function(vintage) {
  k <- as.character(vintage)
  if (is.null(cb_cache[[k]])) {
    message("Downloading county boundaries (cartographic boundary file, ", vintage, ") ...")
    cb_cache[[k]] <<- counties(state = STATE$abbr, cb = TRUE, year = vintage) %>%
      select(GEOID, NAME) %>%
      arrange(GEOID)
  }
  cb_cache[[k]]
}

latest_vintage <- geom_vintage(max(YEARS))
crs_state      <- state_crs(load_cb(latest_vintage))   # one projection for every window of the state

geoms   <- list()
vintage <- integer(0)
for (yr in YEARS) {
  ids <- sort(unique(ind$GEOID[ind$year == yr]))
  v   <- latest_vintage
  if (!setequal(ids, load_cb(v)$GEOID)) {
    own <- tryCatch(load_cb(geom_vintage(yr)), error = function(e) {
      warning(STATE$abbr, " ", yr, ": could not load the ", geom_vintage(yr), " boundary file (",
              conditionMessage(e), ").", call. = FALSE, immediate. = TRUE)
      NULL
    })
    if (!is.null(own)) v <- geom_vintage(yr)
  }
  g <- load_cb(v)
  if (!setequal(ids, g$GEOID)) {
    # Not expected. If a boundary file and the ACS county list still disagree (or the window's own
    # boundary file could not be loaded), analyse the counties present in both and say so.
    common <- intersect(ids, g$GEOID)
    if (!length(common)) {
      stop(STATE$name, " ", yr, ": the ", v, " boundary file and the ACS share no county codes.", call. = FALSE)
    }
    warning(STATE$abbr, " ", yr, ": the ", v, " boundary file and the ACS county list differ (",
            length(setdiff(ids, g$GEOID)), " ACS-only, ", length(setdiff(g$GEOID, ids)),
            " boundary-only); keeping the ", length(common), " counties present in both.",
            call. = FALSE, immediate. = TRUE)
    g   <- g[g$GEOID %in% common, ]
    ind <- ind[!(ind$year == yr & !(ind$GEOID %in% common)), ]
  }
  geoms[[as.character(yr)]] <- st_transform(g, crs_state)
  vintage[as.character(yr)] <- as.integer(v)
}
attr(geoms, "vintage") <- vintage

stopifnot(
  all(vapply(geoms, nrow, integer(1)) >= 1),
  all(vapply(YEARS, function(yr) setequal(geom_of(geoms, yr)$GEOID, ind$GEOID[ind$year == yr]), logical(1))),
  all(substr(ind$GEOID, 1, 2) == STATE$fips)
)
message(STATE$name, ": ", paste0(names(geoms), " = ", vapply(geoms, nrow, integer(1)), " counties (boundaries ",
                                 vintage, ")", collapse = "; "))

saveRDS(ind,   derived_path("county_indicators.rds"))
write_csv(ind, derived_path("county_indicators.csv"))
saveRDS(geoms, derived_path("county_geometry.rds"))
