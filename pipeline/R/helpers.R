# helpers.R -- projection, spatial weights, local Moran classification, parallel and plotting helpers

CLUSTER_LEVELS <- c("High-High", "Low-Low", "High-Low", "Low-High", "Not significant")
CLUSTER_COLS   <- c("High-High" = "#b2182b", "Low-Low" = "#2166ac",
                    "High-Low" = "#ef8a62", "Low-High" = "#67a9cf",
                    "Not significant" = "grey90")

# Evidence-grade hierarchy: combines estimate reliability, FDR significance, and MOE stability.
GRADE_LEVELS <- c("Robust", "FDR-significant", "Nominal only", "No cluster", "Unreliable estimate")
GRADE_COLS   <- c(
  "Robust"              = "#b2182b",
  "FDR-significant"     = "#ef8a62",
  "Nominal only"        = "#fddbc7",
  "No cluster"          = "#f0f0f0",
  "Unreliable estimate" = "#d9d9d9"
)

# ---- Derived inputs written by 01_data.R -------------------------------------------------
.need_derived <- function(f) {
  p <- derived_path(f)
  if (!file.exists(p)) {
    stop("No downloaded data for ", STATE$name, " (", p, " is missing). Run pipeline/R/01_data.R ",
         "for this state first (needs CENSUS_API_KEY), or `Rscript pipeline/run_all.R ", STATE$abbr, "`.",
         call. = FALSE)
  }
  p
}
load_indicators <- function() readRDS(.need_derived("county_indicators.rds"))

# County boundaries: a named list with one sf layer per ACS window ("2012", "2017", "2022"),
# sorted by GEOID and projected to the state's own CRS. Most states have the same layer three
# times; attr(, "vintage") records the boundary-file year behind each window.
load_geoms <- function() readRDS(.need_derived("county_geometry.rds"))
geom_of    <- function(geoms, yr) geoms[[as.character(yr)]]

# "1 county", "254 counties" (for messages)
count_label <- function(n) paste(n, if (n == 1) "county" else "counties")

# What can be computed for this state (see MIN_COUNTIES_* in 00_config.R).
analysis_scope <- function(geoms) {
  n <- vapply(geoms, nrow, integer(1))
  n_latest <- unname(n[as.character(max(YEARS))])
  spatial  <- min(n) >= MIN_COUNTIES_SPATIAL
  list(n_by_year = n, n_latest = n_latest, spatial = spatial,
       models = spatial && n_latest >= MIN_COUNTIES_MODELS)
}

# ---- Projection ----------------------------------------------------------------------
# A projected CRS centred on the state itself (Lambert azimuthal equal-area, metres), so the same
# code serves every state without a table of State Plane zones. The centre is the mean of the
# boundary vertices taken on the sphere, which also behaves for Alaska, whose westernmost
# Aleutian islands lie across the 180th meridian.
state_crs <- function(geom_ll) {
  xy  <- sf::st_coordinates(sf::st_cast(sf::st_geometry(geom_ll), "MULTIPOLYGON"))[, 1:2, drop = FALSE]
  lam <- xy[, 1] * pi / 180
  phi <- xy[, 2] * pi / 180
  v   <- c(mean(cos(phi) * cos(lam)), mean(cos(phi) * sin(lam)), mean(sin(phi)))
  lon0 <- atan2(v[2], v[1]) * 180 / pi
  lat0 <- atan2(v[3], sqrt(v[1]^2 + v[2]^2)) * 180 / pi
  sf::st_crs(sprintf("+proj=laea +lat_0=%.3f +lon_0=%.3f +x_0=0 +y_0=0 +datum=NAD83 +units=m +no_defs",
                     lat0, lon0))
}

# ---- Spatial weights -------------------------------------------------------------------
# Queen-contiguity neighbours. A county that shares no boundary with any other county of the
# state (an island such as Nantucket MA, San Juan WA or Staten Island NY) is linked, in both
# directions, to the county whose boundary is nearest. Every county then has at least one
# neighbour, so no statistic has to be defined for a county without any. The links made are
# returned in attr(, "island_links") and are reported in the app.
build_queen_nb <- function(geom) {
  n  <- nrow(geom)
  nb <- suppressWarnings(poly2nb(geom, queen = TRUE))   # spdep warns about islands; handled here
  links <- tibble::tibble(GEOID = character(), linked_to = character())
  for (i in which(card(nb) == 0)) {
    others <- setdiff(seq_len(n), i)
    j <- others[sf::st_nearest_feature(geom[i, ], geom[others, ])]
    nb[[i]] <- as.integer(sort(setdiff(union(nb[[i]], j), 0L)))
    nb[[j]] <- as.integer(sort(setdiff(union(nb[[j]], i), 0L)))
    links <- dplyr::bind_rows(links, tibble::tibble(GEOID = geom$GEOID[i], linked_to = geom$GEOID[j]))
  }
  if (nrow(links)) attr(nb, "ncomp") <- NULL            # sub-graph summary cached by newer spdep is stale now
  attr(nb, "island_links") <- links
  nb
}

# Queen-contiguity, row-standardised weights
build_queen_lw <- function(geom) {
  nb2listw(build_queen_nb(geom), style = "W", zero.policy = TRUE)
}
island_links <- function(lw) attr(lw$neighbours, "island_links")

# k-nearest-neighbour weights from county centroids (used as a sensitivity check)
build_knn_lw <- function(geom, k = 5) {
  if (nrow(geom) <= k) stop("k-nearest-neighbour weights need more than k = ", k, " counties.")
  cc <- suppressWarnings(st_coordinates(st_centroid(st_geometry(geom))))
  nb <- knn2nb(knearneigh(cc, k = k))
  nb2listw(nb, style = "W")
}

# Higher-order queen weights at lag order k.
# nblag() returns a list where [[k]] contains ONLY k-th-order neighbours (those
# reached in exactly k steps but not in fewer).  This gives a proper spatial
# correlogram where each order band is non-overlapping with previous ones.
# Order 1 is the weights object itself (nblag() needs maxlag >= 2). Returns NULL when no county
# has a k-th-order neighbour, as happens in states only a few counties across.
build_higher_order_lw <- function(lw, k) {
  if (k == 1) return(lw)
  nb_k <- suppressWarnings(nblag(lw$neighbours, maxlag = k))[[k]]
  if (sum(card(nb_k)) == 0) return(NULL)
  nb2listw(nb_k, style = "W", zero.policy = TRUE)
}

# Weights restricted to the counties that have a value. The ACS suppresses some estimates in
# very small counties (a median rent where almost nobody rents, for example); those counties are
# left out of that one test and the weights are re-standardised over the rest. When nothing is
# missing the original object is returned untouched.
lw_for <- function(lw, ok) {
  if (all(ok)) lw else suppressWarnings(subset(lw, ok, zero.policy = TRUE))
}

# Can a test be run on x at all? (a handful of values that are not all the same)
testable <- function(x) {
  ok <- !is.na(x)
  sum(ok) >= 4 && stats::var(x[ok]) > 0
}

# ---- Margins of error -----------------------------------------------------------------
# Root-sum-of-squares margin of error for a sum of estimates (row-wise)
moe_rowsum <- function(...) sqrt(rowSums(cbind(...)^2))

# Margin of error of a controlled total. The Census Bureau controls some totals (total population
# above all) to its independent population and housing-unit estimates and publishes them without
# a margin of error: "*****" in the tables, NA in what tidycensus returns. Its guidance is that
# such an estimate has no sampling error and that the margin may be treated as zero
# (census.gov, "Notes on ACS Estimate and Annotation Values"). 01_data.R applies this to the
# denominators that are totals of this kind; without it the margin of every share of total
# population (65 and over, foreign-born, non-Hispanic Black) would come out missing for every
# county, and the stability check would then treat those estimates as exact.
moe_controlled <- function(est, moe) ifelse(is.na(moe) & !is.na(est), 0, moe)

# ACS reliability tier based on coefficient of variation.
# CV = (MOE / z) / |estimate|.  ACS convention: <12% reliable, 12-40% use with
# caution, >40% unreliable.  NA/Inf treated as undetermined.
cv_tier <- function(estimate, moe, z = Z90) {
  cv <- abs(moe / z / estimate)
  dplyr::case_when(
    is.na(cv) | is.infinite(cv) ~ "Undetermined",
    cv < 0.12                   ~ "Reliable",
    cv < 0.40                   ~ "Use with caution",
    TRUE                        ~ "Unreliable"
  )
}

# Moran scatterplot quadrant of each unit (sign of z and spatial lag of z)
quadrant <- function(x, lw) {
  z    <- as.numeric(scale(x))
  lagz <- lag.listw(lw, z, zero.policy = TRUE)
  dplyr::case_when(
    z >= 0 & lagz >= 0 ~ "High-High",
    z <  0 & lagz <  0 ~ "Low-Low",
    z >= 0 & lagz <  0 ~ "High-Low",
    TRUE               ~ "Low-High"
  )
}

# Put the rows computed for the counties with data (`ok`) back in full county order; the
# counties left out get NA statistics and the label "Not significant".
.expand_rows <- function(sub, ok) {
  out <- sub[rep(NA_integer_, length(ok)), ]
  out[ok, ] <- sub
  out$cluster_raw[!ok] <- "Not significant"
  out$cluster_fdr[!ok] <- "Not significant"
  out
}
.label <- function(p, q, alpha) {
  factor(ifelse(!is.na(p) & p < alpha, q, "Not significant"), levels = CLUSTER_LEVELS)
}
# The result for an indicator that cannot be tested at all (see testable()).
na_local_rows <- function(n) {
  ns <- factor(rep("Not significant", n), levels = CLUSTER_LEVELS)
  tibble::tibble(local_I = rep(NA_real_, n), p_value = NA_real_, p_fdr = NA_real_,
                 quadrant = NA_character_, cluster_raw = ns, cluster_fdr = ns)
}

# Local Moran's I with cluster labels.
#  method = "perm"     : conditional permutation p-values (headline results)
#  method = "analytic" : normal-theory p-values (fast; used inside Monte Carlo loops)
# Returns both unadjusted (cluster_raw) and FDR-adjusted (cluster_fdr) classifications.
# Counties with a missing value are excluded from the test (see lw_for) and returned as NA rows.
classify_local <- function(x, lw, method = c("perm", "analytic"), nsim = N_PERM, alpha = ALPHA) {
  method <- match.arg(method)
  ok <- !is.na(x)
  if (!all(ok)) {
    return(.expand_rows(classify_local(x[ok], lw_for(lw, ok), method = method, nsim = nsim, alpha = alpha), ok))
  }
  if (method == "perm") {
    res <- localmoran_perm(x, lw, nsim = nsim, zero.policy = TRUE, iseed = SEED)
    sim_col <- grep("Sim", colnames(res))[1]
    if (is.na(sim_col)) stop("Could not find the simulated p-value column in localmoran_perm output.")
    p <- as.numeric(res[, sim_col])
  } else {
    res <- localmoran(x, lw, zero.policy = TRUE)
    p   <- as.numeric(res[, 5])  # two-sided p-value
  }
  q     <- quadrant(x, lw)
  p_adj <- p.adjust(p, method = "fdr")
  tibble::tibble(
    local_I     = as.numeric(res[, 1]),
    p_value     = p,
    p_fdr       = p_adj,
    quadrant    = q,
    cluster_raw = .label(p,     q, alpha),
    cluster_fdr = .label(p_adj, q, alpha)
  )
}

# Bivariate local Moran's I: a county's value of x against its NEIGHBOURS' average of y
# (localmoran_bv, spdep >= 1.2-1). Same output columns and missing-value handling as
# classify_local().
bivariate_local <- function(x, y, lw, nsim = N_PERM, alpha = ALPHA) {
  ok <- !is.na(x) & !is.na(y)
  if (!all(ok)) {
    return(.expand_rows(bivariate_local(x[ok], y[ok], lw_for(lw, ok), nsim = nsim, alpha = alpha), ok))
  }
  # localmoran_bv cannot take a county whose neighbours all dropped out above; leave it out too
  has_nb <- card(lw$neighbours) > 0
  if (!all(has_nb)) {
    return(.expand_rows(bivariate_local(x[has_nb], y[has_nb], lw_for(lw, has_nb), nsim = nsim, alpha = alpha), has_nb))
  }
  # zero.policy became an argument of localmoran_bv only in later spdep releases
  extra <- if ("zero.policy" %in% names(formals(localmoran_bv))) list(zero.policy = TRUE) else list()
  res   <- do.call(localmoran_bv, c(list(x, y, lw, nsim = nsim, iseed = SEED), extra))
  p_col <- grep("Pr\\(z", colnames(res), value = TRUE)[1]
  p     <- as.numeric(res[, p_col])
  p_adj <- p.adjust(p, method = "fdr")
  zx    <- as.numeric(scale(x))
  lagzy <- lag.listw(lw, as.numeric(scale(y)), zero.policy = TRUE)
  q <- dplyr::case_when(
    zx >= 0 & lagzy >= 0 ~ "High-High",
    zx <  0 & lagzy <  0 ~ "Low-Low",
    zx >= 0 & lagzy <  0 ~ "High-Low",
    TRUE                 ~ "Low-High"
  )
  tibble::tibble(
    local_I     = as.numeric(res[, 1]),
    p_value     = p,
    p_fdr       = p_adj,
    quadrant    = q,
    cluster_raw = .label(p,     q, alpha),
    cluster_fdr = .label(p_adj, q, alpha)
  )
}

# Pull one indicator column for a given year in the same order as the geometry
get_x <- function(ind, geom, yr, v) {
  d <- ind[ind$year == yr, ]
  d[match(geom$GEOID, d$GEOID), ][[v]]
}

# ---- Margin-of-error stability: one indicator, one ACS window ------------------------------
# Every county's value is redrawn N_SIM times from Normal(estimate, se^2), local Moran's I is
# recomputed on each draw with STAB_PERM conditional permutations, and the function reports how
# often each county keeps its nominal cluster label.
#
# Random numbers. classify_local(method = "perm") reseeds the generator on every call
# (localmoran_perm's iseed), so in a plain sequential run the first indicator of a window draws
# from set.seed(SEED) and every later one from the state the previous indicator's last
# permutation test left behind. `rng` reproduces exactly that when the runs are spread over
# worker processes, so the numbers do not depend on how the work is scheduled:
#   "asis"   use the generator as it stands (sequential execution)
#   "seed"   set.seed(SEED) first
#   "after"  first bring the generator to the state a permutation test on `prime_lw` leaves
leave_rng_after_perm <- function(lw, nsim = STAB_PERM) {
  invisible(localmoran_perm(as.numeric(seq_along(lw$neighbours)), lw, nsim = nsim,
                            zero.policy = TRUE, iseed = SEED))
}
# "after" relies on a permutation test using the same amount of randomness whatever the data are.
# That holds for spdep's localmoran_perm; this checks it on the installed version, and the
# pipeline falls back to one core if it ever stops being true.
rng_use_is_data_independent <- function(lw) {
  n <- length(lw$neighbours)
  state_after <- function(x) {
    localmoran_perm(x, lw, nsim = 19, zero.policy = TRUE, iseed = SEED)
    get(".Random.seed", envir = globalenv())
  }
  identical(state_after(as.numeric(seq_len(n))), state_after(cos(seq_len(n))^3 * 1e4))
}
stability_run <- function(E, se, is_rate, lw, base_raw, rng = c("asis", "seed", "after"), prime_lw = NULL) {
  rng <- match.arg(rng)
  if (rng == "seed")  set.seed(SEED)
  if (rng == "after") leave_rng_after_perm(prime_lw)

  n      <- length(E)
  ok     <- !is.na(E)
  n_ok   <- sum(ok)
  lw_use <- lw_for(lw, ok)

  # Draw ALL resampled datasets up front: the permutation test below reseeds the generator, which
  # would otherwise make every draw identical.
  draws <- matrix(rnorm(n_ok * N_SIM, mean = E[ok], sd = se[ok]), nrow = n_ok, ncol = N_SIM)
  if (is_rate) draws <- pmin(pmax(draws, 0), 1)

  sim_class <- matrix(NA_character_, n_ok, N_SIM)
  sim_p     <- matrix(NA_real_, n_ok, N_SIM)
  sim_I     <- numeric(N_SIM)
  for (s in seq_len(N_SIM)) {
    xs  <- draws[, s]
    res <- classify_local(xs, lw_use, method = "perm", nsim = STAB_PERM)
    sim_class[, s] <- as.character(res$cluster_raw)
    sim_p[, s]     <- res$p_value
    sim_I[s] <- moran(xs, lw_use, n_ok, Szero(lw_use), zero.policy = TRUE)$I
  }
  full <- function(v) { out <- rep(NA_real_, n); out[ok] <- v; out }
  list(
    share_draws_same_raw_class  = full(rowMeans(sim_class == matrix(base_raw[ok], n_ok, N_SIM))),
    share_draws_raw_significant = full(rowMeans(sim_class != "Not significant")),
    median_perm_p     = full(apply(sim_p, 1, median)),
    moran_I_point     = moran(E[ok], lw_use, n_ok, Szero(lw_use), zero.policy = TRUE)$I,
    moran_I_sim_mean  = mean(sim_I),
    moran_I_sim_p05   = unname(quantile(sim_I, 0.05)),
    moran_I_sim_p95   = unname(quantile(sim_I, 0.95))
  )
}
# The same, taking its arguments as one list (the form the worker processes are handed).
stability_task <- function(task) {
  stability_run(task$E, task$se, task$is_rate, task$lw, task$base_raw, rng = task$rng, prime_lw = task$prime_lw)
}
bivariate_task <- function(task) bivariate_local(task$x, task$y, task$lw)

# ---- Optional worker processes ---------------------------------------------------------
# start_workers() returns a cluster of N_CORES R processes that have sourced the same
# configuration and helpers for the same state, or NULL when N_CORES is 1 or the processes
# cannot be started (the pipeline then simply runs on one core).
.worker_setup <- function(wd, env) {       # runs inside each worker process
  setwd(wd)
  do.call(Sys.setenv, lapply(env, as.character))
  source("pipeline/R/00_config.R")
  source("pipeline/R/helpers.R")
  c(STATE$abbr, N_SIM, STAB_PERM, N_PERM, SEED)
}
start_workers <- function(n = N_CORES) {
  if (n <= 1) return(NULL)
  cl <- tryCatch(parallel::makeCluster(n), error = function(e) {
    message("Could not start ", n, " worker processes (", conditionMessage(e), "); continuing on one core.")
    NULL
  })
  if (is.null(cl)) return(NULL)
  settings <- list(STATE = STATE$abbr, N_SIM = N_SIM, STAB_PERM = STAB_PERM, N_PERM = N_PERM)
  ready <- tryCatch(parallel::clusterCall(cl, .worker_setup, getwd(), settings), error = function(e) e)
  expected <- as.character(c(STATE$abbr, N_SIM, STAB_PERM, N_PERM, SEED))
  if (inherits(ready, "error") || !all(vapply(ready, function(r) identical(as.character(r), expected), logical(1)))) {
    message("Worker processes could not be set up; continuing on one core.")
    stop_workers(cl)
    return(NULL)
  }
  message("Using ", n, " worker processes.")
  cl
}
stop_workers <- function(cl) {
  if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE)
  invisible(NULL)
}
# lapply() over the worker processes when there are any, in the order of X either way.
par_lapply <- function(cl, X, fun) {
  if (is.null(cl)) lapply(X, fun) else parallel::clusterApplyLB(cl, X, fun)
}

theme_map <- function() {
  theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "right")
}
