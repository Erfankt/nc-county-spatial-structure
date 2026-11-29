# Unit tests for the spatial helpers, using a synthetic 8 x 8 grid of counties (no network, no API key).
# testthat runs from tests/testthat/, so move to the repository root for the sourced scripts.

withr::local_dir(normalizePath(file.path(testthat::test_path(), "..", "..")))
source("pipeline/R/00_config.R")
source("pipeline/R/helpers.R")

make_grid <- function(n = 8) {
  g <- st_make_grid(st_bbox(c(xmin = 0, ymin = 0, xmax = n, ymax = n)), n = c(n, n))
  st_sf(GEOID = sprintf("%03d", seq_along(g)), geometry = g)
}

test_that("queen contiguity gives 3 / 5 / 8 neighbours for corner / edge / interior cells", {
  geom <- make_grid()
  lw <- build_queen_lw(geom)
  card_n <- card(lw$neighbours)
  expect_equal(sort(unique(card_n)), c(3, 5, 8))
  expect_equal(sum(card_n == 3), 4)          # four corners
  expect_equal(sum(card_n == 5), 4 * 6)      # edges excluding corners
  expect_equal(sum(card_n == 8), 6 * 6)      # interior
  # row-standardised weights sum to one per row
  expect_true(all(abs(sapply(lw$weights, sum) - 1) < 1e-12))
})

test_that("kNN weights give every unit exactly k neighbours", {
  lw <- build_knn_lw(make_grid(), k = 5)
  expect_true(all(card(lw$neighbours) == 5))
})

test_that("quadrant labels follow the sign of the value and of its spatial lag", {
  geom <- make_grid(); lw <- build_queen_lw(geom)
  x <- rep(0, 64); x[geom$GEOID %in% sprintf("%03d", c(1:3, 9:11, 17:19))] <- 10  # 3x3 high block
  q <- quadrant(x + seq(0, 0.01, length.out = 64), lw)
  expect_true(all(q %in% c("High-High", "Low-Low", "High-Low", "Low-High")))
  expect_equal(q[10], "High-High")           # centre of the high block
  expect_equal(q[64], "Low-Low")             # far corner
})

test_that("a planted hot spot is detected as High-High and noise alone is not", {
  geom <- make_grid(); lw <- build_queen_lw(geom)
  set.seed(1)
  x <- rnorm(64, 0, 0.2)
  block <- geom$GEOID %in% sprintf("%03d", c(1:3, 9:11, 17:19))
  x[block] <- x[block] + 3
  res <- classify_local(x, lw, method = "analytic")
  expect_equal(as.character(res$cluster_fdr[10]), "High-High")

  set.seed(2)
  noise <- rnorm(64)
  res0 <- classify_local(noise, lw, method = "analytic")
  expect_lte(sum(res0$cluster_fdr != "Not significant"), 2)   # FDR controls false positives
})

test_that("classify_local returns well-formed output (permutation method)", {
  geom <- make_grid(); lw <- build_queen_lw(geom)
  set.seed(3)
  x <- as.numeric(scale(st_coordinates(st_centroid(st_geometry(geom)))[, 1])) + rnorm(64, 0, 0.3)  # smooth gradient
  res <- classify_local(x, lw, method = "perm", nsim = 499)
  expect_equal(nrow(res), 64)
  expect_true(all(res$p_value >= 0 & res$p_value <= 1))
  expect_true(all(res$p_fdr >= res$p_value - 1e-12))          # FDR-adjusted p never smaller than raw p
  expect_equal(levels(res$cluster_fdr), CLUSTER_LEVELS)
  # counties flagged after FDR are always flagged before adjustment
  expect_true(all(res$cluster_raw[res$cluster_fdr != "Not significant"] != "Not significant"))
})

test_that("global Moran's I is high for a smooth gradient and near zero for noise", {
  geom <- make_grid(); lw <- build_queen_lw(geom)
  grad <- st_coordinates(st_centroid(st_geometry(geom)))[, 1]
  expect_gt(moran(grad, lw, 64, Szero(lw))$I, 0.8)
  set.seed(4)
  expect_lt(abs(moran(rnorm(64), lw, 64, Szero(lw))$I), 0.3)
})

# ---- Multi-state helpers -------------------------------------------------------------------

test_that("states are resolved from abbreviation, FIPS code or name", {
  expect_equal(resolve_state("tx")$abbr, "TX")
  expect_equal(resolve_state("48")$name, "Texas")
  expect_equal(resolve_state("north carolina")$fips, "37")
  expect_equal(resolve_state(" DC ")$name, "District of Columbia")
  expect_error(resolve_state("PR"), "Unknown state")
  expect_equal(nrow(STATE_TABLE), 51)
  expect_equal(anyDuplicated(STATE_TABLE$abbr), 0)
  expect_equal(anyDuplicated(STATE_TABLE$fips), 0)
})

test_that("the state projection is centred on the state, also across the 180th meridian", {
  box <- function(x0, y0, x1, y1) st_polygon(list(rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0))))
  nc  <- st_sf(GEOID = "1", geometry = st_sfc(box(-84.3, 33.8, -75.5, 36.6), crs = 4269))
  crs <- state_crs(nc)
  expect_match(crs$proj4string, "proj=laea")
  centre <- st_transform(st_sfc(st_point(c(0, 0)), crs = crs), 4269)[[1]]   # the mean of the boundary vertices
  expect_true(centre[1] > -82 && centre[1] < -78)
  expect_true(centre[2] > 34.5 && centre[2] < 36)
  # Alaska-like: one part east of the meridian (positive longitudes), one part west of it
  ak <- st_sf(GEOID = c("1", "2"),
              geometry = st_sfc(box(-170, 55, -140, 70), box(172, 51, 179.9, 53), crs = 4269))
  centre <- st_transform(st_sfc(st_point(c(0, 0)), crs = state_crs(ak)), 4269)[[1]]
  expect_lt(centre[1], -140)                    # not dragged towards Greenwich by the +172..+180 vertices
  expect_gt(centre[1], -180)
  # a mix of POLYGON and MULTIPOLYGON geometries is fine
  mixed <- st_sf(GEOID = c("1", "2"), geometry = st_sfc(box(0, 0, 1, 1), st_multipolygon(list(list(rbind(c(1, 0), c(2, 0), c(2, 1), c(1, 1), c(1, 0))))), crs = 4269))
  expect_s3_class(state_crs(mixed), "crs")
})

test_that("an island county is linked to its nearest county, in both directions", {
  geom   <- make_grid(4)                                                   # 16 cells, GEOID 001..016
  island <- st_sf(GEOID = "900", geometry = st_sfc(st_polygon(list(rbind(c(5, 0.2), c(6, 0.2), c(6, 0.8), c(5, 0.8), c(5, 0.2))))))
  far    <- st_sf(GEOID = "901", geometry = st_sfc(st_polygon(list(rbind(c(8, 0.2), c(9, 0.2), c(9, 0.8), c(8, 0.8), c(8, 0.2))))))
  g  <- rbind(geom, island, far)
  nb <- build_queen_nb(g)
  expect_true(all(card(nb) > 0))                                           # nobody is left without a neighbour
  expect_true(is.symmetric.nb(nb, verbose = FALSE))
  links <- attr(nb, "island_links")
  expect_equal(sort(links$GEOID), c("900", "901"))
  expect_equal(links$linked_to[links$GEOID == "900"], "004")               # the grid cell facing the island
  expect_equal(links$linked_to[links$GEOID == "901"], "900")               # the first island is nearer than the grid
  expect_true(17L %in% nb[[4]])                                            # ... and the grid cell knows about it
  expect_equal(sort(nb[[17]]), c(4L, 18L))
  expect_equal(nb[[18]], 17L)
  lw <- build_queen_lw(g)
  expect_equal(nrow(island_links(lw)), 2)
  expect_true(all(abs(sapply(lw$weights, sum) - 1) < 1e-12))
  # a state without islands is untouched
  expect_equal(nrow(attr(build_queen_nb(geom), "island_links")), 0)
})

test_that("higher-order weights: order 1 is the weights themselves, a missing order is NULL", {
  lw <- build_queen_lw(make_grid(3))                                       # 3 x 3: nothing is 3 steps away
  expect_identical(build_higher_order_lw(lw, 1), lw)
  second <- card(build_higher_order_lw(lw, 2)$neighbours)
  expect_equal(second[5], 0)                                               # the centre cell touches all the others
  expect_true(all(second[-5] > 0))
  expect_null(build_higher_order_lw(lw, 3))
})

test_that("counties without an estimate are left out of the tests and come back as NA rows", {
  geom <- make_grid(); lw <- build_queen_lw(geom)
  set.seed(5)
  x <- as.numeric(scale(st_coordinates(st_centroid(st_geometry(geom)))[, 1])) + rnorm(64, 0, 0.3)
  full <- classify_local(x, lw, method = "perm", nsim = 199)
  x_na <- x; x_na[c(1, 20, 64)] <- NA
  res  <- classify_local(x_na, lw, method = "perm", nsim = 199)
  expect_equal(nrow(res), 64)
  expect_true(all(is.na(res$p_value[c(1, 20, 64)])))
  expect_true(all(res$cluster_raw[c(1, 20, 64)] == "Not significant"))
  expect_true(all(!is.na(res$p_value[-c(1, 20, 64)])))
  expect_equal(levels(res$cluster_fdr), CLUSTER_LEVELS)
  expect_equal(classify_local(x, lw, method = "perm", nsim = 199), full)   # nothing missing: unchanged path
  expect_true(testable(x_na)); expect_false(testable(rep(1, 64))); expect_false(testable(c(1, 2, NA, NA)))

  y <- rev(x); y[c(2, 3)] <- NA
  bv <- bivariate_local(x_na, y, lw, nsim = 199)
  expect_equal(nrow(bv), 64)
  expect_true(all(is.na(bv$p_value[c(1, 2, 3, 20, 64)])))
  expect_true(all(bv$cluster_fdr[c(1, 2, 3, 20, 64)] == "Not significant"))
  expect_true(all(bv$p_fdr[-c(1, 2, 3, 20, 64)] >= bv$p_value[-c(1, 2, 3, 20, 64)] - 1e-12))
  # a county whose only neighbours have no data is dropped from the bivariate test as well
  x_corner <- x; x_corner[c(2, 9, 10)] <- NA                                # all three neighbours of corner cell 1
  bv2 <- bivariate_local(x_corner, rev(x), lw, nsim = 99)
  expect_true(is.na(bv2$p_value[1]) && bv2$cluster_raw[1] == "Not significant")
})

test_that("stability runs give the same numbers whether chained on one core or scheduled separately", {
  old <- c(N_SIM = N_SIM, STAB_PERM = STAB_PERM)
  N_SIM <<- 6L; STAB_PERM <<- 49L
  on.exit({ N_SIM <<- old[["N_SIM"]]; STAB_PERM <<- old[["STAB_PERM"]] })
  geom <- make_grid(6); lw <- build_queen_lw(geom); n <- 36
  set.seed(9)
  E1 <- runif(n); E2 <- runif(n); E2[5] <- NA; E3 <- runif(n)               # the second indicator has a missing county
  se <- rep(0.05, n); base <- rep("Not significant", n)
  expect_true(rng_use_is_data_independent(lw))

  # one core: the first run seeds the generator, the next ones carry on from where it is left
  a1 <- stability_run(E1, se, TRUE, lw, base, rng = "seed")
  a2 <- stability_run(E2, se, TRUE, lw, base, rng = "asis")
  a3 <- stability_run(E3, se, TRUE, lw, base, rng = "asis")
  end_state <- .Random.seed

  # scheduled independently, in any order: each run is told which state to start from
  set.seed(123)
  b3 <- stability_run(E3, se, TRUE, lw, base, rng = "after", prime_lw = lw_for(lw, !is.na(E2)))
  b2 <- stability_run(E2, se, TRUE, lw, base, rng = "after", prime_lw = lw)
  b1 <- stability_run(E1, se, TRUE, lw, base, rng = "seed")
  expect_equal(b1, a1); expect_equal(b2, a2); expect_equal(b3, a3)
  leave_rng_after_perm(lw)
  expect_identical(.Random.seed, end_state)

  expect_true(is.na(a2$share_draws_same_raw_class[5]))                      # the county without an estimate
  expect_true(all(a2$share_draws_same_raw_class[-5] >= 0 & a2$share_draws_same_raw_class[-5] <= 1))
})

test_that("what is computed depends on the number of counties", {
  layers <- function(n) { g <- make_grid(8)[seq_len(n), ]; list("2012" = g, "2017" = g, "2022" = g) }
  expect_false(analysis_scope(layers(MIN_COUNTIES_SPATIAL - 1))$spatial)
  s <- analysis_scope(layers(MIN_COUNTIES_SPATIAL))
  expect_true(s$spatial); expect_false(s$models)
  expect_true(analysis_scope(layers(MIN_COUNTIES_MODELS))$models)
  expect_equal(analysis_scope(layers(12))$n_latest, 12)
})

test_that("a controlled total enters with a margin of zero, a published margin is kept", {
  est <- c(1000, 2000, NA, 500)
  moe <- c(NA, 150, NA, 0)
  # no margin published for an estimate that exists: a controlled total, no sampling error
  expect_equal(moe_controlled(est, moe), c(0, 150, NA, 0))
  # a share of a controlled total then has the margin of its numerator alone: MOE(num) / total
  num <- 100; moe_num <- 20; total <- 1000
  prop <- num / total
  expect_equal(sqrt(moe_num^2 - prop^2 * moe_controlled(total, NA)^2) / total, moe_num / total)
  expect_equal(moe_rowsum(c(3, 0), c(4, 5)), c(5, 5))
  expect_equal(count_label(1), "1 county"); expect_equal(count_label(254), "254 counties")
})
