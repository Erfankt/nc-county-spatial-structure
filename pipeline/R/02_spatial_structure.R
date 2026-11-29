# 02_spatial_structure.R
# Question: is there statistically defensible spatial structure in a state's county socioeconomic
# conditions, has it changed over time, and does it survive ACS sampling error?
#
#  A0. Estimate reliability: ACS coefficient-of-variation tiers
#  A.  Global Moran's I (permutation inference) by indicator and year
#  B.  Local Moran's I (LISA) with conditional-permutation p-values and FDR correction
#  C.  Cluster persistence across the three ACS windows
#  D.  Margin-of-error stability: re-draw each county estimate from its ACS sampling distribution
#      and measure how often each county keeps its cluster label and how much global I varies
#  D1. Evidence grade: synthesis of reliability tier, FDR significance, and MOE stability
#  E.  Sensitivity of global Moran's I to the spatial-weights definition
#  F.  Spatial correlogram: Moran's I by contiguity order (reach of the spatial pattern)
#  G.  Bivariate LISA: cross-indicator spatial association for every pair of indicators
#
# The state comes from the STATE environment variable (see 00_config.R). Each ACS window is
# analysed on the county boundaries it was tabulated for (see 01_data.R); in most states that is
# one and the same layer for all three windows.

source("pipeline/R/00_config.R")
source("pipeline/R/helpers.R")
ensure_dirs()

ind   <- load_indicators()
geoms <- load_geoms()
scope <- analysis_scope(geoms)
if (!scope$spatial) {
  stop(STATE$name, " has ", count_label(scope$n_latest), ", fewer than the ", MIN_COUNTIES_SPATIAL,
       " needed for neighbour-based statistics. `Rscript pipeline/run_all.R ", STATE$abbr,
       "` exports its values only.", call. = FALSE)
}
message("=== ", STATE$name, " (", STATE$abbr, "): spatial structure, ", count_label(scope$n_latest), " ===")

LATEST      <- max(YEARS)
lws         <- lapply(geoms, build_queen_lw)              # one weights object per ACS window
geom_latest <- geom_of(geoms, LATEST)
lw_latest   <- lws[[as.character(LATEST)]]
county_names <- map_dfr(YEARS, function(yr) {
  g <- geom_of(geoms, yr)
  tibble(year = yr, GEOID = g$GEOID, NAME = g$NAME)
})

message("Queen contiguity (", LATEST, "): ", length(lw_latest$neighbours), " counties, ",
        sum(card(lw_latest$neighbours) == 0), " isolates, mean neighbours = ",
        round(mean(card(lw_latest$neighbours)), 2))

# Island counties that had to be linked to their nearest county (see build_queen_nb)
islands <- map_dfr(YEARS, function(yr) {
  g <- geom_of(geoms, yr)
  island_links(lws[[as.character(yr)]]) %>%
    mutate(year = yr, NAME = g$NAME[match(GEOID, g$GEOID)],
           linked_to_NAME = g$NAME[match(linked_to, g$GEOID)]) %>%
    select(year, GEOID, NAME, linked_to, linked_to_NAME)
})
write_csv(islands, tab_path("island_links.csv"))
if (nrow(islands)) {
  il <- islands %>% filter(year == LATEST)
  message("Island counties linked to their nearest county: ",
          paste0(il$NAME, " -> ", il$linked_to_NAME, collapse = "; "))
}

# ---- A0. Estimate reliability: ACS coefficient-of-variation tiers ---------------
# CV = se / |estimate|, where se = MOE / 1.645 (ACS 90 % CI).
# Tiers follow the Census Bureau's own guidance:
#   Reliable        CV < 12 %
#   Use with caution  12 – 40 %
#   Unreliable      CV > 40 %
message("A0. Computing CV reliability tiers...")
cv_tbl <- expand_grid(year = YEARS, indicator = INDICATORS$name) %>%
  mutate(res = map2(year, indicator, function(yr, v) {
    g   <- geom_of(geoms, yr)
    d   <- ind[ind$year == yr, ]
    d   <- d[match(g$GEOID, d$GEOID), ]
    E   <- d[[v]]
    moe <- d[[paste0(v, "_moe")]]
    tibble(
      GEOID    = g$GEOID,
      NAME     = g$NAME,
      estimate = E,
      moe      = moe,
      cv_pct   = abs(moe / Z90 / E) * 100,
      cv_tier  = cv_tier(E, moe)
    )
  })) %>%
  unnest(res)
write_csv(cv_tbl, tab_path("cv_tiers.csv"))

# Summary: share of counties by tier per indicator/window
cv_summary <- cv_tbl %>%
  count(year, indicator, cv_tier) %>%
  group_by(year, indicator) %>%
  mutate(share = n / sum(n)) %>%
  ungroup() %>%
  left_join(INDICATORS %>% select(indicator = name, label), by = "indicator")
write_csv(cv_summary, tab_path("cv_tier_summary.csv"))
print(cv_summary %>% filter(cv_tier == "Unreliable") %>% arrange(year, indicator))

n_missing <- sum(is.na(cv_tbl$estimate))
if (n_missing) {
  message(n_missing, " county-window-indicator estimates are not published (suppressed by the ACS); ",
          "those counties are left out of the affected tests.")
}

# ---- A. Global Moran's I -------------------------------------------------------
message("A. Global Moran's I...")
set.seed(SEED)
global_tbl <- expand_grid(year = YEARS, indicator = INDICATORS$name) %>%
  mutate(res = map2(year, indicator, function(yr, v) {
    x  <- get_x(ind, geom_of(geoms, yr), yr, v)
    if (!testable(x)) return(tibble(moran_I = NA_real_, p_value = NA_real_))
    ok <- !is.na(x)
    mc <- moran.mc(x[ok], lw_for(lws[[as.character(yr)]], ok), nsim = N_PERM, zero.policy = TRUE)
    tibble(moran_I = unname(mc$statistic), p_value = mc$p.value)
  })) %>%
  unnest(res) %>%
  left_join(INDICATORS %>% select(indicator = name, label), by = "indicator")
write_csv(global_tbl, tab_path("global_moran_by_year.csv"))
print(global_tbl)

p_global <- ggplot(global_tbl %>% filter(!is.na(moran_I)),
                   aes(factor(year), moran_I, group = label, colour = label)) +
  geom_line(linewidth = 0.8) + geom_point(aes(shape = p_value < ALPHA), size = 2.5) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = paste0("p < ", ALPHA)) +
  labs(x = "ACS 5-year window (end year)", y = "Global Moran's I", colour = NULL,
       title = paste0("Spatial autocorrelation of ", STATE$name, " county indicators over time"),
       subtitle = paste0("Queen contiguity, ", N_PERM, " permutations")) +
  theme_minimal(base_size = 11)
ggsave(fig_path("global_moran_over_time.png"), p_global, width = 8, height = 5, dpi = 200)

# ---- B. Local Moran's I (permutation + FDR) ------------------------------------
message("B. Local Moran's I...")
set.seed(SEED)
local_tbl <- expand_grid(year = YEARS, indicator = INDICATORS$name) %>%
  mutate(res = map2(year, indicator, function(yr, v) {
    g   <- geom_of(geoms, yr)
    x   <- get_x(ind, g, yr, v)
    res <- if (testable(x)) classify_local(x, lws[[as.character(yr)]], method = "perm") else na_local_rows(length(x))
    res %>% mutate(GEOID = g$GEOID, value = x)
  })) %>%
  unnest(res) %>%
  left_join(county_names, by = c("year", "GEOID"))
write_csv(local_tbl, tab_path("local_moran_clusters_all_years.csv"))

cluster_counts <- local_tbl %>%
  count(year, indicator, cluster_raw, cluster_fdr) %>%
  arrange(indicator, year)
write_csv(cluster_counts, tab_path("local_moran_cluster_counts.csv"))

plot_cluster_map <- function(v, yr, col = "cluster_fdr", title_suffix = "FDR-adjusted") {
  lab <- INDICATORS$label[INDICATORS$name == v]
  d <- geom_of(geoms, yr) %>% left_join(local_tbl %>% filter(indicator == v, year == yr), by = c("GEOID", "NAME"))
  ggplot(d) +
    geom_sf(aes(fill = .data[[col]]), colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = CLUSTER_COLS, drop = FALSE, name = "Local Moran cluster") +
    labs(title = paste0(STATE$name, ": ", lab, " -- ", yr),
         subtitle = paste0("LISA clusters (", title_suffix, ", p < ", ALPHA, ")")) +
    theme_map()
}
for (v in INDICATORS$name) {
  ggsave(fig_path(sprintf("lisa_%s_%d_fdr.png", v, LATEST)),
         plot_cluster_map(v, LATEST, "cluster_fdr", "FDR-adjusted"), width = 8, height = 4.5, dpi = 200)
  ggsave(fig_path(sprintf("lisa_%s_%d_unadjusted.png", v, LATEST)),
         plot_cluster_map(v, LATEST, "cluster_raw", "unadjusted"), width = 8, height = 4.5, dpi = 200)
}

# Moran scatterplots for the latest window
scatter_df <- map_dfr(INDICATORS$name, function(v) {
  x  <- get_x(ind, geom_latest, LATEST, v)
  ok <- !is.na(x)
  z  <- as.numeric(scale(x[ok]))
  tibble(indicator = v, GEOID = geom_latest$GEOID[ok], NAME = geom_latest$NAME[ok],
         z = z, lag_z = lag.listw(lw_for(lw_latest, ok), z, zero.policy = TRUE))
}) %>% left_join(INDICATORS %>% select(indicator = name, label), by = "indicator")
p_scatter <- ggplot(scatter_df, aes(z, lag_z)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(alpha = 0.7) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "firebrick", linewidth = 0.7) +
  facet_wrap(~label, scales = "free") +
  labs(x = "Standardised value", y = "Spatial lag (neighbour mean)",
       title = paste0(STATE$name, ": Moran scatterplots, ACS ", LATEST)) +
  theme_minimal(base_size = 10)
ggsave(fig_path("moran_scatterplots.png"), p_scatter, width = 10, height = 6.5, dpi = 200)

# ---- C. Cluster persistence across windows -------------------------------------
persistence <- local_tbl %>%
  filter(cluster_fdr != "Not significant") %>%
  group_by(indicator, GEOID, NAME, cluster_fdr) %>%
  summarise(n_windows = n(), windows = paste(year, collapse = ", "), .groups = "drop") %>%
  arrange(indicator, desc(n_windows), cluster_fdr, NAME)
write_csv(persistence, tab_path("cluster_persistence.csv"))

# ---- D. Margin-of-error stability (every window) -------------------------------
# For each draw, every county's value is resampled from Normal(estimate, (MOE/1.645)^2)
# (ACS MOEs are 90% intervals), clipped to [0, 1] for rates, and LISA is recomputed with
# conditional permutation (STAB_PERM permutations). See stability_run() in helpers.R.
#
# Stability is measured with UNADJUSTED permutation p < ALPHA, not FDR: BH/FDR correction across
# all of a state's counties needs p-values near 1/N_PERM, which a 999-permutation run inside a
# Monte Carlo loop cannot resolve (it would almost never flag anything). So "stable" here means:
# the county keeps the same cluster type at nominal p < 0.05 under resampling. That is a weaker
# criterion than the FDR headline, and a county that fails even this test is clearly fragile.
#
# This is the slow step (N_SIM x STAB_PERM permutations for every indicator and window). The
# runs are independent, so they are handed to worker processes when N_CORES > 1; the random
# numbers each run uses are fixed in advance (see stability_run), so the results are the same on
# one core or several.
.pipeline_cl <- start_workers()
if (!is.null(.pipeline_cl) && !rng_use_is_data_independent(lw_latest)) {
  message("This spdep version uses randomness in a data-dependent way; running stability on one core ",
          "to keep the results reproducible.")
  stop_workers(.pipeline_cl); .pipeline_cl <- NULL
}
parallel_stab <- !is.null(.pipeline_cl)

stab_tasks <- function(yr) {
  g  <- geom_of(geoms, yr)
  lw <- lws[[as.character(yr)]]
  d  <- ind[ind$year == yr, ]
  d  <- d[match(g$GEOID, d$GEOID), ]
  prev_lw <- NULL                 # weights used by the previous indicator's permutation tests
  tasks <- list()
  for (v in INDICATORS$name) {
    E  <- d[[v]]
    se <- d[[paste0(v, "_moe")]] / Z90
    # Resampling needs a margin of error for at least one county. An indicator published without
    # any is not resampled at all, so that none of its clusters can be graded "Robust" unchecked.
    has_moe <- any(se[!is.na(E)] > 0, na.rm = TRUE)
    if (testable(E) && !has_moe) {
      message("   ", v, " ", yr, ": no margins of error, stability not assessed")
    }
    # A single county whose estimate comes without a margin is kept at its published value.
    se[is.na(se)] <- 0
    head_tbl <- local_tbl %>% filter(indicator == v, year == yr) %>% arrange(match(GEOID, g$GEOID))
    task <- list(
      year = yr, indicator = v, GEOID = g$GEOID, NAME = g$NAME, testable = testable(E) && has_moe,
      E = E, se = se, is_rate = INDICATORS$is_rate[INDICATORS$name == v], lw = lw,
      base_fdr = as.character(head_tbl$cluster_fdr),
      base_raw = as.character(head_tbl$cluster_raw),
      analytic = if (testable(E)) as.character(classify_local(E, lw, method = "analytic")$cluster_fdr)
                 else rep("Not significant", length(E))
    )
    if (task$testable) {
      # The first indicator of a window starts from set.seed(SEED); later ones from wherever the
      # previous indicator's last permutation test left the generator (see stability_run).
      task$rng      <- if (is.null(prev_lw)) "seed" else if (parallel_stab) "after" else "asis"
      task$prime_lw <- if (parallel_stab) prev_lw else NULL
      prev_lw <- lw_for(lw, !is.na(E))
    }
    tasks[[v]] <- task
  }
  attr(tasks, "last_lw") <- prev_lw
  tasks
}
untestable_result <- function(n) {
  na <- rep(NA_real_, n)
  list(share_draws_same_raw_class = na, share_draws_raw_significant = na, median_perm_p = na,
       moran_I_point = NA_real_, moran_I_sim_mean = NA_real_, moran_I_sim_p05 = NA_real_, moran_I_sim_p95 = NA_real_)
}

stab_county <- list()
stab_global <- list()
last_lw <- NULL
for (yr in YEARS) {
  tasks <- stab_tasks(yr)
  todo  <- Filter(function(t) t$testable, tasks)
  message("D. Margin-of-error stability, ", yr, ": ", length(todo), " indicators x ", N_SIM, " draws x ",
          STAB_PERM, " permutations", if (parallel_stab) paste0(" on ", length(.pipeline_cl), " cores") else "", " ...",
          if (parallel_stab) "\n   (the slow step: a few minutes per window with no further output; it has not stalled)" else "")
  done <- if (parallel_stab) {
    par_lapply(.pipeline_cl, unname(todo), stability_task)
  } else {
    lapply(seq_along(todo), function(i) {
      message("   ", todo[[i]]$indicator, " (", i, "/", length(todo), ")")
      stability_task(todo[[i]])
    })
  }
  names(done) <- names(todo)
  for (v in names(tasks)) {
    t <- tasks[[v]]
    r <- if (t$testable) done[[v]] else untestable_result(length(t$E))
    stab_county[[length(stab_county) + 1]] <- tibble(
      year = t$year, indicator = v, GEOID = t$GEOID, NAME = t$NAME,
      cluster_headline_fdr = t$base_fdr,
      cluster_headline_raw = t$base_raw,
      cluster_analytic     = t$analytic,
      share_draws_same_raw_class  = r$share_draws_same_raw_class,
      share_draws_raw_significant = r$share_draws_raw_significant,
      median_perm_p = r$median_perm_p
    )
    stab_global[[length(stab_global) + 1]] <- tibble(
      year = t$year, indicator = v,
      moran_I_point = r$moran_I_point, moran_I_sim_mean = r$moran_I_sim_mean,
      moran_I_sim_p05 = r$moran_I_sim_p05, moran_I_sim_p95 = r$moran_I_sim_p95
    )
  }
  if (!is.null(attr(tasks, "last_lw"))) last_lw <- attr(tasks, "last_lw")
}
# Leave the generator where a one-core run leaves it, so that everything after this point
# (section E) is the same either way.
if (parallel_stab && !is.null(last_lw)) leave_rng_after_perm(last_lw)

stab_county <- bind_rows(stab_county)
stab_global <- bind_rows(stab_global) %>% left_join(INDICATORS %>% select(indicator = name, label), by = "indicator")
write_csv(stab_county, tab_path("moe_cluster_stability_county.csv"))
write_csv(stab_global, tab_path("moe_global_moran_uncertainty.csv"))
print(stab_global)

# Stability of the clusters that are significant (FDR) in the headline results
stab_sig <- stab_county %>% filter(cluster_headline_fdr != "Not significant") %>%
  arrange(year, indicator, desc(share_draws_same_raw_class))
write_csv(stab_sig, tab_path("moe_stability_of_headline_clusters.csv"))
print(stab_sig, n = Inf)

# Stability of ALL nominally significant (unadjusted) clusters, for context
stab_raw <- stab_county %>% filter(cluster_headline_raw != "Not significant") %>%
  arrange(year, indicator, desc(share_draws_same_raw_class))
write_csv(stab_raw, tab_path("moe_stability_of_unadjusted_clusters.csv"))

# Agreement between permutation-based and analytic classification (transparency check)
agree <- stab_county %>% group_by(year, indicator) %>%
  summarise(agreement_perm_vs_analytic = mean(cluster_headline_fdr == cluster_analytic), .groups = "drop")
write_csv(agree, tab_path("perm_vs_analytic_agreement.csv"))
print(agree)

for (v in INDICATORS$name) {
  lab <- INDICATORS$label[INDICATORS$name == v]
  d <- geom_latest %>% left_join(stab_county %>% filter(indicator == v, year == LATEST), by = c("GEOID", "NAME"))
  p <- ggplot(d) +
    geom_sf(aes(fill = share_draws_raw_significant), colour = "white", linewidth = 0.15) +
    scale_fill_viridis_c(limits = c(0, 1), name = "Share of draws\nnominally significant") +
    labs(title = paste0(lab, " -- how often each county is a nominally significant LISA cluster"),
         subtitle = paste0(STATE$name, ": ", N_SIM, " draws from estimate +/- MOE, ", LATEST,
                           " window, unadjusted p < ", ALPHA)) +
    theme_map()
  ggsave(fig_path(sprintf("stability_%s_%d.png", v, LATEST)), p, width = 8, height = 4.5, dpi = 200)
}

# ---- D1. Evidence grade: reliability × FDR × stability -------------------------
# Each county × indicator × window gets one of five ordered grades:
#   Unreliable estimate  CV > 40 %, or no estimate published: too noisy to classify
#   No cluster           estimate usable but no spatial association detected
#   Nominal only         significant at unadjusted p < 0.05 but not after FDR
#   FDR-significant      passes Benjamini-Hochberg correction
#   Robust               FDR-significant AND same label under analytic test AND ≥ 90 % stable
message("D1. Computing evidence grades...")
evidence_tbl <- cv_tbl %>%
  select(year, indicator, GEOID, NAME, estimate, cv_tier) %>%
  left_join(local_tbl %>% select(year, indicator, GEOID, cluster_raw, cluster_fdr),
            by = c("year", "indicator", "GEOID")) %>%
  left_join(stab_county %>% select(year, indicator, GEOID, cluster_analytic,
                                    share_draws_same_raw_class),
            by = c("year", "indicator", "GEOID")) %>%
  mutate(
    grade = case_when(
      is.na(estimate) | cv_tier == "Unreliable"  ~ "Unreliable estimate",
      cluster_fdr == "Not significant" & cluster_raw == "Not significant" ~ "No cluster",
      cluster_fdr == "Not significant" ~ "Nominal only",
      cluster_analytic == as.character(cluster_fdr) &
        share_draws_same_raw_class >= 0.90 ~ "Robust",
      TRUE ~ "FDR-significant"
    ),
    grade = factor(grade, levels = GRADE_LEVELS)
  ) %>%
  select(-estimate)
write_csv(evidence_tbl, tab_path("evidence_grades.csv"))
message("Evidence grade distribution:")
print(evidence_tbl %>% count(grade) %>% arrange(desc(n)))

# ---- E. Sensitivity to the spatial-weights definition ----------------------------
# k nearest neighbours only where k is at most a third of the counties (the limit spdep itself
# warns about): with fewer counties the "nearest" k are most of the state.
message("E. Sensitivity to the weights definition...")
knn_or_null <- function(k) if (nrow(geom_latest) >= 3 * k) build_knn_lw(geom_latest, k) else NULL
lw_knn5 <- knn_or_null(5)
lw_knn8 <- knn_or_null(8)
sens <- expand_grid(indicator = INDICATORS$name, weights = c("queen", "knn5", "knn8")) %>%
  mutate(res = map2(indicator, weights, function(v, w) {
    x <- get_x(ind, geom_latest, LATEST, v)
    l <- switch(w, queen = lw_latest, knn5 = lw_knn5, knn8 = lw_knn8)
    if (is.null(l) || !testable(x)) return(tibble(moran_I = NA_real_, p_value = NA_real_))
    ok <- !is.na(x)
    mc <- moran.mc(x[ok], lw_for(l, ok), nsim = N_PERM, zero.policy = TRUE)
    tibble(moran_I = unname(mc$statistic), p_value = mc$p.value)
  })) %>% unnest(res)
write_csv(sens, tab_path("global_moran_weights_sensitivity.csv"))
print(sens)

# ---- F. Spatial correlogram: Moran's I by contiguity order ----------------------
# Shows HOW FAR spatial dependence reaches.  At order k, a county's "neighbours"
# are those connected by exactly k queen-contiguity steps (non-cumulative).
# This answers: is the pattern local (drops off fast) or regional (persists to k = 4-5)?
# We use 999 permutations here (not N_PERM = 9999) for speed; patterns at k > 1 are
# typically wider and the null distribution is easier to approximate.
message("F. Computing spatial correlogram (contiguity orders 1–5)...")
set.seed(SEED)
MAX_LAG <- 5
lws_by_order <- lapply(lws, function(lw) lapply(seq_len(MAX_LAG), function(k) build_higher_order_lw(lw, k)))
corro <- expand_grid(year = YEARS, indicator = INDICATORS$name, order = seq_len(MAX_LAG)) %>%
  mutate(res = pmap(list(year, indicator, order), function(yr, v, k) {
    none <- tibble(moran_I = NA_real_, p_value = NA_real_, n_pairs = 0L)
    x    <- get_x(ind, geom_of(geoms, yr), yr, v)
    lw_k <- lws_by_order[[as.character(yr)]][[k]]
    if (is.null(lw_k) || !testable(x)) return(none)
    ok   <- !is.na(x)
    lw_k <- lw_for(lw_k, ok)
    n_nb <- sum(card(lw_k$neighbours) > 0)    # counties with at least one order-k neighbour
    if (n_nb < 3L) return(none)
    mc <- moran.mc(x[ok], lw_k, nsim = min(999, N_PERM), zero.policy = TRUE)
    tibble(moran_I = unname(mc$statistic), p_value = mc$p.value,
           n_pairs = as.integer(n_nb))
  })) %>%
  unnest(res) %>%
  left_join(INDICATORS %>% select(indicator = name, label), by = "indicator")
write_csv(corro, tab_path("correlogram.csv"))

p_corro <- ggplot(corro %>% filter(!is.na(moran_I)),
                  aes(order, moran_I, group = label, colour = label)) +
  geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(aes(shape = p_value < ALPHA), size = 2.5) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = paste0("p < ", ALPHA)) +
  scale_x_continuous(breaks = seq_len(MAX_LAG)) +
  facet_wrap(~factor(year), nrow = 1) +
  labs(x = "Contiguity order", y = "Global Moran's I", colour = NULL,
       title = paste0(STATE$name, " spatial correlogram: how far does the clustering reach?"),
       subtitle = "Queen contiguity; order k = counties exactly k steps away") +
  theme_minimal(base_size = 11)
ggsave(fig_path("correlogram.png"), p_corro, width = 12, height = 4.5, dpi = 200)
print(corro %>% arrange(indicator, year, order) %>% select(-label))

# ---- G. Bivariate LISA: cross-indicator spatial association ----------------------
# Tests whether a county's value of indicator X correlates with its NEIGHBOURS'
# average value of indicator Y.  Uses localmoran_bv() from spdep (>= 1.2-1), see
# bivariate_local() in helpers.R.
# Auto-generated: every unordered pair of indicators in INDICATORS$name, so the
# app's Bivariate LISA panel always offers the full set with no hardcoded list
# to maintain. Exclude a name here only if it is a log-transformed duplicate of
# another indicator already in the set (keep this in sync with _BVLISA_EXCLUDE
# in app/analysis.py).
BV_EXCLUDE <- character(0)
bv_candidates <- setdiff(INDICATORS$name, BV_EXCLUDE)
bv_pair_mat <- combn(bv_candidates, 2)
bv_jobs <- expand_grid(pair = seq_len(ncol(bv_pair_mat)), year = YEARS) %>%
  mutate(x_var = bv_pair_mat[1, pair], y_var = bv_pair_mat[2, pair],
         pair_label = paste0(INDICATORS$label[match(x_var, INDICATORS$name)], " (focal) ~ ",
                             INDICATORS$label[match(y_var, INDICATORS$name)], " (lag)"))
message("G. Computing bivariate LISA for ", ncol(bv_pair_mat), " pairs × ", length(YEARS), " windows",
        if (!is.null(.pipeline_cl)) paste0(" on ", length(.pipeline_cl), " cores") else "", " ...")
set.seed(SEED)
bv_tasks <- pmap(list(bv_jobs$x_var, bv_jobs$y_var, bv_jobs$year), function(xv, yv, yr) {
  g <- geom_of(geoms, yr)
  list(x = get_x(ind, g, yr, xv), y = get_x(ind, g, yr, yv), lw = lws[[as.character(yr)]])
})
bv_ok   <- vapply(bv_tasks, function(t) testable(t$x) && testable(t$y), logical(1))
bv_done <- vector("list", length(bv_tasks))
bv_done[bv_ok] <- par_lapply(.pipeline_cl, bv_tasks[bv_ok], bivariate_task)   # each call seeds itself (iseed)
bv_tbl <- map_dfr(seq_len(nrow(bv_jobs)), function(i) {
  g   <- geom_of(geoms, bv_jobs$year[i])
  res <- if (bv_ok[i]) bv_done[[i]] else na_local_rows(nrow(g))
  bind_cols(
    tibble(year = bv_jobs$year[i], x_var = bv_jobs$x_var[i], y_var = bv_jobs$y_var[i],
           pair_label = bv_jobs$pair_label[i], GEOID = g$GEOID, NAME = g$NAME),
    res
  )
})
stop_workers(.pipeline_cl); .pipeline_cl <- NULL

write_csv(bv_tbl, tab_path("bivariate_lisa.csv"))
bv_counts <- bv_tbl %>% filter(cluster_fdr != "Not significant") %>%
  count(year, pair_label, cluster_fdr) %>% arrange(pair_label, year)
print(bv_counts, n = Inf)

message("02_spatial_structure.R complete (", STATE$abbr, ").")
