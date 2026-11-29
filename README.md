# County Spatial Structure

Where do a state's counties cluster on socioeconomic conditions, how has that changed, and **how much of it survives multiple-testing correction and ACS sampling error?**

An R pipeline computes spatial autocorrelation (global and local Moran's I), checks every result against the margins of error published with the American Community Survey, and fits spatial regression models. A Streamlit app presents the results, one state at a time.

The project started with North Carolina, which is the state the findings below describe. The app works for any of the 50 states and the District of Columbia: pick a state that has no results yet and click **Retrieve and calculate**, and the app downloads its data from the Census Bureau and runs the analysis on the spot (about a minute). The R pipeline can build the same results offline, for the record or for the repository.

**Live app:** <https://nc-county-spatial-structure.streamlit.app/>

![Map explorer: evidence grades for the poverty rate in North Carolina counties, 2018-2022](docs/screenshot_map.png)

## Key findings (North Carolina)

ACS 5-year estimates, three non-overlapping windows (2008-12, 2013-17, 2018-22), six indicators, 100 counties. These findings describe the North Carolina build committed in `app/data/NC/`. The pipeline now computes 18 indicators (listed in `pipeline/R/00_config.R`), and a state that is built or rebuilt carries all of them.

- **Broad regional gradients, not sharp hot spots.** Every indicator is significantly clustered in every window (global Moran's I between 0.17 and 0.48). But after Benjamini-Hochberg correction for 100 simultaneous tests, only 9 county-level clusters remain in 2018-22, against 87 nominally significant before correction.
- **Only two clusters pass all three checks in 2018-22** (significant after FDR correction, same label under the analytic test, and stable in at least 90% of draws resampled within the ACS margins of error): the high-income clusters in Durham and Mecklenburg counties. The same check on the earlier windows finds one robust cluster in 2008-12 (a high-unemployment cluster in Martin County) and none in 2013-17, so robust clusters are rare in every window.
- **Margins of error matter most for unemployment.** Its median relative margin of error is 23% of the estimate (up to 95% for some small counties), and none of its 16 nominally significant clusters in 2018-22 is stable under resampling.
- **Clustering is changing.** Poverty's Moran's I fell from 0.43 to 0.33 and unemployment's from 0.37 to 0.27 between the first and last window; median home value rose from 0.35 to 0.41.
- **Spatial regression models add little for poverty.** Residual Moran's I after OLS is 0.07 (p = 0.08) and OLS has the lowest AIC, so most of the clustering reflects where county characteristics are, not extra spillover between neighbours.

These are descriptive patterns in county-level data, not causal estimates. See [Caveats](#caveats).

## Quick start

### Run the app (Python 3.10+)

```bash
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r app/requirements.txt
streamlit run app/streamlit_app.py
```

Or double-click `start_app.bat` (Windows) / `start_app.command` (macOS). States with committed results (`app/data/<ST>/`) open immediately; any other state can be calculated from the app, which needs internet access and, preferably, a Census API key (see [States calculated in the app](#states-calculated-in-the-app)). Neither needs R.

### States calculated in the app

`app/compute.py` is a Python version of the parts of the pipeline the app shows: it downloads a state's ACS estimates (Census API) and cartographic boundary files, and computes local Moran's I with 9,999 permutations, the analytic test, FDR correction, the margin-of-error stability check (500 draws x 999 permutations) and the evidence grades. It writes the same files as the R export, into a folder on the server, where they stay for every visitor until the app restarts. **Recalculate or download these results** offers a zip of a state; unzipped into `app/data/` and committed, the state becomes permanent.

The deterministic results are identical to the R pipeline: on the real North Carolina data, the neighbour lists, local Moran's I, the analytic-test labels and global Moran's I all match R/spdep (differences below 1e-13), and on ten test states with islands, county changes and suppressed estimates the indicators, boundaries and neighbours match exactly. Permutation p-values come from a different random-number generator, so cluster labels can differ for counties right at the significance cutoff (99.5% of North Carolina's county-indicator-window labels agree). To keep it fast, the stability check is run only for the counties whose grade it can decide (FDR-significant with the same label under the analytic test). The app does not fit the regression models or compute the correlogram.

Each visitor can paste their own free Census API key into the app (used only for that request and never saved). Without a key the Census API still answers, but only a limited number of requests per day from one address; an optional `CENSUS_API_KEY` in the Streamlit secrets serves as the default.

### Build or rebuild a state (R 4.1+)

```bash
Rscript pipeline/install_packages.R      # once
# put your Census API key in ~/.Renviron:  CENSUS_API_KEY=your_key   (see .Renviron.example)

Rscript pipeline/run_all.R NC            # one state: download -> analyse -> model -> export to app/data/NC/
Rscript pipeline/run_all.R TX GA FL      # several states
Rscript pipeline/run_all.R --all         # the 50 states and DC, skipping the ones already built
Rscript pipeline/run_all.R TX --quick    # trial build with far fewer permutations (the app labels it a preview)
```

Run commands from the repository root. With no argument, `run_all.R` builds North Carolina. Useful options: `--skip-download` reuses `data/derived/<ST>/` instead of calling the Census API, `--force` makes `--all` rebuild states that already have results, and `--cores=N` sets the number of worker processes (default: up to four).

A state takes roughly half an hour per 100 counties on one core at the full settings, and proportionally less with more cores; nearly all of that is the margin-of-error step. `--all` works through the states one after another, carries on if one fails, and can simply be started again later: it skips what is already built. Each state adds about 3 MB per 100 counties to `app/data/`, so all 50 states and DC come to roughly 100 MB; git keeps every earlier build in its history, so rebuild states only when there is new data.

A free key is available at <https://api.census.gov/data/key_signup.html>. The key is read from the environment and is never stored in the repository. To run a single step for one state, set `STATE` first, for example `STATE=TX Rscript pipeline/R/02_spatial_structure.R` (Windows cmd: `set STATE=TX`).

### What each state gets

| Counties in the state | What is computed |
| --- | --- |
| 30 or more | Everything: clusters, margin-of-error stability, evidence grades, bivariate LISA, regression models |
| 10 to 29 | The same without the regression models. Cluster tests have little power with so few counties, and the app says so |
| Fewer than 10 (DC, Delaware, Hawaii, Rhode Island, Connecticut) | Values and margins of error only. With so few units the permutation distribution is too coarse to reach significance |

Three things differ from state to state and are handled automatically:

- **Islands.** A county that shares no boundary with any other county of its state (Nantucket in Massachusetts, San Juan in Washington, Staten Island in New York) is linked to the county whose boundary is nearest, so that every county has at least one neighbour. The app lists the links made for the selected state.
- **County changes.** ACS estimates are tabulated for the counties that existed at the end of each window. Where a state's county list changed between windows (Connecticut's planning regions in 2022, Alaska's Valdez-Cordova split in 2019, Bedford city in Virginia, the renaming of Shannon County in South Dakota), the affected window is analysed and mapped on the boundary file of its own vintage. Every other window, in every other state, uses the latest boundaries.
- **Suppressed estimates.** The ACS does not publish some estimates for very small counties (a median rent where almost nobody rents). Such a county is left out of the tests for that indicator and window, and is graded "Unreliable estimate".

### Tests

```bash
pip install -r requirements-dev.txt && pytest -q tests   # app logic, in-app build (offline), data contract for every built state, smoke test
Rscript tests/testthat.R                                  # spatial helpers on synthetic grids
```

The Python tests include a cross-language check: Moran's I recomputed in pandas from the exported neighbour list equals the value computed in R for every state, indicator and window.

## How it works

```
Census API (tidycensus) + cartographic boundary files (tigris)
        |
 pipeline/R/01_data.R             ACS 5-year estimates + margins of error, county boundaries, for one state
        |
 pipeline/R/02_spatial_structure  global + local Moran's I (9,999 permutations, FDR), persistence over time,
        |                         margin-of-error resampling, evidence grades, sensitivity to spatial weights,
        |                         correlogram, bivariate LISA
 pipeline/R/03_spatial_models     OLS, Lagrange multiplier tests, spatial lag / error / Durbin models
        |
 pipeline/R/04_export             small CSV/GeoJSON files  ->  app/data/<ST>/   (tracked in git)
        |
 app/streamlit_app.py             Map explorer: state, indicator, ACS window; evidence grade, values or clusters;
                                  bivariate LISA for any pair of indicators
 app/compute.py                   the same analysis in Python, run by the app for a state without results
```

`pipeline/run_all.R` runs the four steps for each requested state.

- **Map background.** Two toggles above the map switch on satellite imagery (Esri World Imagery tiles, loaded by the visitor's browser) and the outlines of the U.S. states in the background (`app/assets/us_states.geojson`: U.S. Census Bureau cartographic boundaries, simplified, via the [us-atlas](https://github.com/topojson/us-atlas) TopoJSON).
- **Local clusters.** Local Moran's I with conditional permutation p-values; the headline classification uses Benjamini-Hochberg FDR correction because all of a state's counties are tested at once.
- **Spatial weights.** Queen contiguity, row-standardised, on the Census Bureau's 1:500,000 cartographic boundaries projected to an equal-area projection centred on the state.
- **Sampling error.** Each county estimate is redrawn 500 times from Normal(estimate, (MOE / 1.645)^2) (ACS margins of error are 90% intervals), then local Moran's I is recomputed. Ratio indicators carry propagated margins of error. Totals that the Census Bureau controls to its own population and housing estimates (county population above all) are published without a margin of error; following the Bureau's guidance, that margin is taken as zero when such a total is the denominator of a share.
- **Evidence grade.** One label per county, indicator and window: *Robust* (FDR-significant, same label under the analytic test, stable in at least 90% of draws), *FDR-significant*, *Nominal only*, *No cluster*, or *Unreliable estimate* (coefficient of variation above 40%, or no estimate published).
- **Models.** Poverty rate regressed on standardised predictors; income is excluded because it is nearly a mechanical function of poverty.
- **Reproducibility.** Fixed seeds throughout, and the results do not depend on the number of worker processes. The North Carolina results above were reproduced exactly on a second machine and again by the current, state-general version of the pipeline: Moran's I, p-values, cluster labels, AIC and stability shares all matched.

## Repository layout

```
app/                    Streamlit app (streamlit_app.py), pure-pandas logic (analysis.py), in-app build (compute.py)
app/data/<ST>/          result files of one state (NC, TX, ...): the only data the app reads
pipeline/               R pipeline: R/00_config ... R/04_export, run_all.R, install_packages.R
tests/                  pytest (app + data contract) and testthat (spatial helpers)
docs/                   screenshot used in this README
.github/workflows/      CI: pytest, testthat, and a committed-secrets guard
```

`data/derived/<ST>/` (downloads) and `outputs/<ST>/` (full result tables, figures) are regenerated by the pipeline and are git-ignored.

## Deploy the app

The app is self-contained and uses only public Census-derived data, so it can be hosted publicly.

1. Push this repository to GitHub.
2. Go to <https://share.streamlit.io>, choose **New app**, select the repository and branch, and set the main file path to `app/streamlit_app.py`.
3. Streamlit Community Cloud installs `app/requirements.txt` automatically.
4. Optional: in the app's **Settings → Secrets**, add a default Census API key as `CENSUS_API_KEY = "your-key"`. It stays on the server and is not in the repository. Visitors can always type their own key in the app, which takes precedence.

The deployed app has no R. States are calculated in the app on request; to make a state permanent, download it from the app (or build it with the pipeline) and commit its `app/data/<ST>/` folder.

## Caveats

- **Stability uses the unadjusted permutation test.** FDR correction across all of a state's counties needs p-values that a 999-permutation run inside a Monte Carlo loop cannot resolve, so stability asks whether a county keeps its cluster type at the nominal 5% level. A cluster that fails even this is fragile; one that passes is not proven robust.
- **Resampling is simplified.** County errors are treated as independent and Normal, ignoring correlation between neighbours and the skew of ratio estimates. An estimate published without a margin of error (a median that falls in an open-ended top category, for example) is kept at its published value in every draw.
- **Method dependence.** In North Carolina, six of the nine FDR-significant clusters (Bertie and Northampton on income and on home value, Currituck and Mecklenburg on poverty) are significant under the permutation test but not the analytic test. They are reported but do not count as robust.
- **State borders are hard edges.** Each state is analysed on its own: a county on the state line has no neighbours on the other side, so its spatial lag is built from fewer counties than it really has.
- **Small states.** With fewer than about 30 counties the cluster tests have little power, and below 10 they are not run at all (see [What each state gets](#what-each-state-gets)).
- **Descriptive, ecological analysis.** County aggregates only; no causal claims. Some model coefficients (for example a positive association of bachelor's degree share with poverty in North Carolina) probably reflect college counties and collinearity, and are flagged as hypotheses rather than findings.
- **Scope.** This is not an official index and is not a substitute for established measures such as the CDC/ATSDR Social Vulnerability Index or a state's own county designations.

## Data and license

Data: U.S. Census Bureau, American Community Survey 5-year estimates, accessed with the `tidycensus` R package; cartographic boundary files accessed with `tigris`. This product uses the Census Bureau Data API but is not endorsed or certified by the Census Bureau.

Code: MIT License (see `LICENSE`).
