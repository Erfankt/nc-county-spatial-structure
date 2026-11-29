"""Pure-pandas helpers for the County Spatial Structure app (no Streamlit imports).

Kept separate from the UI so the logic can be unit-tested and cross-checked against the R pipeline.

Result files live in one folder per state: ``app/data/<ST>/`` (written by ``pipeline/R/04_export.R`` and
committed to the repository) or, for a state retrieved and calculated in the app (``app/compute.py``),
``<CACHE_ROOT>/<ST>/``.
"""
from __future__ import annotations

import itertools
import json
import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

DATA_ROOT = Path(__file__).parent / "data"
# States calculated in the app are kept here while the server runs (set COUNTY_APP_CACHE to move it).
CACHE_ROOT = Path(os.environ.get("COUNTY_APP_CACHE", Path(tempfile.gettempdir()) / "county-spatial-structure"))

# The 50 states and the District of Columbia. Kept in sync with STATE_TABLE in
# pipeline/R/00_config.R (tests/test_analysis.py checks that the two lists agree).
STATE_NAMES = {
    "AL": "Alabama", "AK": "Alaska", "AZ": "Arizona", "AR": "Arkansas", "CA": "California",
    "CO": "Colorado", "CT": "Connecticut", "DE": "Delaware", "DC": "District of Columbia",
    "FL": "Florida", "GA": "Georgia", "HI": "Hawaii", "ID": "Idaho", "IL": "Illinois",
    "IN": "Indiana", "IA": "Iowa", "KS": "Kansas", "KY": "Kentucky", "LA": "Louisiana",
    "ME": "Maine", "MD": "Maryland", "MA": "Massachusetts", "MI": "Michigan", "MN": "Minnesota",
    "MS": "Mississippi", "MO": "Missouri", "MT": "Montana", "NE": "Nebraska", "NV": "Nevada",
    "NH": "New Hampshire", "NJ": "New Jersey", "NM": "New Mexico", "NY": "New York",
    "NC": "North Carolina", "ND": "North Dakota", "OH": "Ohio", "OK": "Oklahoma", "OR": "Oregon",
    "PA": "Pennsylvania", "RI": "Rhode Island", "SC": "South Carolina", "SD": "South Dakota",
    "TN": "Tennessee", "TX": "Texas", "UT": "Utah", "VT": "Vermont", "VA": "Virginia",
    "WA": "Washington", "WV": "West Virginia", "WI": "Wisconsin", "WY": "Wyoming",
}

CLUSTER_ORDER = ["High-High", "Low-Low", "High-Low", "Low-High", "Not significant"]
CLUSTER_COLORS = {
    "High-High": "#b2182b",
    "Low-Low": "#2166ac",
    "High-Low": "#ef8a62",
    "Low-High": "#67a9cf",
    "Not significant": "#d9d9d9",
}

# Evidence-grade hierarchy (strongest → weakest / unclassifiable)
GRADE_ORDER = ["Robust", "FDR-significant", "Nominal only", "No cluster", "Unreliable estimate"]
GRADE_COLORS = {
    "Robust":              "#b2182b",
    "FDR-significant":     "#ef8a62",
    "Nominal only":        "#fddbc7",
    "No cluster":          "#f0f0f0",
    "Unreliable estimate": "#d9d9d9",
}
GRADE_LABELS = {
    "Robust":              "Robust cluster (FDR + analytic + ≥90 % stable)",
    "FDR-significant":     "FDR-significant cluster",
    "Nominal only":        "Nominally significant (not FDR)",
    "No cluster":          "No spatial cluster",
    "Unreliable estimate": "Estimate too noisy (CV > 40 %)",
}

CV_TIER_COLORS = {
    "Reliable":         "#2166ac",
    "Use with caution": "#f4a582",
    "Unreliable":       "#d6604d",
    "Undetermined":     "#aaaaaa",
}

STATE_FIPS = {
    "AL": "01", "AK": "02", "AZ": "04", "AR": "05", "CA": "06", "CO": "08", "CT": "09", "DE": "10",
    "DC": "11", "FL": "12", "GA": "13", "HI": "15", "ID": "16", "IL": "17", "IN": "18", "IA": "19",
    "KS": "20", "KY": "21", "LA": "22", "ME": "23", "MD": "24", "MA": "25", "MI": "26", "MN": "27",
    "MS": "28", "MO": "29", "MT": "30", "NE": "31", "NV": "32", "NH": "33", "NJ": "34", "NM": "35",
    "NY": "36", "NC": "37", "ND": "38", "OH": "39", "OK": "40", "OR": "41", "PA": "42", "RI": "44",
    "SC": "45", "SD": "46", "TN": "47", "TX": "48", "UT": "49", "VT": "50", "VA": "51", "WA": "53",
    "WV": "54", "WI": "55", "WY": "56",
}


def county_term(abbr: str, plural: bool = True) -> str:
    """What a state calls its county-equivalents: parishes in Louisiana, boroughs in Alaska."""
    one, many = {"LA": ("parish", "parishes"), "AK": ("borough", "boroughs")}.get(abbr, ("county", "counties"))
    return many if plural else one


def county_label(acs_name: str) -> str:
    """The ACS name of a county without its state: 'Fairfax city, Virginia' -> 'Fairfax city'.

    Used to label counties on the maps, because the bare name is not unique in every state:
    Virginia has a Fairfax County and a Fairfax city, Maryland a Baltimore County and a Baltimore city.
    """
    return str(acs_name).rsplit(",", 1)[0].strip()


def window_label(year: int) -> str:
    """The five-year span of an ACS 5-year window given its end year: 2022 -> '2018-2022'."""
    return f"{int(year) - 4}-{int(year)}"


TERM_LABELS = {
    "(Intercept)": "Intercept",
    "ba_plus_rate_z": "Bachelor's degree or higher",
    "unemp_rate_z": "Unemployment rate",
    "med_age_z": "Median age",
    "log_pop_z": "Population (log)",
    "log_home_value_z": "Median home value (log)",
}


# ---------------------------------------------------------------- loading
def _built(folder: Path) -> bool:
    """A state's folder counts as built once it has metadata.json, which is written last."""
    return (Path(folder) / "metadata.json").is_file()


def state_dir(abbr: str, root: Path | None = None) -> Path:
    """Folder holding one state's result files.

    By default a calculation made in the app (CACHE_ROOT) is used when there is one, since it is newer than
    the build in the repository (DATA_ROOT); otherwise the repository's folder."""
    if root is not None:
        return Path(root) / abbr
    return CACHE_ROOT / abbr if _built(CACHE_ROOT / abbr) else DATA_ROOT / abbr


def available_states(root: Path | None = None) -> list[str]:
    """Abbreviations of the states that have results, ordered by state name: those in the repository and
    those calculated in the app, or only those under `root` when it is given."""
    roots = [Path(root)] if root is not None else [DATA_ROOT, CACHE_ROOT]
    found = set()
    for r in roots:
        if r.is_dir():
            found |= {d.name for d in r.iterdir() if d.is_dir() and d.name in STATE_NAMES and _built(d)}
    return sorted(found, key=STATE_NAMES.get)


_ID_COLUMNS = {"GEOID": str, "neighbor": str, "linked_to": str}


def read_csv(name: str, data_dir: Path) -> pd.DataFrame:
    """Read one result table. Identifier columns stay text so that leading zeros survive
    (county GEOIDs start with the state FIPS code: 01 for Alabama, 06 for California)."""
    return pd.read_csv(Path(data_dir) / name, dtype=_ID_COLUMNS)


def read_meta(data_dir: Path) -> dict:
    with open(Path(data_dir) / "metadata.json", encoding="utf-8") as f:
        return json.load(f)


def _window_file(meta: dict | None, kind: str, year: int | None, default: str) -> str:
    """File holding the boundaries ('files') or neighbour list ('neighbors') of an ACS window.

    Nearly every state has one file for all windows. A state whose counties changed between
    windows (Connecticut, Alaska, Virginia, South Dakota) lists a separate file per window in
    metadata.json; older builds have no such list and always use the default."""
    table = ((meta or {}).get("boundaries") or {}).get(kind) or {}
    if year is None or not isinstance(table, dict):
        return default
    return table.get(str(int(year)), default)


def read_geojson(data_dir: Path, year: int | None = None, meta: dict | None = None) -> dict:
    """County boundaries (GeoJSON, WGS84) for an ACS window."""
    with open(Path(data_dir) / _window_file(meta, "files", year, "counties.geojson"), encoding="utf-8") as f:
        return json.load(f)


def read_neighbors(data_dir: Path, year: int | None = None, meta: dict | None = None) -> pd.DataFrame:
    """Queen-contiguity neighbour list (GEOID, neighbor) for an ACS window."""
    return read_csv(_window_file(meta, "neighbors", year, "neighbors.csv"), data_dir)


# ------------------------------------------------------------------ map view
def _exterior_rings(geojson: dict) -> list[np.ndarray]:
    """Exterior ring of every polygon in a FeatureCollection, each an (n, 2) array of lon, lat."""
    rings = []
    for feat in geojson["features"]:
        geom = feat.get("geometry") or {}
        if geom.get("type") == "MultiPolygon":
            polys = geom["coordinates"]
        elif geom.get("type") == "Polygon":
            polys = [geom["coordinates"]]
        else:                                   # nothing to draw for this feature
            continue
        rings.extend(np.asarray(poly[0], dtype=float)[:, :2] for poly in polys if poly and len(poly[0]))
    if not rings:
        raise ValueError("the boundary file contains no polygons")
    return rings


def _merc(deg):
    """Web-Mercator y (in radians) of a latitude in degrees."""
    return np.log(np.tan(np.pi / 4 + np.radians(np.clip(deg, -85.0, 85.0)) / 2))


def _fit(rings: list[np.ndarray], width_px: float, height_px: float, fill: float) -> tuple[dict, float]:
    """Centre and zoom at which the bounding box of the rings fills `fill` of the frame."""
    xy = np.vstack(rings)
    x0, x1 = float(xy[:, 0].min()), float(xy[:, 0].max())
    y0, y1 = float(_merc(xy[:, 1].min())), float(_merc(xy[:, 1].max()))
    centre_lat = float(np.degrees(2 * np.arctan(np.exp((y0 + y1) / 2)) - np.pi / 2))
    centre_lon = ((x0 + x1) / 2 + 180.0) % 360.0 - 180.0
    zoom_w = np.log2(width_px * fill * 360.0 / (512.0 * max(x1 - x0, 1e-6)))
    zoom_h = np.log2(height_px * fill * 2 * np.pi / (512.0 * max(y1 - y0, 1e-9)))
    return {"lat": centre_lat, "lon": centre_lon}, float(min(zoom_w, zoom_h))


def _far_from_the_bulk(rings: list[np.ndarray], core_share: float = 0.99, margin: float = 0.15) -> np.ndarray:
    """Flags the rings lying clear of the bulk of the state: outside the extent of the largest
    rings that together hold `core_share` of the area, widened by `margin` of it on every side."""
    far = np.zeros(len(rings), dtype=bool)
    if len(rings) < 2:
        return far
    scale = np.cos(np.radians(np.mean([r[:, 1].mean() for r in rings])))

    def area(r: np.ndarray) -> float:           # shoelace formula, east-west distances shrunk by latitude
        x, y = r[:, 0] * scale, r[:, 1]
        return 0.5 * abs(float(np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1])))

    areas = np.array([area(r) for r in rings])
    total = float(areas.sum())
    if not total > 0:
        return far
    order = np.argsort(-areas)
    n_core = int(np.searchsorted(np.cumsum(areas[order]), core_share * total)) + 1
    core = [rings[i] for i in order[:n_core]]
    x0, x1 = min(r[:, 0].min() for r in core), max(r[:, 0].max() for r in core)
    y0, y1 = min(r[:, 1].min() for r in core), max(r[:, 1].max() for r in core)
    mx, my = margin * (x1 - x0), margin * (y1 - y0)
    return np.array([r[:, 0].max() < x0 - mx or r[:, 0].min() > x1 + mx or
                     r[:, 1].max() < y0 - my or r[:, 1].min() > y1 + my for r in rings])


def map_view(geojson: dict, width_px: float = 820, height_px: float = 440, fill: float = 0.92,
             min_px: float = 3.0) -> tuple[dict, float]:
    """Centre and zoom that fit a state's counties into a web-map frame of the given size.

    Returns ({"lat": ..., "lon": ...}, zoom) for a Web-Mercator map whose world is 512 px wide at
    zoom 0 (MapLibre, which Plotly's map traces use). `fill` leaves a small margin around the state.

    The view is not stretched to reach land that could not be seen in it anyway. Honolulu County
    includes the Northwestern Hawaiian Islands, islets of a few square kilometres strung out over
    2,000 km beyond Kauai: a view that reached them would show each as less than a pixel and push
    the inhabited islands into a corner. So when every piece of land lying clear of the bulk of the
    state would be under `min_px` pixels across, the view is fitted to the rest (the islets are still
    drawn). Alaska's western Aleutians are just as far out but many pixels wide, and stay in view.
    """
    rings = _exterior_rings(geojson)
    lon_all = np.concatenate([r[:, 0] for r in rings])
    if lon_all.max() - lon_all.min() > 180:  # Alaska: the western Aleutians lie across the 180th meridian
        rings = [np.column_stack([np.where(r[:, 0] > 0, r[:, 0] - 360.0, r[:, 0]), r[:, 1]]) for r in rings]
    centre, zoom = _fit(rings, width_px, height_px, fill)
    far = _far_from_the_bulk(rings)
    if far.any():
        px_per_deg = 512.0 * 2 ** zoom / 360.0

        def size_px(r: np.ndarray) -> float:
            height = float(np.degrees(_merc(r[:, 1].max()) - _merc(r[:, 1].min())))
            return max(float(r[:, 0].max() - r[:, 0].min()), height) * px_per_deg

        if max(size_px(r) for r, f in zip(rings, far) if f) < min_px:
            centre, zoom = _fit([r for r, f in zip(rings, far) if not f], width_px, height_px, fill)
    return centre, zoom


# ------------------------------------------------------- spatial statistics
def neighbor_lag(values: pd.Series, neighbors: pd.DataFrame) -> pd.Series:
    """Row-standardised spatial lag: the mean of each unit's neighbours' values.

    `values` is indexed by GEOID; `neighbors` has columns GEOID, neighbor (queen contiguity).
    """
    nb = neighbors.assign(nb_value=neighbors["neighbor"].map(values))
    lag = nb.groupby("GEOID")["nb_value"].mean()
    return lag.reindex(values.index).fillna(0.0)


def morans_i(values: pd.Series, neighbors: pd.DataFrame) -> float:
    """Global Moran's I with row-standardised weights (S0 = n, so I = sum(z * lag) / sum(z^2))."""
    z = values - values.mean()
    lag = neighbor_lag(z, neighbors)
    return float((z * lag).sum() / (z ** 2).sum())


def moran_scatter(values: pd.Series, neighbors: pd.DataFrame) -> pd.DataFrame:
    """Standardised value and its spatial lag for a Moran scatterplot."""
    z = (values - values.mean()) / values.std(ddof=1)
    return pd.DataFrame({"z": z, "lag_z": neighbor_lag(z, neighbors)}).rename_axis("GEOID").reset_index()


# ------------------------------------------------------------ result logic
def robust_clusters(stab: pd.DataFrame, min_stability: float = 0.9) -> pd.DataFrame:
    """Clusters passing all three checks: FDR-significant, same label under the analytic test,
    and stable (>= min_stability) under margin-of-error resampling."""
    sig = stab[stab["cluster_headline_fdr"] != "Not significant"].copy()
    sig["passes_fdr"] = True
    sig["passes_analytic"] = sig["cluster_analytic"] == sig["cluster_headline_fdr"]
    sig["passes_stability"] = sig["share_draws_same_raw_class"] >= min_stability
    sig["robust"] = sig[["passes_fdr", "passes_analytic", "passes_stability"]].all(axis=1)
    return sig


def fmt_value(v: float, is_rate: bool, name: str = "") -> str:
    if pd.isna(v):
        return "n/a"
    if is_rate:
        return f"{100 * v:.1f}%"
    if any(tok in name for tok in ("income", "value", "rent")):
        return f"${v:,.0f}"
    if "gini" in name:
        return f"{v:.3f}"
    return f"{v:.1f}"


def cv_tier(estimate: float, moe: float, z: float = 1.645) -> str:
    """ACS coefficient-of-variation tier for a single estimate.

    Returns one of: 'Reliable', 'Use with caution', 'Unreliable', 'Undetermined'.
    """
    try:
        cv = abs(moe / z / estimate)
    except (ZeroDivisionError, TypeError):
        return "Undetermined"
    if np.isnan(cv) or np.isinf(cv):
        return "Undetermined"
    if cv < 0.12:
        return "Reliable"
    if cv < 0.40:
        return "Use with caution"
    return "Unreliable"


def add_cv_tier(df: pd.DataFrame, indicator: str, z: float = 1.645) -> pd.DataFrame:
    """Add a 'cv_tier' column to a county-level DataFrame that already has
    'value' and 'moe' columns for the given indicator."""
    df = df.copy()
    df["cv_tier"] = df.apply(
        lambda r: cv_tier(r.get("value", float("nan")), r.get("moe", float("nan")), z),
        axis=1,
    )
    return df


# ============================================================ derived layers
# Computed in Python from the core CSVs when the R pipeline has not yet
# exported the optional tables (cv_tiers, evidence_grades, correlogram,
# bivariate_lisa).  The app calls these automatically on first load;
# Streamlit's cache_data ensures they run only once per session.

# Indicators to skip in bivariate LISA auto-pairing (log-transformed duplicates of
# their raw counterparts; remove entries here if you want them included).
_BVLISA_EXCLUDE: set[str] = {"log_home_value", "log_med_hh_income"}


def _ind_long(ind: pd.DataFrame) -> pd.DataFrame:
    """Melt wide indicators.csv to long (year, GEOID, NAME, indicator, value, moe)."""
    id_cols = [c for c in ("year", "GEOID", "NAME") if c in ind.columns]
    moe_cols = [c for c in ind.columns if c.endswith("_moe")]
    val_cols = [c for c in ind.columns if c not in id_cols and not c.endswith("_moe")]
    vals = ind.melt(id_vars=id_cols, value_vars=val_cols, var_name="indicator", value_name="value")
    moes = ind.melt(id_vars=["year", "GEOID"], value_vars=moe_cols,
                    var_name="_moe_col", value_name="moe")
    moes["indicator"] = moes["_moe_col"].str[:-4]   # strip "_moe"
    return vals.merge(moes[["year", "GEOID", "indicator", "moe"]],
                      on=["year", "GEOID", "indicator"], how="left")


def _nb_dict(nb: pd.DataFrame) -> dict[str, set[str]]:
    """Build {GEOID: {neighbour GEOIDs}} from a neighbours DataFrame."""
    d: dict[str, set[str]] = {}
    for geoid, grp in nb.groupby("GEOID"):
        d[str(geoid)] = set(grp["neighbor"].astype(str))
    return d


def _kth_order_nb(nb_d: dict[str, set[str]], k: int) -> pd.DataFrame:
    """Return a neighbours DataFrame for exactly the k-th order non-overlapping band.

    k = 1 → immediate queen neighbours (identical to the source data).
    k > 1 → nodes reachable in exactly k steps but not in fewer (BFS).
    """
    if k == 1:
        rows = [(g, n) for g, ns in nb_d.items() for n in ns]
        return pd.DataFrame(rows, columns=["GEOID", "neighbor"])
    rows = []
    for geoid in nb_d:
        seen: set[str] = {geoid}
        frontier: set[str] = {geoid}
        for _ in range(k - 1):
            nxt: set[str] = set()
            for node in frontier:
                nxt |= nb_d.get(node, set()) - seen
            seen |= nxt
            frontier = nxt
        kth: set[str] = set()
        for node in frontier:
            kth |= nb_d.get(node, set()) - seen
        for neighbour in kth:
            rows.append((geoid, neighbour))
    if not rows:
        return pd.DataFrame(columns=["GEOID", "neighbor"])
    return pd.DataFrame(rows, columns=["GEOID", "neighbor"])


def _bh_fdr(p_vals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction; returns adjusted p-values clipped to [0, 1]."""
    n = len(p_vals)
    order = np.argsort(p_vals)
    ranked = np.empty(n)
    ranked[order] = np.arange(1, n + 1)
    adj = p_vals * n / ranked
    adj_sorted = adj[order]
    for i in range(n - 2, -1, -1):
        adj_sorted[i] = min(adj_sorted[i], adj_sorted[i + 1])
    result = np.empty(n)
    result[order] = adj_sorted
    return np.clip(result, 0.0, 1.0)


def _bv_quadrant(zx: float, lag_zy: float) -> str:
    """Quadrant of a county's own standardised x and its neighbours' mean standardised y.
    Zero counts as "high", the convention of pipeline/R/helpers.R."""
    if zx >= 0 and lag_zy >= 0:
        return "High-High"
    if zx < 0 and lag_zy < 0:
        return "Low-Low"
    if zx >= 0 and lag_zy < 0:
        return "High-Low"
    return "Low-High"


def _morans_i_perm(
    values: pd.Series,
    nb: pd.DataFrame,
    n_perm: int = 499,
    seed: int = 42,
) -> tuple[float, float, int]:
    """Return (Moran's I, pseudo p-value, n_pairs) via permutation test."""
    if nb.empty:
        return float("nan"), float("nan"), 0
    rng = np.random.default_rng(seed)
    geoid_pos = {g: i for i, g in enumerate(values.index)}
    valid = nb[nb["GEOID"].isin(geoid_pos) & nb["neighbor"].isin(geoid_pos)]
    n_pairs = len(valid)
    if n_pairs == 0:
        return float("nan"), float("nan"), 0
    src = np.array([geoid_pos[g] for g in valid["GEOID"]])
    dst = np.array([geoid_pos[g] for g in valid["neighbor"]])
    n_nb = np.bincount(src, minlength=len(values)).astype(float)
    n_nb[n_nb == 0] = 1.0

    z = (values.values - values.mean())
    z2sum = float((z ** 2).sum())
    if z2sum == 0:
        return 0.0, 1.0, n_pairs

    def _mi(zv: np.ndarray) -> float:
        lag = np.bincount(src, weights=zv[dst], minlength=len(zv)) / n_nb
        return float((zv * lag).sum() / (zv ** 2).sum())

    observed = _mi(z)
    sim = np.array([_mi(rng.permutation(z)) for _ in range(n_perm)])
    p = float((np.abs(sim) >= abs(observed)).sum() + 1) / (n_perm + 1)
    return observed, p, n_pairs


# -------------------------------------------------------------- public API

def compute_cv_tiers(ind: pd.DataFrame) -> pd.DataFrame:
    """Compute CV tiers from wide indicators.csv.

    Returns columns: year, indicator, GEOID, NAME, cv_pct, cv_tier.
    """
    long = _ind_long(ind)
    with np.errstate(divide="ignore", invalid="ignore"):
        cv = (long["moe"].abs() / 1.645 / long["value"].abs()).to_numpy(dtype=float)
    long["cv_pct"] = cv * 100
    long["cv_tier"] = np.select(
        [~np.isfinite(cv), cv < 0.12, cv < 0.40],
        ["Undetermined", "Reliable", "Use with caution"],
        default="Unreliable",
    )
    return long[["year", "indicator", "GEOID", "NAME", "cv_pct", "cv_tier"]].copy()


def compute_evidence_grades(
    cv_tiers: pd.DataFrame,
    local: pd.DataFrame,
    stab: pd.DataFrame,
) -> pd.DataFrame:
    """Synthesise evidence grades from CV tiers + local clusters + stability.

    Grade hierarchy (strongest → weakest):
      Robust → FDR-significant → Nominal only → No cluster → Unreliable estimate
    """
    cols = ["year", "indicator", "GEOID", "NAME", "cluster_raw", "cluster_fdr"]
    loc = local[cols + (["value"] if "value" in local.columns else [])].copy()
    stab_cols = [c for c in ("year", "indicator", "GEOID", "cluster_analytic",
                              "share_draws_same_raw_class") if c in stab.columns]
    merged = loc.merge(cv_tiers[["year", "indicator", "GEOID", "cv_tier"]],
                       on=["year", "indicator", "GEOID"], how="left")
    if len(stab_cols) >= 3:
        merged = merged.merge(stab[stab_cols], on=["year", "indicator", "GEOID"], how="left")
    for col, empty in (("cluster_analytic", None), ("share_draws_same_raw_class", float("nan"))):
        if col not in merged.columns:
            merged[col] = empty

    # A county whose estimate the ACS does not publish cannot be classified either.
    no_estimate = merged["value"].isna() if "value" in merged.columns else False
    unreliable = merged["cv_tier"].eq("Unreliable").fillna(False) | no_estimate
    fdr_sig = merged["cluster_fdr"].ne("Not significant") & merged["cluster_fdr"].notna()
    raw_sig = merged["cluster_raw"].ne("Not significant") & merged["cluster_raw"].notna()
    analytic_ok = merged["cluster_analytic"].eq(merged["cluster_fdr"]).fillna(False)
    stable = merged["share_draws_same_raw_class"].astype(float).fillna(0.0) >= 0.9
    merged["grade"] = np.select(
        [unreliable, fdr_sig & analytic_ok & stable, fdr_sig, raw_sig],
        ["Unreliable estimate", "Robust", "FDR-significant", "Nominal only"],
        default="No cluster",
    )
    keep = ["year", "indicator", "GEOID", "NAME", "cv_tier", "cluster_raw",
            "cluster_fdr", "cluster_analytic", "share_draws_same_raw_class", "grade"]
    return merged[[c for c in keep if c in merged.columns]].copy()


def compute_correlogram(
    ind: pd.DataFrame,
    nb: pd.DataFrame,
    max_lag: int = 5,
    n_perm: int = 499,
) -> pd.DataFrame:
    """Moran's I at queen-contiguity orders 1 .. max_lag (non-overlapping bands).

    Returns columns: year, indicator, order, label, moran_I, p_value, n_pairs.
    """
    long = _ind_long(ind)
    nb_d = _nb_dict(nb)
    rows: list[dict] = []
    for k in range(1, max_lag + 1):
        nb_k = _kth_order_nb(nb_d, k)
        for year, gy in long.groupby("year"):
            for indicator, gi in gy.groupby("indicator"):
                vals = gi.dropna(subset=["value"]).set_index("GEOID")["value"]
                mi, p, n_pairs = _morans_i_perm(vals, nb_k, n_perm=n_perm)
                rows.append({
                    "year": year, "indicator": indicator,
                    "order": k, "label": f"Order {k}",
                    "moran_I": mi, "p_value": p, "n_pairs": n_pairs,
                })
    return pd.DataFrame(rows)


def bivariate_pairs(indicators: list[str]) -> list[tuple[str, str]]:
    """Every unordered pair of indicators, in the order the R pipeline generates them
    (combn(INDICATORS$name, 2)): the first of each pair is the focal variable."""
    return list(itertools.combinations([v for v in indicators if v not in _BVLISA_EXCLUDE], 2))


def bivariate_lisa_pair(
    x: pd.Series,
    y: pd.Series,
    neighbors: pd.DataFrame,
    n_perm: int = 999,
    seed: int = 42,
    alpha: float = 0.05,
) -> pd.DataFrame:
    """Bivariate local Moran's I for one pair of indicators in one ACS window.

    I_i = z_x[i] * (mean of z_y over i's neighbours), row-standardised queen weights.
    `x` and `y` are indexed by GEOID. The permutation test shuffles z_y over the counties
    999 times; p-values are two-sided and Benjamini-Hochberg adjusted across the counties.
    A county without a value for either indicator, or left without any neighbour that has
    both, is returned as "Not significant" with missing statistics.

    Returns one row per GEOID of `x`: GEOID, local_I, p_value, p_fdr, quadrant, cluster_raw, cluster_fdr.
    """
    geoids = [str(g) for g in x.index]
    xv = x.to_numpy(dtype=float)
    yv = y.reindex(x.index).to_numpy(dtype=float)
    out = pd.DataFrame({
        "GEOID": geoids, "local_I": np.nan, "p_value": np.nan, "p_fdr": np.nan,
        "quadrant": None, "cluster_raw": "Not significant", "cluster_fdr": "Not significant",
    })
    valid = np.isfinite(xv) & np.isfinite(yv)
    pos = {g: i for i, g in enumerate(geoids)}
    nb = neighbors[neighbors["GEOID"].isin(pos) & neighbors["neighbor"].isin(pos)]
    src = nb["GEOID"].map(pos).to_numpy(dtype=int)
    dst = nb["neighbor"].map(pos).to_numpy(dtype=int)
    link = valid[src] & valid[dst]                       # links between counties that both have data
    src, dst = src[link], dst[link]
    n = len(geoids)
    use = valid & (np.bincount(src, minlength=n) > 0)    # ... and that keep at least one neighbour
    if use.sum() < 4:
        return out
    idx = np.flatnonzero(use)
    sub = {g: k for k, g in enumerate(idx)}
    keep = use[src] & use[dst]
    s_i = np.array([sub[i] for i in src[keep]], dtype=int)
    d_i = np.array([sub[i] for i in dst[keep]], dtype=int)
    m = len(idx)
    w = np.zeros((m, m))
    w[s_i, d_i] = 1.0
    deg = w.sum(axis=1, keepdims=True)
    w = np.divide(w, deg, out=np.zeros_like(w), where=deg > 0)

    sx, sy = xv[idx].std(ddof=1), yv[idx].std(ddof=1)
    if not (sx > 0 and sy > 0):
        return out
    zx = (xv[idx] - xv[idx].mean()) / sx
    zy = (yv[idx] - yv[idx].mean()) / sy
    lag = w @ zy
    obs = zx * lag
    rng = np.random.default_rng(seed)
    perms = rng.permuted(np.tile(zy, (n_perm, 1)), axis=1)          # n_perm x m
    sim = (perms @ w.T) * zx                                         # each row: local statistics of one shuffle
    p = ((np.abs(sim) >= np.abs(obs)).sum(axis=0) + 1) / (n_perm + 1)
    p_fdr = _bh_fdr(p)
    quad = np.array([_bv_quadrant(a, b) for a, b in zip(zx, lag)], dtype=object)

    out.loc[idx, "local_I"] = obs
    out.loc[idx, "p_value"] = p
    out.loc[idx, "p_fdr"] = p_fdr
    out.loc[idx, "quadrant"] = quad
    out.loc[idx, "cluster_raw"] = np.where(p < alpha, quad, "Not significant")
    out.loc[idx, "cluster_fdr"] = np.where(p_fdr < alpha, quad, "Not significant")
    return out


def compute_bivariate_lisa(
    ind: pd.DataFrame,
    nb: pd.DataFrame,
    pairs: list[tuple[str, str]] | None = None,
    n_perm: int = 499,
) -> pd.DataFrame:
    """Bivariate local Moran's I for many indicator pairs and every ACS window in `ind`.

    A convenience wrapper around bivariate_lisa_pair(); the app itself computes one pair at a
    time. `pairs` defaults to every unordered pair of the indicator columns of `ind`.

    Returns columns: year, x_var, y_var, pair_label, GEOID, NAME,
                     local_I, p_value, p_fdr, quadrant, cluster_raw, cluster_fdr.
    """
    columns = ["year", "x_var", "y_var", "pair_label", "GEOID", "NAME",
               "local_I", "p_value", "p_fdr", "quadrant", "cluster_raw", "cluster_fdr"]
    available = [c for c in ind.columns
                 if c not in ("year", "GEOID", "NAME", "pop") and not c.endswith("_moe")]
    if pairs is None:
        pairs = bivariate_pairs(available)
    else:
        pairs = [(a, b) for a, b in pairs if a in available and b in available]
    frames = []
    for year, gy in ind.groupby("year"):
        gy = gy.set_index("GEOID")
        for x_var, y_var in pairs:
            res = bivariate_lisa_pair(gy[x_var], gy[y_var], nb, n_perm=n_perm)
            res.insert(0, "pair_label", f"{x_var} × {y_var}")
            res.insert(0, "y_var", y_var)
            res.insert(0, "x_var", x_var)
            res.insert(0, "year", year)
            res["NAME"] = res["GEOID"].map(gy["NAME"]) if "NAME" in gy.columns else ""
            frames.append(res[columns])
    if not frames:
        return pd.DataFrame(columns=columns)
    return pd.concat(frames, ignore_index=True)
