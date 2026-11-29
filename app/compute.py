"""Retrieve one state's ACS data and county boundaries and compute its results, inside the app.

This is a Python port of the parts of the R pipeline that the app shows (pipeline/R/01_data.R,
02_spatial_structure.R sections A0, A, B, D, D1, and 04_export.R). It writes the same files, in the same
format, as the R export, so the app reads a state built here exactly like a state built by the pipeline.

Kept identical to the R pipeline (and checked against it, see tests/test_compute.py):
  * ACS variables, derived indicators and their margins of error (tidycensus's moe_prop formula, controlled
    totals entering with a margin of zero);
  * the boundary rule (latest cartographic boundary file, or the window's own vintage where the county list
    changed), queen contiguity, island links to the nearest county, row-standardised weights;
  * local Moran's I and its two tests as spdep computes them: conditional permutation (sampling with
    replacement, rank-based two-sided p-value: spdep's "Pr(z != E(Ii)) Sim") and the analytic test
    (conditional moments); Benjamini-Hochberg FDR; quadrants; evidence grades.
Different by design:
  * random numbers come from numpy instead of R, so permutation p-values differ by Monte Carlo error (with
    9,999 permutations the cluster labels agree for nearly every county);
  * the margin-of-error stability check (500 draws x 999 permutations, as in R) is run only for the counties
    whose grade it can decide: those that are FDR-significant with the same label under the analytic test.
    Each county's permutation test depends only on its own draws, so those shares are the ones a run over
    every county would give; the other counties' shares are left empty;
  * the regression models, correlogram, weights sensitivity and the full bivariate table are not computed
    (the app computes a bivariate pair when it is asked for).

No Streamlit imports: the app calls build_state() and shows its progress.
"""
from __future__ import annotations

import io
import json
import math
import os
import shutil
import time
import zipfile
from datetime import datetime
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

import analysis as an

# ------------------------------------------------------------------ settings (as pipeline/R/00_config.R)
YEARS = (2012, 2017, 2022)
SEED = 42
N_PERM = 9999            # permutations for local and global Moran's I
STAB_DRAWS = 500         # margin-of-error draws per indicator and window
STAB_PERM = 999          # permutations per draw
ALPHA = 0.05
Z90 = 1.645
MIN_COUNTIES_SPATIAL = 10
MIN_COUNTIES_MODELS = 30
CB_FIRST_YEAR = 2013

ACS_VARS = {
    "pop": "B01003_001", "med_age": "B01002_001", "med_hh_income": "B19013_001", "med_home_value": "B25077_001",
    "pov_total": "B17001_001", "pov_below": "B17001_002", "lf_civ": "B23025_003", "unemployed": "B23025_005",
    "edu_total": "B15003_001", "edu_ba": "B15003_022", "edu_ma": "B15003_023", "edu_prof": "B15003_024",
    "edu_phd": "B15003_025", "gini": "B19083_001",
    "age_m65_66": "B01001_020", "age_m67_69": "B01001_021", "age_m70_74": "B01001_022", "age_m75_79": "B01001_023",
    "age_m80_84": "B01001_024", "age_m85p": "B01001_025", "age_f65_66": "B01001_044", "age_f67_69": "B01001_045",
    "age_f70_74": "B01001_046", "age_f75_79": "B01001_047", "age_f80_84": "B01001_048", "age_f85p": "B01001_049",
    "med_gross_rent": "B25064_001",
    "rentburd_total": "B25070_001", "rentburd_30_34": "B25070_007", "rentburd_35_39": "B25070_008",
    "rentburd_40_49": "B25070_009", "rentburd_50p": "B25070_010",
    "vacant_total": "B25002_001", "vacant_seasonal": "B25004_006",
    "units_total": "B25024_001", "units_mobile": "B25024_010",
    "veh_total": "B08201_001", "veh_zero": "B08201_002",
    "commute_total": "B08301_001", "commute_wfh": "B08301_021",
    "foreign_total": "B05002_001", "foreign_born": "B05002_013",
    "race_total": "B03002_001", "race_black": "B03002_004",
}
PROFILE_VARS = {"pct_manuf": "DP03_0035P"}


def subject_vars_for_year(year: int) -> dict:
    """S2701 "percent uninsured" is column C03 in the 2012 release and C05 from 2017 on."""
    return {"pct_uninsured": "S2701_C03_001" if year <= 2012 else "S2701_C05_001"}


INDICATORS = [
    ("poverty_rate", "Poverty rate", True),
    ("unemp_rate", "Unemployment rate", True),
    ("ba_plus_rate", "Bachelor's degree or higher (25+)", True),
    ("med_hh_income", "Median household income ($)", False),
    ("med_age", "Median age (years)", False),
    ("med_home_value", "Median home value ($)", False),
    ("gini_index", "Gini index of income inequality", False),
    ("pct_65_plus", "Population 65 and over (%)", True),
    ("med_gross_rent", "Median gross rent ($)", False),
    ("pct_renters_cost_burdened", "Renters cost-burdened, 30%+ of income (%)", True),
    ("pct_seasonal_units", "Seasonal/recreational housing units (%)", True),
    ("pct_mobile_homes", "Mobile homes (%)", True),
    ("pct_zero_vehicle", "Zero-vehicle households (%)", True),
    ("pct_work_from_home", "Worked from home (%)", True),
    ("pct_uninsured", "Uninsured (%)", True),
    ("pct_manufacturing", "Employed in manufacturing (%)", True),
    ("pct_foreign_born", "Foreign-born (%)", True),
    ("pct_black", "Non-Hispanic Black (%)", True),
]
IND_NAMES = [n for n, _, _ in INDICATORS]
IS_RATE = {n: r for n, _, r in INDICATORS}
LABELS = {n: lab for n, lab, _ in INDICATORS}

NS = "Not significant"
QUADRANTS = np.array(["Low-High", "High-Low", "Low-Low", "High-High"], dtype=object)  # see _quadrant()

ProgressFn = Callable[[float, str], None]


class BuildError(RuntimeError):
    """A problem a visitor should see in plain words (the Census API refused a request, and so on)."""


# ------------------------------------------------------------------ downloading
API_URL = "https://api.census.gov/data/{year}/acs/acs5{table}"
USER_AGENT = "county-spatial-structure (https://github.com/Erfankt/nc-county-spatial-structure)"
# Values the Census API puts in place of an estimate or margin it does not publish ("Notes on ACS Estimate
# and Annotation Values"); tidycensus turns them into NA, and so does this module.
ANNOTATION_VALUES = {-111111111.0, -222222222.0, -333333333.0, -444444444.0, -555555555.0,
                     -666666666.0, -777777777.0, -888888888.0, -999999999.0}


class Http:
    """The two kinds of request a build makes. Tests replace it with an offline stand-in."""

    cb_cache: dict = {}          # national boundary files, downloaded once per server process (shared)

    def __init__(self, tries: int = 3, timeout: float = 120):
        self.tries, self.timeout = tries, timeout

    def _get(self, url: str, params: dict | None = None):
        import requests

        last = None
        for i in range(self.tries):
            try:
                r = requests.get(url, params=params, timeout=self.timeout, headers={"User-Agent": USER_AGENT})
                if r.status_code < 500:
                    return r
                last = f"HTTP {r.status_code}"
            except requests.RequestException as e:      # a dropped connection is worth another try
                last = str(e)
            if i < self.tries - 1:
                time.sleep(3 * (i + 1))
        raise BuildError(f"Could not reach {url.split('?')[0]} ({last}).")

    def get_json(self, url: str, params: dict) -> list:
        for i in range(self.tries):
            r = self._get(url, params)
            text = " ".join(r.text.split())[:300]
            try:
                data = r.json()
            except ValueError:
                data = None
            if r.status_code == 200 and isinstance(data, list):
                return data
            # The API now and then fails a valid request with "There was an error while running your
            # query"; that is worth another try, anything else is not.
            if "error while running your query" in text.lower() and i < self.tries - 1:
                time.sleep(5 * (i + 1))
                continue
            if data is None and "key" in text.lower():
                raise BuildError("The Census API did not accept the API key. Check that it was copied in full "
                                 "and that you activated it with the link in the Census Bureau's email.")
            raise BuildError(f"The Census API answered with an error: {text}")
        raise BuildError("The Census API kept failing; please try again in a few minutes.")

    def get_bytes(self, url: str) -> bytes:
        r = self._get(url)
        if r.status_code != 200:
            raise BuildError(f"Could not download {url} (HTTP {r.status_code}).")
        return r.content


def fetch_acs(http: Http, fips: str, year: int, variables: dict, table: str = "", key: str | None = None) -> pd.DataFrame:
    """One ACS 5-year table for every county of a state, in tidycensus's wide layout:
    GEOID, NAME, <name>E, <name>M for every entry of `variables` ({name: code})."""
    codes = []
    for name, code in variables.items():
        codes += [(f"{name}E", f"{code}E"), (f"{name}M", f"{code}M")]
    frames = []
    for start in range(0, len(codes), 48):                     # the API takes at most 50 variables per call
        chunk = codes[start:start + 48]
        params = {"get": ",".join(["NAME"] + [c for _, c in chunk]), "for": "county:*", "in": f"state:{fips}"}
        if key:
            params["key"] = key
        rows = http.get_json(API_URL.format(year=year, table=table), params)
        head, body = rows[0], rows[1:]
        df = pd.DataFrame(body, columns=head)
        df["GEOID"] = df["state"].astype(str).str.zfill(2) + df["county"].astype(str).str.zfill(3)
        out = df[["GEOID", "NAME"]].copy()
        for name, code in chunk:
            v = pd.to_numeric(df[code], errors="coerce").astype(float)
            out[name] = v.where(~v.isin(ANNOTATION_VALUES))
        frames.append(out.set_index("GEOID"))
    wide = frames[0]
    for f in frames[1:]:
        wide = wide.join(f.drop(columns="NAME"), how="outer")
    return wide.reset_index().sort_values("GEOID", ignore_index=True)


# ------------------------------------------------------------------ indicators (as 01_data.R)
def moe_prop(num, denom, moe_num, moe_denom):
    """Margin of error of a proportion: tidycensus::moe_prop (Census Bureau formula), including its switch
    to the ratio formula when the term under the root is negative."""
    with np.errstate(divide="ignore", invalid="ignore"):
        prop = num / denom
        x = moe_num ** 2 - prop ** 2 * moe_denom ** 2
        ratio = np.sqrt(moe_num ** 2 + prop ** 2 * moe_denom ** 2) / denom
        return np.where(x < 0, ratio, np.sqrt(np.where(x < 0, 0, x)) / denom)


def moe_rowsum(*moes):
    """Root-sum-of-squares margin of error of a sum of estimates (missing if any margin is missing)."""
    return np.sqrt(sum(np.asarray(m, dtype=float) ** 2 for m in moes))


def moe_controlled(est, moe):
    """A total controlled to the Census Bureau's own estimates is published without a margin of error;
    the Bureau's guidance is to treat that margin as zero."""
    est, moe = np.asarray(est, dtype=float), np.asarray(moe, dtype=float)
    return np.where(np.isnan(moe) & ~np.isnan(est), 0.0, moe)


def derive_indicators(raw: pd.DataFrame) -> pd.DataFrame:
    """The 18 indicators and their margins of error from the downloaded estimates (one row per county and window)."""
    r = {c: raw[c].to_numpy(dtype=float) for c in raw.columns if c not in ("GEOID", "NAME", "year")}

    def E(n):
        return r[f"{n}E"]

    def M(n):
        return r[f"{n}M"]

    with np.errstate(divide="ignore", invalid="ignore"):
        ba = E("edu_ba") + E("edu_ma") + E("edu_prof") + E("edu_phd")
        age = ["m65_66", "m67_69", "m70_74", "m75_79", "m80_84", "m85p", "f65_66", "f67_69", "f70_74", "f75_79", "f80_84", "f85p"]
        age_e = sum(E(f"age_{a}") for a in age)
        rb = ["30_34", "35_39", "40_49", "50p"]
        rb_e = sum(E(f"rentburd_{b}") for b in rb)
        out = {
            "GEOID": raw["GEOID"].to_numpy(), "NAME": raw["NAME"].to_numpy(), "year": raw["year"].to_numpy(),
            "pop": E("pop"), "pop_moe": M("pop"),
            "poverty_rate": E("pov_below") / E("pov_total"),
            "poverty_rate_moe": moe_prop(E("pov_below"), E("pov_total"), M("pov_below"), M("pov_total")),
            "unemp_rate": E("unemployed") / E("lf_civ"),
            "unemp_rate_moe": moe_prop(E("unemployed"), E("lf_civ"), M("unemployed"), M("lf_civ")),
            "ba_plus_rate": ba / E("edu_total"),
            "ba_plus_rate_moe": moe_prop(ba, E("edu_total"), moe_rowsum(M("edu_ba"), M("edu_ma"), M("edu_prof"), M("edu_phd")),
                                         M("edu_total")),
            "med_hh_income": E("med_hh_income"), "med_hh_income_moe": M("med_hh_income"),
            "med_age": E("med_age"), "med_age_moe": M("med_age"),
            "med_home_value": E("med_home_value"), "med_home_value_moe": M("med_home_value"),
            "gini_index": E("gini"), "gini_index_moe": M("gini"),
            "pct_65_plus": age_e / E("pop"),
            "pct_65_plus_moe": moe_prop(age_e, E("pop"), moe_rowsum(*[M(f"age_{a}") for a in age]),
                                        moe_controlled(E("pop"), M("pop"))),
            "med_gross_rent": E("med_gross_rent"), "med_gross_rent_moe": M("med_gross_rent"),
            "pct_renters_cost_burdened": rb_e / E("rentburd_total"),
            "pct_renters_cost_burdened_moe": moe_prop(rb_e, E("rentburd_total"),
                                                      moe_rowsum(*[M(f"rentburd_{b}") for b in rb]), M("rentburd_total")),
            "pct_seasonal_units": E("vacant_seasonal") / E("vacant_total"),
            "pct_seasonal_units_moe": moe_prop(E("vacant_seasonal"), E("vacant_total"), M("vacant_seasonal"),
                                               moe_controlled(E("vacant_total"), M("vacant_total"))),
            "pct_mobile_homes": E("units_mobile") / E("units_total"),
            "pct_mobile_homes_moe": moe_prop(E("units_mobile"), E("units_total"), M("units_mobile"),
                                             moe_controlled(E("units_total"), M("units_total"))),
            "pct_zero_vehicle": E("veh_zero") / E("veh_total"),
            "pct_zero_vehicle_moe": moe_prop(E("veh_zero"), E("veh_total"), M("veh_zero"), M("veh_total")),
            "pct_work_from_home": E("commute_wfh") / E("commute_total"),
            "pct_work_from_home_moe": moe_prop(E("commute_wfh"), E("commute_total"), M("commute_wfh"), M("commute_total")),
            # S2701 / DP03 percentages arrive on a 0-100 scale
            "pct_uninsured": E("pct_uninsured") / 100, "pct_uninsured_moe": M("pct_uninsured") / 100,
            "pct_manufacturing": E("pct_manuf") / 100, "pct_manufacturing_moe": M("pct_manuf") / 100,
            "pct_foreign_born": E("foreign_born") / E("foreign_total"),
            "pct_foreign_born_moe": moe_prop(E("foreign_born"), E("foreign_total"), M("foreign_born"),
                                             moe_controlled(E("foreign_total"), M("foreign_total"))),
            "pct_black": E("race_black") / E("race_total"),
            "pct_black_moe": moe_prop(E("race_black"), E("race_total"), M("race_black"),
                                      moe_controlled(E("race_total"), M("race_total"))),
        }
    ind = pd.DataFrame(out)
    num = ind.columns.difference(["GEOID", "NAME", "year"])
    ind[num] = ind[num].apply(pd.to_numeric).where(np.isfinite(ind[num].apply(pd.to_numeric)))   # 0/0 -> missing
    ind["year"] = ind["year"].astype(int)
    return ind


def download_indicators(http: Http, fips: str, key: str | None, progress: ProgressFn) -> pd.DataFrame:
    frames, steps, done = [], 3 * len(YEARS), 0
    for year in YEARS:
        detail = fetch_acs(http, fips, year, ACS_VARS, "", key)
        done += 1
        progress(0.30 * done / steps, f"Downloaded ACS {year} detail tables")
        subject = fetch_acs(http, fips, year, subject_vars_for_year(year), "/subject", key)
        done += 1
        progress(0.30 * done / steps, f"Downloaded ACS {year} subject table")
        profile = fetch_acs(http, fips, year, PROFILE_VARS, "/profile", key)
        done += 1
        progress(0.30 * done / steps, f"Downloaded ACS {year} data profile")
        raw = (detail.merge(subject.drop(columns="NAME"), on="GEOID", how="left")
                     .merge(profile.drop(columns="NAME"), on="GEOID", how="left"))
        raw["year"] = year
        frames.append(raw)
    return derive_indicators(pd.concat(frames, ignore_index=True))


# ------------------------------------------------------------------ boundaries
def cb_url(vintage: int) -> str:
    """Cartographic boundary county file (1:500,000), national, as tigris::counties(cb = TRUE) uses it."""
    base = "https://www2.census.gov/geo/tiger"
    if vintage <= 2013:
        return f"{base}/GENZ{vintage}/cb_{vintage}_us_county_500k.zip"
    return f"{base}/GENZ{vintage}/shp/cb_{vintage}_us_county_500k.zip"


def load_cb(http: Http, fips: str, vintage: int) -> list[tuple[str, str, object]]:
    """(GEOID, NAME, shapely geometry in lon/lat) for every county of one state, sorted by GEOID."""
    import shapefile
    from shapely.geometry import shape as to_shape
    from shapely.validation import make_valid

    cache = getattr(http, "cb_cache", None)
    if cache is None:
        cache = {}
    if vintage not in cache:
        cache[vintage] = http.get_bytes(cb_url(vintage))
    zf = zipfile.ZipFile(io.BytesIO(cache[vintage]))

    def member(ext):
        names = [n for n in zf.namelist() if n.lower().endswith(ext)]
        return io.BytesIO(zf.read(names[0])) if names else None

    cpg = member(".cpg")
    encoding = cpg.read().decode("ascii", "ignore").strip() if cpg else "latin-1"
    reader = shapefile.Reader(shp=member(".shp"), shx=member(".shx"), dbf=member(".dbf"),
                              encoding=encoding or "latin-1", encodingErrors="replace")
    fields = [f[0] for f in reader.fields[1:]]
    gi, ni = fields.index("GEOID"), fields.index("NAME")
    out = []
    for i, rec in enumerate(reader.iterRecords()):
        geoid = str(rec[gi])
        if geoid[:2] != fips:
            continue
        g = to_shape(reader.shape(i).__geo_interface__)
        if not g.is_valid:
            g = make_valid(g)
        out.append((geoid, str(rec[ni]), g))
    if not out:
        raise BuildError(f"The {vintage} boundary file has no counties for state code {fips}.")
    return sorted(out, key=lambda t: t[0])


def _vertex_lonlat(geoms) -> np.ndarray:
    import shapely

    return np.vstack([shapely.get_coordinates(shapely.get_exterior_ring(p))
                      for g in geoms for p in getattr(g, "geoms", [g]) if p.geom_type == "Polygon"])


def state_centre(geoms) -> tuple[float, float]:
    """Spherical mean of the boundary vertices, as state_crs() in helpers.R (handles Alaska)."""
    xy = np.radians(_vertex_lonlat(geoms))
    lam, phi = xy[:, 0], xy[:, 1]
    v = np.array([np.mean(np.cos(phi) * np.cos(lam)), np.mean(np.cos(phi) * np.sin(lam)), np.mean(np.sin(phi))])
    return math.degrees(math.atan2(v[1], v[0])), math.degrees(math.atan2(v[2], math.hypot(v[0], v[1])))


def laea(geom, lon0: float, lat0: float):
    """Project a lon/lat geometry to Lambert azimuthal equal-area (sphere, metres) centred on lon0, lat0."""
    import shapely

    R = 6371008.8
    l0, p0 = math.radians(lon0), math.radians(lat0)

    def fwd(c):
        lam, phi = np.radians(c[:, 0]), np.radians(c[:, 1])
        k = np.sqrt(2 / (1 + math.sin(p0) * np.sin(phi) + math.cos(p0) * np.cos(phi) * np.cos(lam - l0)))
        return np.column_stack([R * k * np.cos(phi) * np.sin(lam - l0),
                                R * k * (math.cos(p0) * np.sin(phi) - math.sin(p0) * np.cos(phi) * np.cos(lam - l0))])

    return shapely.transform(geom, fwd)


def queen_neighbours(geoms, geoms_projected=None) -> tuple[list[np.ndarray], list[tuple[int, int]]]:
    """Queen contiguity (any shared boundary point), with every county that has no neighbour linked in both
    directions to the county whose boundary is nearest (build_queen_nb() in helpers.R).
    Returns the neighbour lists (sorted indices) and the island links made, as (island, linked_to) pairs."""
    import shapely
    from shapely import STRtree

    n = len(geoms)
    tree = STRtree(geoms)
    a, b = tree.query(geoms, predicate="intersects")
    nb = [set() for _ in range(n)]
    for i, j in zip(a.tolist(), b.tolist()):
        if i != j:
            nb[i].add(j)
            nb[j].add(i)
    links = []
    proj = geoms_projected if geoms_projected is not None else geoms
    for i in [i for i in range(n) if not nb[i]]:          # islands, as found before any link is made
        if n < 2:
            break
        others = np.array([k for k in range(n) if k != i])
        d = shapely.distance(proj[i], np.asarray(proj, dtype=object)[others])
        j = int(others[int(np.argmin(d))])
        nb[i].add(j)
        nb[j].add(i)
        links.append((i, j))
    return [np.array(sorted(s), dtype=int) for s in nb], links


def subset_neighbours(nb: list[np.ndarray], ok: np.ndarray) -> list[np.ndarray]:
    """Neighbour lists restricted to the counties in `ok`, re-indexed (subset.listw in spdep)."""
    pos = np.full(len(nb), -1)
    pos[ok] = np.arange(int(ok.sum()))
    return [pos[nb[i]][pos[nb[i]] >= 0] for i in np.flatnonzero(ok)]


def _padded(nb: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    card = np.array([len(x) for x in nb], dtype=int)
    kmax = max(1, int(card.max()) if len(card) else 1)
    idx = np.zeros((len(nb), kmax), dtype=int)
    for i, x in enumerate(nb):
        idx[i, :len(x)] = x
    return idx, card


def _lag(v: np.ndarray, idx: np.ndarray, card: np.ndarray) -> np.ndarray:
    """Row-standardised spatial lag; a county without neighbours gets 0 (zero.policy = TRUE)."""
    mask = np.arange(idx.shape[1])[None, :] < card[:, None]
    s = (v[idx] * mask).sum(axis=1)
    return np.divide(s, card, out=np.zeros(len(v)), where=card > 0)


# ------------------------------------------------------------------ statistics
def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (p.adjust(p, "fdr")); missing values stay missing and are not counted."""
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if m:
        q = p[ok]
        order = np.argsort(q)[::-1]
        adj = np.minimum.accumulate(q[order] * m / np.arange(m, 0, -1))
        res = np.empty(m)
        res[order] = np.minimum(adj, 1.0)
        out[ok] = res
    return out


def _quadrant(z: np.ndarray, lagz: np.ndarray) -> np.ndarray:
    """Moran-scatterplot quadrant; zero counts as high (quadrant() in helpers.R)."""
    return QUADRANTS[(z >= 0).astype(int) + 2 * ((z >= 0) == (lagz >= 0)).astype(int)]


def _norm_sf2(zscore: np.ndarray) -> np.ndarray:
    """Two-sided normal p-value 2 * P(Z > |z|)."""
    with np.errstate(invalid="ignore"):
        return np.array([math.erfc(abs(v) / math.sqrt(2)) if np.isfinite(v) else np.nan for v in zscore])


def local_moran_analytic(x: np.ndarray, idx: np.ndarray, card: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Local Moran's I and its analytic two-sided p-value, as spdep::localmoran (conditional = TRUE, mlvar = TRUE)."""
    n = len(x)
    z = x - x.mean()
    m2 = float((z ** 2).sum() / n)
    lz = _lag(z, idx, card)
    ii = z / m2 * lz
    wi = (card > 0).astype(float)                      # row sums of the weights
    wi2 = np.divide(1.0, card, out=np.zeros(n), where=card > 0)   # sums of squared weights
    e = -(z ** 2 * wi) / ((n - 1) * m2)
    var = (z / m2) ** 2 * (n / (n - 2)) * (wi2 - wi ** 2 / (n - 1)) * (m2 - z ** 2 / (n - 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        zs = (ii - e) / np.sqrt(var)
    return ii, _norm_sf2(zs)


def local_moran_perm_p(z: np.ndarray, s2: float, lz: np.ndarray, idx: np.ndarray, card: np.ndarray, nsim: int,
                       rng: np.random.Generator, obs: np.ndarray | None = None, chunk: int = 1000) -> np.ndarray:
    """Conditional-permutation p-values of local Moran's I, as spdep::localmoran_perm column "Pr(z != E(Ii)) Sim".

    For county i, `nsim` sets of card[i] values are drawn with replacement from the other counties' values,
    I is recomputed for each, and the rank of the observed I among them is turned into a two-sided p-value
    2 * min(r, nsim + 2 - r) / (nsim + 1), r being the (truncated) average rank. `obs` limits the test to
    some counties (all by default). A county without neighbours gets NaN.
    """
    n = len(z)
    obs = np.arange(n) if obs is None else np.asarray(obs, dtype=int)
    k = card[obs]
    out = np.full(len(obs), np.nan)
    has = k > 0
    if not has.any() or n < 2:
        return out
    o, k = obs[has], k[has]
    zi = z[o]
    ii = zi / s2 * lz[o]
    kmax = int(k.max())
    mask = np.arange(kmax)[None, None, :] < k[:, None, None]
    less = np.zeros(len(o))
    equal = np.zeros(len(o))
    step = max(1, min(chunk, int(2e6 // max(1, len(o) * kmax))))     # keep each block to about 2 million values
    for start in range(0, nsim, step):
        c = min(step, nsim - start)
        draw = rng.integers(0, n - 1, size=(len(o), c, kmax), dtype=np.int32)
        draw += draw >= o[:, None, None].astype(np.int32)             # the other counties only
        sims = (zi / s2)[:, None] * ((z[draw] * mask).sum(axis=2) / k[:, None])
        less += (sims < ii[:, None]).sum(axis=1)
        equal += (sims == ii[:, None]).sum(axis=1)
    r = np.floor(1 + less + equal / 2)
    out[has] = 2 * np.minimum(r, nsim + 2 - r) / (nsim + 1)
    return out


def testable(x: np.ndarray) -> bool:
    ok = ~np.isnan(x)
    return int(ok.sum()) >= 4 and float(np.var(x[ok])) > 0


def classify_local(x: np.ndarray, nb: list[np.ndarray], nsim: int, rng: np.random.Generator) -> pd.DataFrame:
    """Local Moran's I, permutation and analytic tests, FDR, labels; counties without a value get NA rows
    labelled "Not significant" (classify_local() in helpers.R, both methods at once)."""
    n = len(x)
    res = pd.DataFrame({"local_I": np.nan, "p_value": np.nan, "p_fdr": np.nan, "quadrant": None,
                        "cluster_raw": NS, "cluster_fdr": NS, "cluster_analytic": NS}, index=range(n))
    if not testable(x):
        return res
    ok = ~np.isnan(x)
    idx, card = _padded(subset_neighbours(nb, ok))
    xs = x[ok]
    ii, p_an = local_moran_analytic(xs, idx, card)
    z = xs - xs.mean()
    s2 = float((z ** 2).sum() / len(z))
    lz = _lag(z, idx, card)
    p = local_moran_perm_p(z, s2, lz, idx, card, nsim, rng)
    q = _quadrant(z, lz)
    p_fdr = bh_fdr(p)
    rows = np.flatnonzero(ok)
    res.loc[rows, "local_I"] = ii
    res.loc[rows, "p_value"] = p
    res.loc[rows, "p_fdr"] = p_fdr
    res.loc[rows, "quadrant"] = q
    res.loc[rows, "cluster_raw"] = np.where(p < ALPHA, q, NS)
    res.loc[rows, "cluster_fdr"] = np.where(p_fdr < ALPHA, q, NS)
    res.loc[rows, "cluster_analytic"] = np.where(bh_fdr(p_an) < ALPHA, q, NS)
    return res


def global_moran(x: np.ndarray, nb: list[np.ndarray], nsim: int, rng: np.random.Generator) -> tuple[float, float]:
    """Global Moran's I and its one-sided permutation p-value (spdep::moran.mc, alternative = "greater")."""
    if not testable(x):
        return np.nan, np.nan
    ok = ~np.isnan(x)
    idx, card = _padded(subset_neighbours(nb, ok))
    xs = x[ok]
    # spdep's moran(adjust.n = TRUE): counties left without any neighbour do not count in n (nor in S0)
    n = float((card > 0).sum())
    s0 = float((card > 0).sum())
    mask = np.arange(idx.shape[1])[None, :] < card[:, None]
    w = np.divide(mask, card[:, None], out=np.zeros(mask.shape), where=card[:, None] > 0)

    def moran(v):            # v: (..., n)
        z = v - v.mean(axis=-1, keepdims=True)
        lag = (z[..., idx] * w).sum(axis=-1)
        return n / s0 * (z * lag).sum(axis=-1) / (z ** 2).sum(axis=-1)

    obs = float(moran(xs))
    sims = np.concatenate([moran(rng.permuted(np.tile(xs, (min(1000, nsim - s), 1)), axis=1))
                           for s in range(0, nsim, 1000)])
    xrank = 1 + (sims < obs).sum() + ((sims == obs).sum()) / 2          # average rank among nsim + 1 values
    diff = max(nsim - xrank, 0)
    return obs, (diff + 1) / (nsim + 1)


def stability(x: np.ndarray, moe: np.ndarray, is_rate: bool, nb: list[np.ndarray], base_raw: np.ndarray,
              select: np.ndarray, draws: int, nsim: int, rng: np.random.Generator) -> dict:
    """Margin-of-error stability (stability_run() in helpers.R) for the counties in `select`.

    Every county's value is redrawn from Normal(estimate, (MOE / 1.645)^2), clipped to [0, 1] for rates, and the
    conditional permutation test is repeated, draw after draw, for the selected counties; the share of draws in
    which a county keeps its nominal label (`base_raw`) is what the evidence grade uses. A county's permutation
    test depends only on its own draws, so these shares are the ones a run over every county would give.
    Returns per-county shares (NaN for counties not resampled, and for every county when no margin of error
    was published).
    """
    n = len(x)
    out = {"same": np.full(n, np.nan), "sig": np.full(n, np.nan), "median_p": np.full(n, np.nan)}
    ok = ~np.isnan(x)
    se = moe / Z90
    se = np.where(np.isnan(se), 0.0, se)
    if not testable(x) or not np.any(se[ok] > 0):
        return out                                    # nothing to resample: stability not assessed
    idx, card = _padded(subset_neighbours(nb, ok))
    pos = np.cumsum(ok) - 1
    has_nb = np.zeros(len(x), dtype=bool)
    has_nb[ok] = card > 0
    sel_full = ok & has_nb & (base_raw != NS) & np.asarray(select, dtype=bool)
    if not sel_full.any():
        return out
    sel = pos[sel_full]                               # positions among the counties with a value
    xs, ses = x[ok], se[ok]
    base = base_raw[sel_full]
    sims = rng.normal(xs, ses, size=(draws, len(xs)))
    if is_rate:
        sims = np.clip(sims, 0, 1)
    ps = np.empty((draws, len(sel)))
    labs = np.empty((draws, len(sel)), dtype=object)
    n, k = len(xs), card[sel]
    kmax = max(1, int(k.max()))
    mask = np.arange(kmax)[None, :] < k[:, None]                     # (m, kmax)
    # several draws at a time, each block holding about 2 million sampled values
    per_draw = len(sel) * nsim * kmax
    block = max(1, int(2e6 // max(1, per_draw)))
    pstep = nsim if per_draw <= 2e6 else max(1, int(2e6 // (len(sel) * kmax)))
    for d0 in range(0, draws, block):
        v = sims[d0:d0 + block]                                       # (D, n)
        D = len(v)
        z = v - v.mean(axis=1, keepdims=True)
        s2 = (z ** 2).sum(axis=1) / n
        lzs = (z[:, idx[sel, :kmax]] * mask[None]).sum(axis=2) / k[None, :]   # neighbours' mean, (D, m)
        coef = z[:, sel] / s2[:, None]
        ii = coef * lzs
        less = np.zeros((D, len(sel)))
        equal = np.zeros((D, len(sel)))
        rows = np.arange(D)[:, None, None, None]
        for p0 in range(0, nsim, pstep):
            c = min(pstep, nsim - p0)
            draw = rng.integers(0, n - 1, size=(D, len(sel), c, kmax), dtype=np.int32)
            draw += draw >= sel[None, :, None, None].astype(np.int32)  # the other counties only
            s = (z[rows, draw] * mask[None, :, None, :]).sum(axis=3) / k[None, :, None]
            simv = coef[:, :, None] * s
            less += (simv < ii[:, :, None]).sum(axis=2)
            equal += (simv == ii[:, :, None]).sum(axis=2)
        r = np.floor(1 + less + equal / 2)
        p = 2 * np.minimum(r, nsim + 2 - r) / (nsim + 1)
        ps[d0:d0 + D] = p
        q = _quadrant(z[:, sel].ravel(), lzs.ravel()).reshape(D, len(sel))
        labs[d0:d0 + D] = np.where(p < ALPHA, q, NS)
    out["same"][sel_full] = (labs == base[None, :]).mean(axis=0)
    out["sig"][sel_full] = (labs != NS).mean(axis=0)
    out["median_p"][sel_full] = np.median(ps, axis=0)
    return out


# ------------------------------------------------------------------ export helpers
def _signif(x: float, digits: int = 2) -> float:
    return 0.0 if x == 0 else round(x, -int(math.floor(math.log10(abs(x)))) + digits - 1)


def _feature_collection(geoids, names, geoms, tol_deg: float) -> dict:
    import shapely
    from shapely.geometry import mapping

    feats = []
    for geoid, name, g in zip(geoids, names, geoms):
        s = shapely.simplify(g, tol_deg, preserve_topology=True)
        if s.is_empty or s.geom_type not in ("Polygon", "MultiPolygon"):
            s = g                                   # a county smaller than the tolerance keeps its outline
        s = shapely.transform(s, lambda c: np.round(c, 4))
        feats.append({"type": "Feature", "properties": {"GEOID": geoid, "NAME": name}, "geometry": mapping(s)})
    return {"type": "FeatureCollection", "features": feats}


def _write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, default=str), encoding="utf-8")


def _clean(obj):
    """NaN -> None for JSON."""
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    return obj


def cache_root() -> Path:
    """Where states calculated in the app are kept (until the server restarts); see analysis.CACHE_ROOT."""
    return an.CACHE_ROOT


# ------------------------------------------------------------------ the whole build
def build_state(abbr: str, out_root: Path | None = None, key: str | None = None,
                progress: ProgressFn | None = None, http: Http | None = None,
                n_perm: int = N_PERM, stab_draws: int = STAB_DRAWS, stab_perm: int = STAB_PERM) -> Path:
    """Download, analyse and export one state into <out_root>/<ST>/. Returns that folder."""
    t0 = time.time()
    abbr = abbr.upper()
    if abbr not in an.STATE_FIPS:
        raise BuildError(f"Unknown state '{abbr}'.")
    fips, name = an.STATE_FIPS[abbr], an.STATE_NAMES[abbr]
    out_root = Path(out_root) if out_root else cache_root()
    http = http or Http()
    say = progress or (lambda f, m: None)

    # ---- data
    say(0.0, f"Downloading ACS 5-year estimates for {name}")
    ind = download_indicators(http, fips, key, say)

    # ---- boundaries: latest file, or the window's own vintage where the county list changed (01_data.R)
    say(0.31, "Downloading county boundaries")
    latest_v = max(max(YEARS), CB_FIRST_YEAR)
    cbs = {latest_v: load_cb(http, fips, latest_v)}
    windows, notes = {}, []
    for year in YEARS:
        ids = sorted(ind.loc[ind["year"] == year, "GEOID"])
        v = latest_v
        if ids != [t[0] for t in cbs[latest_v]]:
            own = max(year, CB_FIRST_YEAR)
            try:
                cbs.setdefault(own, load_cb(http, fips, own))
                v = own
            except BuildError as e:
                notes.append(str(e))
        recs = cbs[v]
        if ids != [t[0] for t in recs]:
            common = sorted(set(ids) & {t[0] for t in recs})
            if not common:
                raise BuildError(f"{name} {year}: the {v} boundary file and the ACS share no county codes.")
            notes.append(f"{year}: kept the {len(common)} counties present in both the ACS and the {v} boundary file.")
            recs = [t for t in recs if t[0] in set(common)]
            ind = ind[(ind["year"] != year) | ind["GEOID"].isin(common)]
        windows[year] = {"vintage": v, "geoid": [t[0] for t in recs], "name": [t[1] for t in recs],
                         "geom": [t[2] for t in recs]}
    lon0, lat0 = state_centre(windows[max(YEARS)]["geom"])
    n_by_year = {y: len(w["geoid"]) for y, w in windows.items()}
    spatial = min(n_by_year.values()) >= MIN_COUNTIES_SPATIAL

    build = out_root / f".{abbr}_building"
    shutil.rmtree(build, ignore_errors=True)
    build.mkdir(parents=True)

    # ---- boundaries and neighbours for the app
    proj_latest = [laea(g, lon0, lat0) for g in windows[max(YEARS)]["geom"]]
    xs = np.concatenate([np.asarray(p.bounds)[[0, 2]] for p in proj_latest])
    ys = np.concatenate([np.asarray(p.bounds)[[1, 3]] for p in proj_latest])
    tol_m = max(50.0, _signif(max(xs.max() - xs.min(), ys.max() - ys.min()) / 3200, 2))
    files, nb_files, islands = {}, {}, []
    for year in YEARS:
        w = windows[year]
        own = w["vintage"] != windows[max(YEARS)]["vintage"]
        gf = f"counties_{year}.geojson" if own else "counties.geojson"
        nf = f"neighbors_{year}.csv" if own else "neighbors.csv"
        files[str(year)] = gf
        if not (build / gf).exists():
            _write_json(build / gf, _feature_collection(w["geoid"], w["name"], w["geom"], tol_m / 111_320))
        if spatial:
            nb_files[str(year)] = nf
            proj = proj_latest if not own else [laea(g, lon0, lat0) for g in w["geom"]]
            nb, links = queen_neighbours(w["geom"], proj)
            w["nb"] = nb
            if not (build / nf).exists():
                g = np.array(w["geoid"])
                pd.DataFrame({"GEOID": np.repeat(g, [len(x) for x in nb]),
                              "neighbor": g[np.concatenate(nb)] if nb else []}).to_csv(build / nf, index=False)
            for i, j in links:
                islands.append({"year": year, "GEOID": w["geoid"][i], "NAME": w["name"][i],
                                "linked_to": w["geoid"][j], "linked_to_NAME": w["name"][j]})

    ind = ind.sort_values(["year", "GEOID"], ignore_index=True)
    ind.to_csv(build / "indicators.csv", index=False)
    latest = ind[ind["year"] == max(YEARS)]
    moe_rows = []
    for nm, lab, rate in INDICATORS:
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = (latest[f"{nm}_moe"] / latest[nm].abs()).to_numpy(dtype=float)
        rel = rel[np.isfinite(rel)]
        moe_rows.append({"name": nm, "label": lab, "is_rate": rate,
                         "median_rel_moe_pct": 100 * float(np.median(rel)) if len(rel) else np.nan,
                         "max_rel_moe_pct": 100 * float(np.max(rel)) if len(rel) else np.nan})
    pd.DataFrame(moe_rows).to_csv(build / "acs_moe_summary.csv", index=False)

    # ---- statistics
    if spatial:
        local_rows, stab_rows, glob_rows = [], [], []
        jobs = [(y, k) for y in YEARS for k in range(len(IND_NAMES))]
        for j, (year, k) in enumerate(jobs):
            v = IND_NAMES[k]
            w = windows[year]
            d = ind[ind["year"] == year].set_index("GEOID").reindex(w["geoid"])
            x = d[v].to_numpy(dtype=float)
            moe = d[f"{v}_moe"].to_numpy(dtype=float)
            say(0.40 + 0.58 * j / len(jobs), f"{LABELS[v]}, {an.window_label(year)}")
            res = classify_local(x, w["nb"], n_perm, np.random.default_rng([SEED, year, k, 1]))
            # Only a county that is FDR-significant with the same label under the analytic test can be graded
            # "Robust", and only for those does the stability share decide anything.
            candidates = (res["cluster_fdr"] != NS) & (res["cluster_analytic"] == res["cluster_fdr"])
            st = stability(x, moe, IS_RATE[v], w["nb"], res["cluster_raw"].to_numpy(), candidates.to_numpy(),
                           stab_draws, stab_perm, np.random.default_rng([SEED, year, k, 2]))
            gi, gp = global_moran(x, w["nb"], n_perm, np.random.default_rng([SEED, year, k, 3]))
            base = pd.DataFrame({"GEOID": w["geoid"], "NAME": w["name"], "year": year, "indicator": v, "value": x})
            local_rows.append(pd.concat([base, res.drop(columns="cluster_analytic")], axis=1))
            stab_rows.append(pd.DataFrame({
                "year": year, "indicator": v, "GEOID": w["geoid"], "NAME": w["name"],
                "cluster_headline_fdr": res["cluster_fdr"], "cluster_headline_raw": res["cluster_raw"],
                "cluster_analytic": res["cluster_analytic"],
                "share_draws_same_raw_class": st["same"], "share_draws_raw_significant": st["sig"],
                "median_perm_p": st["median_p"]}))
            glob_rows.append({"year": year, "indicator": v, "moran_I": gi, "p_value": gp, "label": LABELS[v]})
        local = pd.concat(local_rows, ignore_index=True)[
            ["GEOID", "NAME", "year", "indicator", "value", "local_I", "p_value", "p_fdr", "quadrant",
             "cluster_raw", "cluster_fdr"]]
        stab = pd.concat(stab_rows, ignore_index=True)
        local.to_csv(build / "local_clusters.csv", index=False)
        stab.to_csv(build / "stability_county.csv", index=False)
        pd.DataFrame(glob_rows).to_csv(build / "global_moran.csv", index=False)

        cv = an.compute_cv_tiers(ind[["year", "GEOID", "NAME"] + [c for c in ind.columns
                                                                 if c.split("_moe")[0] in IND_NAMES]])
        names = local[["year", "GEOID", "NAME"]].drop_duplicates()
        cv = cv.drop(columns="NAME").merge(names, on=["year", "GEOID"], how="inner")[
            ["year", "indicator", "GEOID", "NAME", "cv_pct", "cv_tier"]]
        cv.to_csv(build / "cv_tiers.csv", index=False)
        an.compute_evidence_grades(cv, local, stab).to_csv(build / "evidence_grades.csv", index=False)

    # ---- metadata (written last: a folder counts as built once it has metadata.json)
    meta = {
        "built_at": datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z"),
        "built_by": "app",
        "state": {"abbr": abbr, "name": name, "fips": fips},
        "n_counties": {str(y): n for y, n in n_by_year.items()},
        "analysis": "full" if spatial else "values_only",
        "has_models": False,
        "quick_build": False,
        "acs_windows": list(YEARS),
        "acs_note": "ACS 5-year estimates; windows end in the listed years",
        "boundaries": {"source": "U.S. Census Bureau cartographic boundary files, 1:500,000",
                       "vintage": {str(y): w["vintage"] for y, w in windows.items()},
                       "files": files, "neighbors": nb_files, "simplified_to_m": tol_m},
        "weights_note": "Queen contiguity, row-standardised; island counties without a land neighbour are "
                        "linked to the nearest county.",
        "island_links": islands,
        "indicators": [{"name": n, "label": lab, "is_rate": r} for n, lab, r in INDICATORS],
        "parameters": {"seed": SEED, "n_permutations": n_perm, "stability_draws": stab_draws,
                       "stability_permutations": stab_perm, "stability_scope": "counties that are FDR-significant with the same label under the analytic test",
                       "alpha": ALPHA, "moe_confidence": 0.90, "min_counties_spatial": MIN_COUNTIES_SPATIAL,
                       "min_counties_models": MIN_COUNTIES_MODELS},
        "notes": notes,
        "build_seconds": round(time.time() - t0, 1),
        "software": "app/compute.py (Python port of the R pipeline)",
    }
    _write_json(build / "metadata.json", _clean(meta))

    target = out_root / abbr
    shutil.rmtree(target, ignore_errors=True)
    os.replace(build, target)
    say(1.0, f"{name} is ready")
    return target


def zip_folder(folder: Path) -> bytes:
    """A state's result folder as a zip (to keep a state calculated in the app)."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(Path(folder).iterdir()):
            if p.is_file():
                z.write(p, f"{Path(folder).name}/{p.name}")
    return buf.getvalue()
