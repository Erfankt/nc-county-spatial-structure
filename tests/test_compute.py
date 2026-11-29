"""Tests for app/compute.py, the in-app version of the pipeline. No network: the Census services are replaced
by an offline stand-in that serves synthetic numbers in the formats the real services use."""
import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "app"))
import analysis as an  # noqa: E402
import compute as cp  # noqa: E402

shapely = pytest.importorskip("shapely")
shapefile = pytest.importorskip("shapefile")
from shapely.geometry import box, mapping  # noqa: E402


# ------------------------------------------------------------------ the same definitions as the R pipeline
def test_variables_and_indicators_agree_with_the_r_configuration():
    text = (ROOT / "pipeline" / "R" / "00_config.R").read_text(encoding="utf-8")
    acs = text[text.index("ACS_VARS <- c("):text.index("# ---- ACS variables: subject tables")]
    assert dict(re.findall(r'(\w+)\s*=\s*"(B\d{5}_\d{3})"', acs)) == cp.ACS_VARS
    prof = text[text.index("PROFILE_VARS <- c("):text.index("# ---- Indicators analysed")]
    assert dict(re.findall(r'(\w+)\s*=\s*"(DP\w+)"', prof)) == cp.PROFILE_VARS
    ind = text[text.index("INDICATORS <- tibble::tibble("):text.index("# ---- Folders")]
    names = re.findall(r'"(\w+)"', ind[:ind.index("label")])
    labels = re.findall(r'"([^"]+)"', ind[ind.index("label"):ind.index("is_rate")])
    rates = re.findall(r"TRUE|FALSE", ind[ind.index("is_rate"):])
    assert [(n, lab, r == "TRUE") for n, lab, r in zip(names, labels, rates)] == cp.INDICATORS
    data_r = (ROOT / "pipeline" / "R" / "01_data.R").read_text(encoding="utf-8")
    assert '"S2701_C03_001" else "S2701_C05_001"' in data_r
    assert cp.subject_vars_for_year(2012) == {"pct_uninsured": "S2701_C03_001"}
    assert cp.subject_vars_for_year(2022) == {"pct_uninsured": "S2701_C05_001"}


def test_margins_of_error():
    # tidycensus::moe_prop, by hand: sqrt(20^2 - 0.1^2 * 50^2) / 1000
    assert cp.moe_prop(100.0, 1000.0, 20.0, 50.0) == pytest.approx(np.sqrt(400 - 25) / 1000)
    # negative term under the root: the ratio formula sqrt(MOEn^2 + p^2 MOEd^2) / d
    assert cp.moe_prop(500.0, 1000.0, 5.0, 100.0) == pytest.approx(np.sqrt(25 + 0.25 * 10000) / 1000)
    assert np.isnan(cp.moe_prop(100.0, 1000.0, np.nan, 50.0))
    assert list(cp.moe_controlled([1000.0, 2000.0, np.nan], [np.nan, 150.0, np.nan])[:2]) == [0.0, 150.0]
    assert cp.moe_rowsum([3.0], [4.0])[0] == 5.0


# ------------------------------------------------------------------ statistics against spdep
X16 = np.array([3.1, 2.7, 5.0, 4.4, 1.2, 0.9, 6.3, 7.1, 2.2, 1.8, 5.9, 8.0, 0.5, 1.1, 4.8, 9.2])
# spdep 1.3-1 on a 4 x 4 grid of unit squares (st_make_grid order), queen contiguity, style "W":
II_SPDEP = [0.31438134553163, 0.133549034921343, 0.0377239763472052, 0.117363977834802, 0.752091933504407,
            0.216690840120495, 0.151087805422292, 0.841062144371304, 0.753877050094834, 0.36336048198148,
            0.23922793707464, 1.50762467923686, 1.15999107441705, 0.404494031016401, 0.133549034921343,
            1.64524526758154]
P_SPDEP = [0.0891604166665226, 0.434862986906895, 0.745784298426455, 0.141418887678944, 0.0380911805330784,
           0.285686735980642, 0.355792373637554, 0.0319079983475312, 0.00284926143370492, 0.0517883327534617,
           0.131316392892513, 0.00220168419729181, 0.0634990028748944, 0.238796578907266, 0.228595965315201,
           0.0416271481338612]


def grid(n=4, x0=0.0, y0=0.0):
    return [box(x0 + c, y0 + r, x0 + c + 1, y0 + r + 1) for r in range(n) for c in range(n)]


def test_queen_contiguity_and_island_links():
    nb, links = cp.queen_neighbours(grid())
    assert list(nb[0]) == [1, 4, 5]                          # spdep: 2, 5, 6 (1-based)
    assert list(nb[5]) == [0, 1, 2, 4, 6, 8, 9, 10]
    assert links == []
    geoms = grid() + [box(10, 10, 11, 11)]                    # an island far to the north-east
    nb, links = cp.queen_neighbours(geoms)
    assert links == [(16, 15)]                                # linked to the nearest square (the top-right corner)
    assert 16 in nb[15] and list(nb[16]) == [15]


def test_local_moran_and_analytic_test_match_spdep():
    nb, _ = cp.queen_neighbours(grid())
    idx, card = cp._padded(nb)
    ii, p = cp.local_moran_analytic(X16, idx, card)
    assert ii == pytest.approx(II_SPDEP, abs=1e-12)
    assert p == pytest.approx(P_SPDEP, abs=1e-12)
    gi, gp = cp.global_moran(X16, nb, 999, np.random.default_rng(1))
    assert gi == pytest.approx(0.548207538398602, abs=1e-12)
    assert 0 < gp < 0.01


def test_benjamini_hochberg_matches_r():
    p = np.array([0.01, np.nan, 0.04, 0.03, 0.5, np.nan, 0.002])
    assert np.allclose(cp.bh_fdr(p), [0.025, np.nan, 0.05, 0.05, 0.5, np.nan, 0.01], equal_nan=True)


def test_permutation_p_values():
    nb, _ = cp.queen_neighbours(grid(6))
    x = np.zeros(36)
    hot = [r * 6 + c for r in range(3) for c in range(3)]       # a planted 3 x 3 hot spot in one corner
    x[hot] = 10.0
    x += np.random.default_rng(0).normal(0, 0.01, 36)
    res = cp.classify_local(x, nb, 999, np.random.default_rng(1))
    assert res.loc[0, "cluster_raw"] == res.loc[7, "cluster_raw"] == "High-High"   # all their neighbours are hot
    p = res["p_value"].to_numpy(float)
    assert np.all((p >= 2 / 1000 - 1e-12) & (p <= 1))
    assert np.allclose(p * 1000 / 2, np.round(p * 1000 / 2))  # p = 2 * min(r, nsim + 2 - r) / (nsim + 1), as in spdep
    assert p[7] == pytest.approx(2 / 1000)                    # every permutation falls below the observed I
    again = cp.classify_local(x, nb, 999, np.random.default_rng(1))
    pd.testing.assert_frame_equal(res, again)                 # seeded: reproducible
    # labels follow the p-values, and FDR-adjusted p-values are never below the raw ones
    assert ((res["cluster_raw"] != "Not significant") == (p < 0.05)).all()
    assert (res["p_fdr"].to_numpy(float) >= p - 1e-12).all()


def test_missing_values_are_left_out():
    nb, _ = cp.queen_neighbours(grid())
    x = X16.copy()
    x[5] = np.nan
    res = cp.classify_local(x, nb, 199, np.random.default_rng(1))
    assert np.isnan(res.loc[5, "local_I"]) and res.loc[5, "cluster_raw"] == "Not significant"
    assert res["local_I"].drop(index=5).notna().all()
    st = cp.stability(x, np.full(16, 0.5), False, nb, res["cluster_raw"].to_numpy(), np.ones(16, bool), 20, 99,
                      np.random.default_rng(2))
    assert np.isnan(st["same"][5])
    none = cp.stability(x, np.full(16, np.nan), False, nb, res["cluster_raw"].to_numpy(), np.ones(16, bool), 20, 99,
                        np.random.default_rng(2))
    assert np.isnan(none["same"]).all()                       # no margins of error: stability not assessed


# ------------------------------------------------------------------ the whole build, offline
FAKE_STATE, FAKE_FIPS = "NH", "33"      # any state works; the shapes and numbers are synthetic


def _fake_value(name: str, rng) -> tuple[float, float]:
    if name.endswith(("total", "_civ")) or name == "pop":
        return 20000.0, (np.nan if name in ("pop", "race_total", "foreign_total") else 300.0)
    if name.startswith("med_"):
        return {"med_age": 41.0, "med_hh_income": 60000.0, "med_home_value": 210000.0,
                "med_gross_rent": 900.0}[name] * rng.uniform(0.7, 1.3), 500.0
    if name == "gini":
        return rng.uniform(0.38, 0.5), 0.02
    if name in ("pct_uninsured", "pct_manuf"):
        return rng.uniform(5, 20), 2.0
    return float(rng.integers(100, 1500)), 120.0


class FakeHttp:
    """Serves Census API rows and a national boundary file for a few synthetic counties."""

    def __init__(self, layout: dict[str, list]):
        self.layout = layout                       # {state fips: [shapely geometries]}
        self.requests = []

    def get_json(self, url, params):
        self.requests.append(params)
        fips = params["in"].split(":")[1]
        codes = params["get"].split(",")
        assert len(codes) <= 50                    # the API limit
        names = {**{f"{c}E": n for n, c in cp.ACS_VARS.items()}, **{f"{c}M": n for n, c in cp.ACS_VARS.items()},
                 "S2701_C03_001E": "pct_uninsured", "S2701_C05_001E": "pct_uninsured",
                 "S2701_C03_001M": "pct_uninsured", "S2701_C05_001M": "pct_uninsured",
                 "DP03_0035PE": "pct_manuf", "DP03_0035PM": "pct_manuf"}
        rows = [codes + ["state", "county"]]
        for i, _ in enumerate(self.layout[fips]):
            rng = np.random.default_rng(i)
            row = []
            for c in codes:
                if c == "NAME":
                    row.append(f"County {i + 1}, Somewhere")
                    continue
                e, m = _fake_value(names[c], rng if c.endswith("E") else np.random.default_rng(i))
                v = e if c.endswith("E") else m
                row.append("-555555555" if np.isnan(v) else repr(float(v)))
            rows.append(row + [fips, f"{i + 1:03d}"])
        return rows

    def get_bytes(self, url):
        shp, shx, dbf = io.BytesIO(), io.BytesIO(), io.BytesIO()
        w = shapefile.Writer(shp=shp, shx=shx, dbf=dbf, shapeType=shapefile.POLYGON)
        w.field("STATEFP", "C", 2)
        w.field("GEOID", "C", 5)
        w.field("NAME", "C", 40)
        for fips, geoms in self.layout.items():
            for i, g in enumerate(geoms):
                w.shape(mapping(g))
                w.record(fips, f"{fips}{i + 1:03d}", f"County {i + 1}")
        w.close()
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w") as z:
            for ext, b in (("shp", shp), ("shx", shx), ("dbf", dbf)):
                z.writestr(f"cb_us_county_500k.{ext}", b.getvalue())
        return buf.getvalue()


def lonlat_grid(n, lon0, lat0, size=0.4):
    return [box(lon0 + c * size, lat0 + r * size, lon0 + (c + 1) * size, lat0 + (r + 1) * size)
            for r in range(n) for c in range(n)]


def test_build_state_offline(tmp_path):
    layout = {FAKE_FIPS: lonlat_grid(4, -72.5, 43.0), "50": lonlat_grid(2, -74.0, 43.0)}   # plus a neighbour state
    http = FakeHttp(layout)
    seen = []
    folder = cp.build_state(FAKE_STATE, tmp_path, http=http, progress=lambda f, m: seen.append(f),
                            n_perm=199, stab_draws=20, stab_perm=99)
    assert folder == tmp_path / FAKE_STATE and seen[-1] == 1.0 and seen == sorted(seen)
    assert len(http.requests) == 3 * 4                       # per window: 2 detail-table calls, subject, profile
    meta = an.read_meta(folder)
    assert meta["state"] == {"abbr": FAKE_STATE, "name": an.STATE_NAMES[FAKE_STATE], "fips": FAKE_FIPS}
    assert meta["analysis"] == "full" and meta["built_by"] == "app" and meta["n_counties"] == {"2012": 16, "2017": 16, "2022": 16}
    ind = an.read_csv("indicators.csv", folder)
    assert len(ind) == 48 and ind["GEOID"].str.startswith(FAKE_FIPS).all()
    assert ind["pct_65_plus_moe"].notna().all()               # controlled population total: margin zero, not missing
    assert ind["pop_moe"].isna().all()
    loc = an.read_csv("local_clusters.csv", folder)
    assert len(loc) == 16 * 3 * len(cp.IND_NAMES)
    nb = an.read_csv("neighbors.csv", folder)
    assert set(nb["GEOID"]) == set(ind["GEOID"]) and len(nb) == 2 * (2 * 4 * 3 + 2 * 3 * 3)   # queen pairs of a 4x4 grid
    ev = an.read_csv("evidence_grades.csv", folder)
    assert set(ev["grade"]) <= set(an.GRADE_ORDER) and len(ev) == len(loc)
    geo = an.read_geojson(folder, 2022, meta)
    assert len(geo["features"]) == 16
    centre, zoom = an.map_view(geo)
    assert -73 < centre["lon"] < -71 and 43 < centre["lat"] < 45


def test_build_state_values_only(tmp_path):
    http = FakeHttp({"10": lonlat_grid(1, -75.6, 38.6) + [box(-75.2, 38.6, -74.8, 39.0), box(-75.6, 39.0, -75.2, 39.4)]})
    folder = cp.build_state("DE", tmp_path, http=http)
    meta = an.read_meta(folder)
    assert meta["analysis"] == "values_only"
    assert sorted(p.name for p in folder.iterdir()) == ["acs_moe_summary.csv", "counties.geojson", "indicators.csv",
                                                        "metadata.json"]
    assert an.available_states(tmp_path) == ["DE"]


def test_census_api_errors_are_explained():
    class Response:
        def __init__(self, status, text):
            self.status_code, self.text = status, text

        def json(self):
            return json.loads(self.text)

    class Http(cp.Http):
        def __init__(self, responses):
            super().__init__(tries=3)
            self.responses = list(responses)

        def _get(self, url, params=None):
            return self.responses.pop(0)

    cp.time.sleep, sleep = (lambda s: None), cp.time.sleep
    try:
        flaky = Http([Response(400, "error: There was an error while running your query."), Response(200, '[["NAME"]]')])
        assert flaky.get_json("u", {}) == [["NAME"]]          # retried after the API's temporary error
        with pytest.raises(cp.BuildError, match="API key"):
            Http([Response(200, "<html>Invalid Key</html>")]).get_json("u", {})
        with pytest.raises(cp.BuildError, match="unknown variable"):
            Http([Response(400, "error: unknown variable 'X'")]).get_json("u", {})
    finally:
        cp.time.sleep = sleep


def test_boundary_urls_follow_tigris():
    assert cp.cb_url(2013) == "https://www2.census.gov/geo/tiger/GENZ2013/cb_2013_us_county_500k.zip"
    assert cp.cb_url(2022) == "https://www2.census.gov/geo/tiger/GENZ2022/shp/cb_2022_us_county_500k.zip"
