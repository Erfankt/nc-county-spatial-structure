"""Unit tests for app/analysis.py (pure pandas, no Streamlit)."""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "app"))
import analysis as an  # noqa: E402


def line_graph():
    """Four units in a line: A - B - C - D."""
    return pd.DataFrame({
        "GEOID": ["A", "B", "B", "C", "C", "D"],
        "neighbor": ["B", "A", "C", "B", "D", "C"],
    })


def square(lon0, lat0, lon1, lat1, geoid="00001"):
    ring = [[lon0, lat0], [lon1, lat0], [lon1, lat1], [lon0, lat1], [lon0, lat0]]
    return {"type": "Feature", "properties": {"GEOID": geoid, "NAME": geoid},
            "geometry": {"type": "Polygon", "coordinates": [ring]}}


# ------------------------------------------------------------------ spatial statistics
def test_neighbor_lag_is_mean_of_neighbours():
    v = pd.Series({"A": 1.0, "B": 2.0, "C": 4.0, "D": 8.0})
    lag = an.neighbor_lag(v, line_graph())
    assert lag["A"] == 2.0                 # only neighbour B
    assert lag["B"] == pytest.approx(2.5)  # mean of A and C
    assert lag["C"] == pytest.approx(5.0)  # mean of B and D
    assert lag["D"] == 4.0


def test_morans_i_matches_hand_calculation():
    v = pd.Series({"A": 1.0, "B": 2.0, "C": 4.0, "D": 8.0})
    z = v - v.mean()
    lag = an.neighbor_lag(z, line_graph())
    expected = (z * lag).sum() / (z ** 2).sum()
    assert an.morans_i(v, line_graph()) == pytest.approx(expected)
    assert an.morans_i(v, line_graph()) > 0   # a monotone gradient is positively autocorrelated


def test_morans_i_negative_for_alternating_values():
    v = pd.Series({"A": 1.0, "B": -1.0, "C": 1.0, "D": -1.0})
    assert an.morans_i(v, line_graph()) < 0


def test_moran_scatter_standardises():
    v = pd.Series({"A": 1.0, "B": 2.0, "C": 4.0, "D": 8.0})
    sc = an.moran_scatter(v, line_graph())
    assert sc["z"].mean() == pytest.approx(0, abs=1e-12)
    assert sc["z"].std(ddof=1) == pytest.approx(1)


# ------------------------------------------------------------------ result logic
def test_robust_clusters_requires_all_three_checks():
    stab = pd.DataFrame({
        "indicator": ["x"] * 4,
        "NAME": ["a", "b", "c", "d"],
        "cluster_headline_fdr": ["High-High", "High-High", "Low-Low", "Not significant"],
        "cluster_analytic": ["High-High", "Not significant", "Low-Low", "Not significant"],
        "share_draws_same_raw_class": [0.99, 1.0, 0.5, 1.0],
    })
    out = an.robust_clusters(stab).set_index("NAME")
    assert list(out.index) == ["a", "b", "c"]                 # unflagged county d is excluded
    assert out.loc["a", "robust"]                              # passes all three
    assert not out.loc["b", "robust"]                          # fails the analytic test
    assert not out.loc["c", "robust"]                          # fails stability


def test_fmt_value():
    assert an.fmt_value(0.1234, True) == "12.3%"
    assert an.fmt_value(55000, False, "med_hh_income") == "$55,000"
    assert an.fmt_value(41.26, False, "med_age") == "41.3"
    assert an.fmt_value(float("nan"), True) == "n/a"


def test_cv_tiers_follow_the_census_thresholds():
    ind = pd.DataFrame({
        "year": 2022, "GEOID": ["1", "2", "3", "4", "5"], "NAME": list("abcde"),
        "x": [100.0, 100.0, 100.0, 0.0, np.nan],
        "x_moe": [10.0, 30.0, 80.0, 5.0, 5.0],        # CV = moe / 1.645 / x  ->  6%, 18%, 49%, inf, nan
    })
    tiers = an.compute_cv_tiers(ind).set_index("GEOID")["cv_tier"]
    assert list(tiers) == ["Reliable", "Use with caution", "Unreliable", "Undetermined", "Undetermined"]
    assert [an.cv_tier(100, m) for m in (10, 30, 80)] == ["Reliable", "Use with caution", "Unreliable"]


def test_evidence_grades_cover_every_case():
    keys = {"year": 2022, "indicator": "x"}
    ids = ["1", "2", "3", "4", "5", "6"]
    local = pd.DataFrame({**keys, "GEOID": ids, "NAME": ids,
                          "value": [1.0, 1.0, 1.0, 1.0, 1.0, np.nan],
                          "cluster_raw": ["High-High", "High-High", "Low-Low", "Not significant", "High-High", "Not significant"],
                          "cluster_fdr": ["High-High", "High-High", "Not significant", "Not significant", "High-High", "Not significant"]})
    cv = pd.DataFrame({**keys, "GEOID": ids,
                       "cv_tier": ["Reliable", "Reliable", "Reliable", "Reliable", "Unreliable", "Undetermined"]})
    stab = pd.DataFrame({**keys, "GEOID": ids,
                         "cluster_analytic": ["High-High", "Not significant", "Low-Low", "Not significant", "High-High", "Not significant"],
                         "share_draws_same_raw_class": [0.95, 0.99, 1.0, 1.0, 1.0, np.nan]})
    grade = an.compute_evidence_grades(cv, local, stab).set_index("GEOID")["grade"]
    assert grade["1"] == "Robust"                  # FDR + same analytic label + stable
    assert grade["2"] == "FDR-significant"         # analytic test disagrees
    assert grade["3"] == "Nominal only"            # significant only before FDR correction
    assert grade["4"] == "No cluster"
    assert grade["5"] == "Unreliable estimate"     # CV above 40% overrides everything
    assert grade["6"] == "Unreliable estimate"     # no estimate published at all


# ------------------------------------------------------------------ bivariate LISA
def test_bivariate_pairs_follow_the_indicator_order():
    assert an.bivariate_pairs(["a", "b", "c"]) == [("a", "b"), ("a", "c"), ("b", "c")]


def test_bivariate_lisa_statistic_matches_hand_calculation():
    x = pd.Series({"A": 1.0, "B": 2.0, "C": 4.0, "D": 8.0})
    y = pd.Series({"A": 3.0, "B": 1.0, "C": 5.0, "D": 2.0})
    res = an.bivariate_lisa_pair(x, y, line_graph(), n_perm=99).set_index("GEOID")
    zx = (x - x.mean()) / x.std(ddof=1)
    zy = (y - y.mean()) / y.std(ddof=1)
    expected = zx * an.neighbor_lag(zy, line_graph())          # own x times neighbours' mean y
    assert res["local_I"].to_numpy() == pytest.approx(expected.to_numpy())
    assert set(res["quadrant"]) <= {"High-High", "Low-Low", "High-Low", "Low-High"}
    assert (res["p_fdr"] >= res["p_value"] - 1e-12).all()


def test_bivariate_lisa_is_reproducible_and_skips_missing_values():
    rng = np.random.default_rng(1)
    ids = [f"{i:03d}" for i in range(30)]
    nb = pd.DataFrame([(ids[i], ids[j]) for i in range(30) for j in (i - 1, i + 1) if 0 <= j < 30],
                      columns=["GEOID", "neighbor"])
    x = pd.Series(rng.normal(size=30), index=ids)
    y = pd.Series(rng.normal(size=30), index=ids)
    a, b = an.bivariate_lisa_pair(x, y, nb), an.bivariate_lisa_pair(x, y, nb)
    pd.testing.assert_frame_equal(a, b)                         # fixed seed: same answer every time
    x.iloc[4] = np.nan
    res = an.bivariate_lisa_pair(x, y, nb)
    assert list(res["GEOID"]) == ids                            # still one row per county
    assert np.isnan(res["local_I"].iloc[4]) and res["cluster_fdr"].iloc[4] == "Not significant"
    assert res["local_I"].drop(index=4).notna().all()


# ------------------------------------------------------------------ states and files
def test_state_tables_agree_with_the_r_pipeline():
    """STATE_NAMES / STATE_FIPS here and STATE_TABLE in pipeline/R/00_config.R list the same 51 states."""
    text = (ROOT / "pipeline" / "R" / "00_config.R").read_text(encoding="utf-8")
    table = text[text.index("STATE_TABLE <- tibble::tribble("):text.index("DEFAULT_STATE")]
    rows = re.findall(r'"([A-Z]{2})",\s*"(\d{2})",\s*"([^"]+)"', table)
    assert len(rows) == 51
    assert {a: n for a, _, n in rows} == an.STATE_NAMES
    assert {a: f for a, f, _ in rows} == an.STATE_FIPS


def test_window_label_and_county_term():
    assert an.window_label(2022) == "2018-2022"
    assert an.window_label(2012) == "2008-2012"
    assert an.county_term("NC") == "counties" and an.county_term("NC", plural=False) == "county"
    assert an.county_term("LA") == "parishes" and an.county_term("AK") == "boroughs"


def test_county_label_drops_the_state_and_keeps_the_kind_of_county():
    assert an.county_label("Wake County, North Carolina") == "Wake County"
    # the bare name is not unique in Virginia: the label has to tell these two apart
    assert an.county_label("Fairfax city, Virginia") != an.county_label("Fairfax County, Virginia")
    assert an.county_label("District of Columbia, District of Columbia") == "District of Columbia"
    assert an.county_label("Wake") == "Wake"


def test_available_states_lists_only_finished_builds(tmp_path):
    for abbr, finished in [("TX", True), ("AL", True), ("NC", False)]:
        (tmp_path / abbr).mkdir()
        if finished:
            (tmp_path / abbr / "metadata.json").write_text("{}")
    (tmp_path / ".TX_building").mkdir()                          # a build in progress
    (tmp_path / "notes").mkdir()
    assert an.available_states(tmp_path) == ["AL", "TX"]         # ordered by state name
    assert an.available_states(tmp_path / "missing") == []


def test_read_csv_keeps_leading_zeros(tmp_path):
    (tmp_path / "t.csv").write_text("GEOID,neighbor,linked_to,value\n01001,01003,06037,1.5\n")
    df = an.read_csv("t.csv", tmp_path)
    assert df.loc[0, ["GEOID", "neighbor", "linked_to"]].tolist() == ["01001", "01003", "06037"]


def test_window_files_fall_back_to_the_single_file(tmp_path):
    for name in ("counties.geojson", "counties_2012.geojson"):
        (tmp_path / name).write_text(json.dumps({"type": "FeatureCollection", "features": [square(0, 0, 1, 1, name)]}))
    meta = {"boundaries": {"files": {"2012": "counties_2012.geojson", "2022": "counties.geojson"}}}
    geoid = lambda **kw: an.read_geojson(tmp_path, **kw)["features"][0]["properties"]["GEOID"]  # noqa: E731
    assert geoid(year=2012, meta=meta) == "counties_2012.geojson"
    assert geoid(year=2022, meta=meta) == "counties.geojson"
    assert geoid(year=2012, meta={}) == "counties.geojson"       # builds made before per-window files existed
    assert geoid() == "counties.geojson"
    assert geoid(year=2012, meta={"boundaries": {"files": []}}) == "counties.geojson"


# ------------------------------------------------------------------ map view
def test_map_view_centres_and_fits_the_state():
    geo = {"type": "FeatureCollection", "features": [square(-84.3, 33.8, -75.5, 36.6)]}   # roughly North Carolina
    centre, zoom = an.map_view(geo, width_px=820, height_px=440)
    assert centre["lon"] == pytest.approx(-79.9) and 35.0 < centre["lat"] < 35.4
    # at the returned zoom the box fits inside the frame in both directions, and nearly fills one of them
    px_per_deg = 512 * 2 ** zoom / 360
    width = 8.8 * px_per_deg
    merc = lambda d: np.degrees(np.log(np.tan(np.pi / 4 + np.radians(d) / 2)))  # noqa: E731
    height = (merc(36.6) - merc(33.8)) * px_per_deg
    assert width <= 820 and height <= 440
    assert max(width / 820, height / 440) == pytest.approx(0.92, abs=0.01)
    # a larger state needs a smaller zoom
    texas = {"type": "FeatureCollection", "features": [square(-106.6, 25.8, -93.5, 36.5)]}
    assert an.map_view(texas)[1] < zoom


def test_map_view_handles_the_antimeridian():
    """Alaska's western Aleutians have positive longitudes; the view must not centre on Greenwich."""
    geo = {"type": "FeatureCollection", "features": [
        square(-170.0, 55.0, -130.0, 71.0, "02001"),
        {"type": "Feature", "properties": {"GEOID": "02016", "NAME": "Aleutians West"},
         "geometry": {"type": "MultiPolygon", "coordinates": [
             [[[172.5, 52.0], [179.9, 52.0], [179.9, 53.0], [172.5, 53.0], [172.5, 52.0]]],
             [[[-179.9, 51.0], [-166.0, 51.0], [-166.0, 54.0], [-179.9, 54.0], [-179.9, 51.0]]]]}},
    ]}
    centre, zoom = an.map_view(geo)
    assert -165 < centre["lon"] < -150 and 55 < centre["lat"] < 68
    assert 1 < zoom < 5


def test_map_view_ignores_distant_specks_but_keeps_distant_islands():
    """Honolulu County's far-flung islets must not set the frame; Alaska's western Aleutians must."""
    def view(*features):
        return an.map_view({"type": "FeatureCollection", "features": list(features)})

    main = square(-160.2, 18.9, -154.8, 22.2, "15001")
    alone = view(main)
    # an islet 2,000 km to the north-west: under two pixels in a view that reached it, so the
    # view is fitted to the main islands
    centre, zoom = view(main, square(-178.35, 28.38, -178.30, 28.42, "15003"))
    assert zoom == pytest.approx(alone[1]) and centre == pytest.approx(alone[0])
    # an islet just off the coast is part of the picture
    centre, zoom = view(main, square(-160.65, 21.6, -160.55, 21.7, "15003"))
    assert centre["lon"] < alone[0]["lon"] and zoom <= alone[1]
    # a far-away island large enough to be seen stays in the frame
    centre, zoom = view(main, square(-178.0, 26.0, -176.0, 28.0, "15003"))
    assert zoom < alone[1] - 1 and centre["lon"] < -164
    # Attu, at the end of the Aleutians, is a sliver of Alaska's area but several pixels wide
    alaska = square(-170.0, 55.0, -130.0, 71.0, "02001")
    centre, zoom = view(alaska, square(172.5, 52.7, 173.4, 53.0, "02016"))
    assert centre["lon"] < view(alaska)[0]["lon"] - 5 and zoom < view(alaska)[1]
