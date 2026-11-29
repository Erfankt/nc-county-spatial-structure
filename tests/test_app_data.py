"""Integrity tests for the result files in app/data/<ST>/ and a smoke test of the Streamlit app.

These guard the contract between the R pipeline (which writes the files) and the app (which reads them),
and cross-check the R and Python implementations of Moran's I. Every test runs once per built state.
"""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "app"))
import analysis as an  # noqa: E402

CLUSTERS = set(an.CLUSTER_ORDER)
STATES = an.available_states()


def test_at_least_one_state_is_built():
    assert STATES, "app/data/ has no built state (expected folders such as app/data/NC/ with metadata.json)"


@pytest.fixture(scope="module", params=STATES)
def data(request):
    """Everything one state's folder holds: per-window boundaries and neighbours, plus the tables."""
    state = request.param
    folder = an.state_dir(state)
    meta = an.read_meta(folder)

    def optional(name):
        return an.read_csv(name, folder) if (folder / name).is_file() else None

    d = {
        "state": state, "folder": folder, "meta": meta,
        "years": [int(y) for y in meta["acs_windows"]],
        "indicators": [i["name"] for i in meta["indicators"]],
        "ind": an.read_csv("indicators.csv", folder),
        "local": optional("local_clusters.csv"), "glob": optional("global_moran.csv"),
        "stab": optional("stability_county.csv"), "sens": optional("weights_sensitivity.csv"),
        "evidence": optional("evidence_grades.csv"),
        "bv": optional("bivariate_lisa.csv"), "bv_pairs": optional("bivariate_pairs.csv"),
        "mcomp": optional("model_comparison.csv"), "mcoef": optional("model_coefficients.csv"),
        "mres": optional("model_ols_residuals.csv"),
    }
    d["geo"] = {y: an.read_geojson(folder, y, meta) for y in d["years"]}
    d["ids"] = {y: [f["properties"]["GEOID"] for f in d["geo"][y]["features"]] for y in d["years"]}
    d["full"] = d["local"] is not None            # False for a "values only" state (very few counties)
    d["nb"] = {y: an.read_neighbors(folder, y, meta) for y in d["years"]} if d["full"] else {}
    return d


def test_geometry_is_the_states_counties(data):
    fips = an.STATE_FIPS[data["state"]]
    for year, ids in data["ids"].items():
        assert len(ids) == len(set(ids)) >= 1, year
        assert all(i.startswith(fips) and len(i) == 5 for i in ids), year
    # the map view derived from the boundaries is a sensible one for a U.S. state
    centre, zoom = an.map_view(data["geo"][max(data["years"])])
    assert 17 < centre["lat"] < 72 and -180 <= centre["lon"] < -65
    assert 1 < zoom < 12


def test_metadata_describes_this_state(data):
    meta = data["meta"]
    if "state" in meta:                           # builds made before the multi-state pipeline have no state block
        assert meta["state"] == {"abbr": data["state"], "name": an.STATE_NAMES[data["state"]],
                                 "fips": an.STATE_FIPS[data["state"]]}
        assert meta["analysis"] == ("full" if data["full"] else "values_only")
        assert {int(y): n for y, n in meta["n_counties"].items()} == {y: len(i) for y, i in data["ids"].items()}


def test_every_table_covers_the_same_counties(data):
    for year in data["years"]:
        geo_ids = set(data["ids"][year])
        tables = ["ind"] + (["local", "stab"] if data["full"] else [])
        for key in tables:
            t = data[key]
            assert set(t.loc[t["year"] == year, "GEOID"]) == geo_ids, (key, year)
        if data["full"]:
            nb = data["nb"][year]
            assert set(nb["GEOID"]) == geo_ids and set(nb["neighbor"]) <= geo_ids, year
    if data["mres"] is not None:
        assert set(data["mres"]["GEOID"]) == set(data["ids"][max(data["years"])])


def test_neighbor_list_is_symmetric_and_has_no_self_links(data):
    for year, nb in data["nb"].items():
        pairs = set(zip(nb["GEOID"], nb["neighbor"]))
        assert all((b, a) in pairs for a, b in pairs), year
        assert all(a != b for a, b in pairs), year
        # island counties are linked to their nearest county, so nobody is left without a neighbour
        assert set(nb["GEOID"]) == set(data["ids"][year]), year


def test_indicator_values_are_plausible(data):
    ind = data["ind"]
    assert set(ind["year"]) == set(data["years"])
    rates = [i["name"] for i in data["meta"]["indicators"] if i["is_rate"]]
    for rate in rates:
        v = ind[rate].dropna()
        assert v.between(0, 1).all(), rate
        assert (ind[f"{rate}_moe"].dropna() >= 0).all(), rate
    assert ind["med_hh_income"].dropna().between(10_000, 300_000).all()
    assert ind["med_age"].dropna().between(18, 75).all()
    assert ind[data["indicators"]].notna().mean().min() > 0.5       # an indicator is never mostly missing


def test_cluster_tables_are_internally_consistent(data):
    if not data["full"]:
        pytest.skip("values-only state")
    loc = data["local"]
    assert set(loc["cluster_raw"]) <= CLUSTERS and set(loc["cluster_fdr"]) <= CLUSTERS
    tested = loc["p_value"].notna()
    assert (loc.loc[tested, "p_fdr"] >= loc.loc[tested, "p_value"] - 1e-12).all()   # FDR p never below raw p
    flagged = loc["cluster_fdr"] != "Not significant"
    assert (loc.loc[flagged, "cluster_raw"] != "Not significant").all()   # FDR-significant implies nominally significant
    assert (loc.loc[flagged, "p_fdr"] < 0.05).all()
    unflagged = (loc["cluster_raw"] == "Not significant") & tested
    assert (loc.loc[unflagged, "p_value"] >= 0.05).all()
    # a county without a published estimate is never given a cluster label
    assert (loc.loc[loc["value"].isna(), "cluster_raw"] == "Not significant").all()
    assert len(loc) == sum(len(i) for i in data["ids"].values()) * loc["indicator"].nunique()
    assert set(loc["indicator"]) == set(data["indicators"])


def test_stability_shares_are_probabilities(data):
    if not data["full"]:
        pytest.skip("values-only state")
    s = data["stab"]
    for c in ["share_draws_same_raw_class", "share_draws_raw_significant"]:
        assert s[c].dropna().between(0, 1).all()
    # a county that keeps its nominal cluster type in a draw is also significant in that draw
    clustered = (s["cluster_headline_raw"] != "Not significant") & s["share_draws_same_raw_class"].notna()
    assert (s.loc[clustered, "share_draws_raw_significant"] + 1e-12 >= s.loc[clustered, "share_draws_same_raw_class"]).all()


def test_stability_covers_every_window(data):
    if not data["full"]:
        pytest.skip("values-only state")
    s, loc = data["stab"], data["local"]
    assert set(s["year"]) == set(loc["year"])
    assert len(s) == len(loc)
    # the stability table's headline labels agree with the local-cluster table for the same window
    m = s.merge(loc, on=["GEOID", "indicator", "year"])
    assert len(m) == len(s)
    assert (m["cluster_headline_fdr"] == m["cluster_fdr"].astype(str)).all()


def test_python_moran_matches_r_for_every_indicator_and_window(data):
    """Cross-language check: Moran's I recomputed in pandas from the neighbour list equals the R result."""
    if not data["full"]:
        pytest.skip("values-only state")
    ind, glob = data["ind"], data["glob"]
    checked = 0
    for _, row in glob.dropna(subset=["moran_I"]).iterrows():
        vals = ind[ind["year"] == row["year"]].set_index("GEOID")[row["indicator"]].dropna()
        got = an.morans_i(vals, data["nb"][int(row["year"])])
        assert got == pytest.approx(row["moran_I"], abs=1e-9), (row["indicator"], row["year"])
        checked += 1
    assert checked >= 0.9 * len(glob)


def test_evidence_grades(data):
    ev = data["evidence"]
    if ev is None:
        pytest.skip("this build has no evidence_grades.csv (the app derives the grades itself)")
    assert set(ev["grade"]) <= set(an.GRADE_ORDER)
    assert len(ev) == len(data["local"])
    robust = ev["grade"] == "Robust"
    assert (ev.loc[robust, "cluster_fdr"] != "Not significant").all()
    assert (ev.loc[robust, "share_draws_same_raw_class"] >= 0.9).all()
    assert (ev.loc[robust, "cluster_analytic"] == ev.loc[robust, "cluster_fdr"]).all()
    # the app's own derivation of the grades agrees with the pipeline's
    cv = an.read_csv("cv_tiers.csv", data["folder"])
    mine = an.compute_evidence_grades(cv, data["local"], data["stab"])
    m = ev.merge(mine, on=["year", "indicator", "GEOID"], suffixes=("_r", "_py"))
    assert len(m) == len(ev) and (m["grade_r"] == m["grade_py"]).all()


def test_bivariate_table_lists_only_tested_pairs_and_significant_counties(data):
    bv, pairs = data["bv"], data["bv_pairs"]
    if bv is None:
        pytest.skip("this build has no bivariate_lisa.csv (the app computes pairs on demand)")
    tested = set(zip(pairs["x_var"], pairs["y_var"]))
    assert tested == set(an.bivariate_pairs(data["indicators"]))
    assert set(zip(bv["x_var"], bv["y_var"])) <= tested
    assert (bv["cluster_raw"] != "Not significant").all()                 # the file is sparse by design
    assert set(bv["cluster_raw"]) <= CLUSTERS and set(bv["cluster_fdr"]) <= CLUSTERS
    for year in data["years"]:
        assert set(bv.loc[bv["year"] == year, "GEOID"]) <= set(data["ids"][year])


def test_model_tables(data):
    comp = data["mcomp"]
    if comp is None:
        pytest.skip("no regression models for this state (too few counties)")
    assert {"OLS", "SAR_lag", "SEM_error", "SDM_durbin"} <= set(comp["model"])
    assert comp["AIC"].notna().all()
    assert data["mcoef"]["term"].notna().all()


def test_app_runs_for_every_state_and_selection():
    """Smoke test: the Streamlit script executes for each built state and keeps working when the
    state, indicator, window and map view change."""
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=180).run()
    assert not at.exception, [e.value for e in at.exception]
    assert len(at.tabs) == 1

    def widget(kind, label):
        return next(w for w in getattr(at, kind) if w.label == label)

    # every state is offered; the ones without results are marked and can be calculated in the app
    every = sorted(an.STATE_NAMES, key=an.STATE_NAMES.get)
    assert list(widget("selectbox", "State").options) == [
        an.STATE_NAMES[s] if s in STATES else f"{an.STATE_NAMES[s]} (not calculated)" for s in every]
    missing = [s for s in every if s not in STATES]
    if missing:
        widget("selectbox", "State").set_value(missing[0]).run()
        assert not at.exception, [e.value for e in at.exception]
        assert any(b.label == f"Retrieve and calculate {an.STATE_NAMES[missing[0]]}" for b in at.button)
        assert not at.get("plotly_chart")                     # nothing to map until it is calculated
    for state in STATES:
        widget("selectbox", "State").set_value(state).run()
        assert not at.exception, (state, [e.value for e in at.exception])
        meta = an.read_meta(an.state_dir(state))
        # the title is generic (the state is in the subtitle) and promises clusters only where cluster tests were run
        values_only = meta.get("analysis", "full") == "values_only"
        title = "County indicators" if values_only else "Where do counties cluster?"
        assert any(title in m.value and an.STATE_NAMES[state] in m.value for m in at.markdown), state
        names = [i["name"] for i in meta["indicators"]]
        for indicator in (names[0], names[-1]):
            widget("selectbox", "Indicator").set_value(indicator).run()
            assert not at.exception, (state, indicator, [e.value for e in at.exception])
            for view in widget("radio", "Map shows").options:
                widget("radio", "Map shows").set_value(view).run()
                assert not at.exception, (state, indicator, view, [e.value for e in at.exception])
        for year in meta["acs_windows"]:
            widget("radio", "ACS window").set_value(int(year)).run()
            assert not at.exception, (state, year, [e.value for e in at.exception])


def test_maps_open_on_the_whole_state():
    """Every map figure is fitted to the map area it really has.

    The legend or colour bar sits in a strip below the map. The opening view has to be computed for
    the height that is left, otherwise tall states (Texas, Massachusetts) lose their top and bottom
    edges. A horizontal legend needs about 53 px (measured in the browser), so the figure must
    reserve at least that much itself rather than let Plotly shrink the map to make room.
    """
    import json

    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=180).run()
    state_box = next(w for w in at.selectbox if w.label == "State")
    for state in STATES:
        state_box.set_value(state).run()
        assert not at.exception, (state, [e.value for e in at.exception])
        state_box = next(w for w in at.selectbox if w.label == "State")
        folder = an.state_dir(state)
        meta = an.read_meta(folder)
        geo = an.read_geojson(folder, max(int(y) for y in meta["acs_windows"]), meta)
        charts = at.get("plotly_chart")
        assert charts, state
        for chart in charts:
            layout = json.loads(chart.proto.spec)["layout"]
            foot = layout["margin"]["b"]
            assert foot >= 53, (state, foot)
            centre, zoom = an.map_view(geo, height_px=layout["height"] - foot - layout["margin"]["t"])
            assert layout["map"]["zoom"] == pytest.approx(zoom), state
            assert layout["map"]["center"] == pytest.approx(centre), state


def test_a_failed_calculation_is_explained(monkeypatch):
    """If the Census services fail, the visitor sees why, and the app keeps working."""
    import compute
    from streamlit.testing.v1 import AppTest

    every = sorted(an.STATE_NAMES, key=an.STATE_NAMES.get)
    missing = [s for s in every if s not in STATES]
    if not missing:
        pytest.skip("every state has results")

    def fail(*args, **kwargs):
        raise compute.BuildError("Could not reach api.census.gov (simulated).")

    monkeypatch.setattr(compute, "build_state", fail)
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    next(w for w in at.selectbox if w.label == "State").set_value(missing[0]).run()
    next(b for b in at.button if b.label.startswith("Retrieve and calculate")).click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("could not be calculated" in e.value and "simulated" in e.value for e in at.error)
