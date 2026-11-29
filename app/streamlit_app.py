"""County Spatial Structure explorer.

Reads the result files written by the R pipeline (app/data/<ST>/, one folder per state) and lets you
explore where a state's counties cluster, how that changed between ACS windows, and how much of it
survives multiple-testing correction and ACS sampling error.
Run locally:  streamlit run app/streamlit_app.py
"""
from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import plotly.io as pio
import streamlit as st

import analysis as an

st.set_page_config(page_title="County Spatial Structure", page_icon="\U0001f9ed", layout="wide")


# -------------------------------------------------------------- theme ("Field Atlas")
# A distinct editorial-cartography look: parchment background, deep pine headings,
# a clay/terracotta accent, serif display type over a plain sans body. Purely
# cosmetic -- no functional change to any widget, chart, or data flow below.
_THEME_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,400;8..60,600;8..60,700&family=Inter:wght@400;500;600;700&display=swap');

:root {
  --fa-ink: #2b2420;
  --fa-paper: #faf6f0;
  --fa-paper-deep: #f0e8d9;
  --fa-pine: #16423c;
  --fa-pine-light: #2f6659;
  --fa-clay: #c2410c;
  --fa-clay-light: #e08a52;
  --fa-rule: #d8cdb8;
  --fa-sidebar-text: #f3ede0;
}

html, body, .stApp { background-color: var(--fa-paper) !important; }
.stApp, .stApp p, .stApp li, .stApp span, .stApp div { font-family: 'Inter', -apple-system, BlinkMacSystemFont, sans-serif; }

/* Material icon glyphs (expander chevrons, select/multiselect arrows, etc.) must keep
   their own icon font -- the broad font-family rule above otherwise turns the glyph
   ligature into literal text like "arrow_down" stacked on top of the label. */
[data-testid="stIconMaterial"],
[class*="material-symbols"],
[class*="MaterialSymbols"] {
  font-family: 'Material Symbols Rounded', 'Material Symbols Outlined', 'Material Icons' !important;
  font-weight: normal !important;
}

h1, h2, h3 { font-family: 'Source Serif 4', Georgia, serif !important; color: var(--fa-pine) !important; letter-spacing: -0.01em; }
[data-testid="stMarkdownContainer"] h3 { border-left: 4px solid var(--fa-clay); padding-left: 0.6rem; margin-top: 0.3rem; }

.fa-kicker, .fa-sidebar-kicker {
  font-family: 'Inter', sans-serif; font-size: 0.72rem; font-weight: 600;
  letter-spacing: 0.14em; text-transform: uppercase; color: var(--fa-clay); margin-bottom: 0.15rem;
}
.fa-sidebar-kicker { color: var(--fa-clay-light); font-size: 0.68rem; }
.fa-hero h1 { margin: 0 0 0.3rem 0 !important; font-size: 2.05rem !important; line-height: 1.18; }
.fa-hero p { color: #6b5f4f; font-size: 0.82rem; max-width: 100%; white-space: nowrap; margin: 0 0 0.6rem 0; }
.fa-hero-rule { height: 3px; width: 64px; background: var(--fa-clay); margin: 0.35rem 0 1.2rem 0; border-radius: 2px; }
.fa-map-title { font-family: 'Source Serif 4', Georgia, serif; color: var(--fa-pine); font-weight: 600; font-size: 1.05rem; margin: 0 0 0.5rem 0; }
.fa-controls-kicker { font-family: 'Inter', sans-serif; font-size: 0.7rem; font-weight: 600; letter-spacing: 0.12em; text-transform: uppercase; color: var(--fa-clay); margin: 0 0 0.3rem 0; }

/* ---- Sidebar: dark pine panel, cream text for labels/headings, light cards for inputs ---- */
[data-testid="stSidebar"] { background-color: var(--fa-pine) !important; }
[data-testid="stSidebar"] h1, [data-testid="stSidebar"] h2, [data-testid="stSidebar"] h3 { color: var(--fa-sidebar-text) !important; }
[data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p { color: var(--fa-sidebar-text) !important; }
[data-testid="stSidebar"] [data-testid="stWidgetLabel"] p,
[data-testid="stSidebar"] [data-testid="stWidgetLabel"] label { color: var(--fa-sidebar-text) !important; }
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] { color: #cddbd3 !important; }
[data-testid="stSidebar"] [data-testid="stRadio"] label,
[data-testid="stSidebar"] [data-testid="stCheckbox"] label { color: var(--fa-sidebar-text) !important; }
[data-testid="stSidebar"] hr { border-color: rgba(243,237,224,0.25) !important; }

/* ---- Tabs ---- */
[data-baseweb="tab-list"] { gap: 1.6rem; border-bottom: 1px solid var(--fa-rule); }
[data-baseweb="tab"] { font-family: 'Source Serif 4', Georgia, serif; font-size: 1.02rem; }
[data-baseweb="tab"][aria-selected="true"] { color: var(--fa-clay) !important; font-weight: 600; }

/* ---- Buttons ---- */
.stButton > button, .stDownloadButton > button {
  background-color: var(--fa-clay); color: #fff8f0; border: 1px solid var(--fa-clay);
  border-radius: 6px; font-weight: 600;
}
.stButton > button:hover, .stDownloadButton > button:hover {
  background-color: var(--fa-clay-light); border-color: var(--fa-clay-light); color: #fff;
}
.stButton > button:disabled, .stDownloadButton > button:disabled {
  background-color: #c9bfa8; border-color: #c9bfa8; color: #fff; opacity: 0.75;
}

/* ---- Expander: a light card regardless of what it sits on ---- */
[data-testid="stExpander"] { border: 1px solid var(--fa-rule) !important; border-radius: 10px !important; overflow: hidden; }

/* ---- Dataframes / tables ---- */
[data-testid="stDataFrame"] { border: 1px solid var(--fa-rule); border-radius: 8px; overflow: hidden; }

/* ---- Captions (main area) ---- */
[data-testid="stCaptionContainer"] { color: #6b5f4f !important; }

/* ---- Code block (pipeline log) ---- */
.stCodeBlock, pre { border-radius: 8px !important; }
</style>
"""
st.markdown(_THEME_CSS, unsafe_allow_html=True)

# Matching Plotly template: same palette/typography, applied to every chart in the app.
# Explicit color maps elsewhere (cluster/grade/CV-tier colors, the coefficient palette)
# are untouched -- this only sets fonts, backgrounds, gridlines, and the default
# categorical color cycle for charts that don't specify their own colors.
_FA_COLORWAY = [
    "#16423c", "#c2410c", "#5b4b8a", "#b08900", "#2f6659", "#8c3b3b",
    "#3d6e8c", "#7a7a52", "#9a4f96", "#4f7942", "#a65b3a", "#4a5759",
]
pio.templates["fieldatlas"] = go.layout.Template(
    layout=go.Layout(
        font=dict(family="Inter, -apple-system, sans-serif", color="#2b2420", size=13),
        title=dict(font=dict(family="Source Serif 4, Georgia, serif", color="#16423c", size=16)),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        colorway=_FA_COLORWAY,
        xaxis=dict(gridcolor="#e7ddc9", linecolor="#d8cdb8", zerolinecolor="#d8cdb8"),
        yaxis=dict(gridcolor="#e7ddc9", linecolor="#d8cdb8", zerolinecolor="#d8cdb8"),
        legend=dict(bgcolor="rgba(0,0,0,0)"),
        hoverlabel=dict(bgcolor="#faf6f0", bordercolor="#c2410c",
                        font=dict(color="#2b2420", family="Inter, sans-serif")),
    )
)
pio.templates.default = "fieldatlas"


# ------------------------------------------------------------------ data
# One folder of result files per state (app/data/<ST>/). `stamp` is the modification time of the
# state's metadata.json, which the pipeline writes last: a rebuilt state is reloaded automatically.
# The caches hold a limited number of states and windows, so memory stays bounded on a small
# host even when every state has been built and visitors browse many of them.
def _stamp(state: str) -> float:
    return (an.state_dir(state) / "metadata.json").stat().st_mtime


@st.cache_data(show_spinner=False, max_entries=12)
def load_state(state: str, stamp: float) -> dict:
    """The tables that do not depend on the ACS window."""
    folder = an.state_dir(state)

    def optional(name: str):
        return an.read_csv(name, folder) if (folder / name).is_file() else None

    d = {
        "meta": an.read_meta(folder),
        "ind": an.read_csv("indicators.csv", folder),
        "local": optional("local_clusters.csv"),
        "stab": optional("stability_county.csv"),
        "evidence": optional("evidence_grades.csv"),
        "bv": optional("bivariate_lisa.csv"),
        "bv_pairs": optional("bivariate_pairs.csv"),
    }
    # States with very few counties are exported with values only (no neighbour-based statistics).
    d["full"] = d["local"] is not None and d["meta"].get("analysis", "full") != "values_only"
    # Evidence grades: use the pipeline's table when it is there, otherwise derive it here.
    if d["full"] and d["evidence"] is None and d["stab"] is not None:
        cv = optional("cv_tiers.csv")
        if cv is None:
            cv = an.compute_cv_tiers(d["ind"])
        d["evidence"] = an.compute_evidence_grades(cv, d["local"], d["stab"])
    return d


# Map frame. Every map figure is MAP_HEIGHT px tall, with MAP_FOOT px below the map kept for the
# legend or colour bar; the opening view (centre and zoom) is fitted to the map area that is left.
MAP_HEIGHT, MAP_FOOT = 440, 58


@st.cache_data(show_spinner=False, max_entries=24)
def load_window(state: str, year: int, stamp: float) -> dict:
    """County boundaries, map view and neighbour list for one ACS window.

    Nearly every state uses the same boundaries for all windows; the few whose counties changed
    (Connecticut, Alaska, Virginia, South Dakota) have a separate file for the affected window.
    """
    folder = an.state_dir(state)
    meta = an.read_meta(folder)
    geo = an.read_geojson(folder, year, meta)
    centre, zoom = an.map_view(geo, height_px=MAP_HEIGHT - MAP_FOOT)
    try:
        nb = an.read_neighbors(folder, year, meta)
    except FileNotFoundError:
        nb = None
    files = (meta.get("boundaries") or {}).get("files") or {}
    return {
        "geo": geo, "centre": centre, "zoom": zoom, "nb": nb,
        "names": {f["properties"]["GEOID"]: f["properties"]["NAME"] for f in geo["features"]},
        "own_boundaries": isinstance(files, dict) and files.get(str(year), "counties.geojson") != "counties.geojson",
    }


@st.cache_data(show_spinner=False, max_entries=64)
def bivariate_on_the_fly(state: str, year: int, x_var: str, y_var: str, stamp: float) -> pd.DataFrame:
    """Bivariate LISA for one pair, for states whose build has no pipeline table for it."""
    ind_y = load_state(state, stamp)["ind"]
    ind_y = ind_y[ind_y["year"] == year].set_index("GEOID")
    return an.bivariate_lisa_pair(ind_y[x_var], ind_y[y_var], load_window(state, year, stamp)["nb"])


def window(y: int) -> str:
    return f"{an.window_label(y)} (ACS {y})"


STATES = an.available_states()
if not STATES:
    st.error("No state has been built yet. From the repository root, run "
             "`Rscript pipeline/run_all.R NC` (any two-letter state abbreviation) to create app/data/NC/.")
    st.stop()


# ------------------------------------------------- refresh data (local only)
def _find_rscript() -> str | None:
    """Locate Rscript: PATH first, then common Windows install folders."""
    exe = shutil.which("Rscript")
    if exe:
        return exe
    candidates = sorted(glob.glob(r"C:\Program Files\R\R-*\bin\Rscript.exe")) + \
        sorted(glob.glob(r"C:\Program Files (x86)\R\R-*\bin\Rscript.exe"))
    return candidates[-1] if candidates else None


# ------------------------------------------------------------- page
# The title names the selected state, so it is filled in once the state control below has been read.
hero = st.container()
(tab_map,) = st.tabs(["Map explorer"])

# A state built from inside the app (see "Refresh Census data") is shown as soon as it is ready.
if "pending_state" in st.session_state:
    st.session_state["state"] = st.session_state.pop("pending_state")
if st.session_state.get("state") not in STATES:
    st.session_state["state"] = "NC" if "NC" in STATES else STATES[0]

# ------------------------------------------------------------ map explorer
with tab_map:
    st.markdown('<div class="fa-controls-kicker">Map controls</div>', unsafe_allow_html=True)
    c0, c1, c2, c3 = st.columns([1.5, 2.2, 2, 3])
    with c0:
        state = st.selectbox("State", STATES, format_func=an.STATE_NAMES.get, key="state")
    stamp = _stamp(state)
    D = load_state(state, stamp)
    META = D["meta"]
    P = META["parameters"]
    state_name = an.STATE_NAMES[state]
    unit = an.county_term(state)
    ind_df = pd.DataFrame(META["indicators"])
    LABEL = dict(zip(ind_df["name"], ind_df["label"]))
    IS_RATE = dict(zip(ind_df["name"], ind_df["is_rate"]))
    WINDOWS = [int(y) for y in META["acs_windows"]]

    with c1:
        indicator = st.selectbox("Indicator", list(LABEL), format_func=LABEL.get)
    with c2:
        year = st.radio("ACS window", WINDOWS, index=len(WINDOWS) - 1, format_func=window, horizontal=True)
    W = load_window(state, year, stamp)
    n_counties = len(W["names"])

    if D["full"]:
        view_opts = (["Evidence grade"] if D["evidence"] is not None else []) + \
            ["Values", "Clusters (FDR-adjusted)", "Clusters (unadjusted)"]
        view_help = (
            "**Evidence grade** \u2014 one trust label per county, combining FDR significance, "
            "agreement between the permutation and analytic tests, and resampling stability "
            "(*Robust* down to *Unreliable estimate*).\n\n"
            "**Values** \u2014 the raw indicator value itself, shaded continuously. No cluster "
            "testing involved.\n\n"
            "**Clusters (FDR-adjusted)** \u2014 hotspot/coldspot/outlier labels after correcting "
            f"for testing all {n_counties} {unit} at once. The recommended cluster view.\n\n"
            "**Clusters (unadjusted)** \u2014 the same cluster test at a flat 5% cutoff, with no "
            "correction \u2014 includes false alarms that FDR adjustment would remove."
        )
    else:
        view_opts = ["Values"]
        view_help = "**Values** \u2014 the raw indicator value itself, shaded continuously."
    with c3:
        view = st.radio("Map shows", view_opts, horizontal=True, help=view_help)

    # A state with too few counties for cluster tests gets a title that does not promise any.
    if D["full"]:
        hero_title = f"Where do {state_name} {unit} cluster?"
        hero_sub = "Spatial autocorrelation of county socioeconomic indicators, with multiple-testing correction."
    else:
        hero_title = f"{state_name}: county indicators"
        hero_sub = "County socioeconomic indicators from the American Community Survey, with margins of error."
    hero.markdown(
        f"""
        <div class="fa-hero">
          <h1>{hero_title}</h1>
          <p>{hero_sub}</p>
          <div class="fa-hero-rule"></div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    if D["full"]:
        st.caption(
            f"Built {META['built_at']}. {P['n_permutations']:,} permutations, seed {P['seed']}. "
            "Data: U.S. Census Bureau, American Community Survey."
        )
    else:
        st.caption(f"Built {META['built_at']}. Data: U.S. Census Bureau, American Community Survey.")

    # Things worth knowing about this particular state or window; most states show none of them.
    if not D["full"]:
        st.info(
            f"{state_name} has {n_counties} {unit if n_counties != 1 else an.county_term(state, plural=False)}"
            f" \u2014 too few for neighbour-based statistics (at least {P.get('min_counties_spatial', 10)} are needed),"
            " so the map shows the values only."
        )
    notes = []
    if D["full"] and n_counties < 30:
        notes.append(
            f"{state_name} has only {n_counties} {unit}, so the cluster tests have little statistical power "
            f"here: few or none can stay significant after FDR correction."
        )
    islands = [r for r in (META.get("island_links") or []) if int(r.get("year", year)) == year]
    if islands:
        links = "; ".join(f"{r['NAME']} \u2192 {r['linked_to_NAME']}" for r in islands)
        notes.append(f"Islands with no land neighbour are linked to the nearest county for the neighbour statistics: {links}.")
    if W["own_boundaries"]:
        notes.append(f"The {an.window_label(year)} estimates are mapped on the county boundaries of that period, "
                     "which differ from the current ones.")
    if META.get("quick_build"):
        notes.append("Preview build: computed with fewer permutations and draws than the full analysis.")
    if notes:
        st.caption(" ".join(notes))

    # The pipeline runner (and the Census API key field it needs) only ever renders
    # when an R installation is actually found on this machine -- i.e. the author's
    # own computer. A Streamlit Community Cloud deployment has no R runtime, so
    # _find_rscript() always returns None there, and visitors see a plain note
    # instead: no button, no API key field, nothing to run.
    _auto_rscript = _find_rscript()
    if _auto_rscript:
        with st.expander("Refresh Census data (author only \u2014 runs locally)"):
            st.caption(
                "Re-pulls every ACS variable for one state from the Census API and rebuilds its files in "
                "app/data/<ST>/. This only works because R is installed on this machine; it never "
                "appears for visitors to the deployed site."
            )
            _repo_root = an.DATA_ROOT.parent.parent  # app/data -> app -> repo root
            _all_states = list(an.STATE_NAMES)
            build_state = st.selectbox(
                "State to build", _all_states, index=_all_states.index(state),
                format_func=lambda a: an.STATE_NAMES[a] + ("" if a in STATES else " (not built yet)"),
            )
            quick = st.checkbox(
                "Quick preview build (far fewer permutations and draws; minutes instead of half an hour, "
                "and labelled as a preview in the app)"
            )
            api_key = st.text_input(
                "Census API key", type="password",
                value=os.environ.get("CENSUS_API_KEY", ""),
                help="Free key: https://api.census.gov/data/key_signup.html. "
                     "Used only for this run, never written to disk or logged.",
                key="census_api_key_input",
            )
            confirm = st.checkbox(
                "I understand this calls the Census API and, at the full settings, takes roughly half an "
                "hour per 100 counties on one core (less with several)"
            )
            if st.button("Run pipeline now", disabled=not (api_key and confirm)):
                env = os.environ.copy()
                env["CENSUS_API_KEY"] = api_key
                cmd = [_auto_rscript, "pipeline/run_all.R", build_state] + (["--quick"] if quick else [])
                log_lines: list[str] = []
                log_box = st.empty()
                log_box.code(f"Starting pipeline/run_all.R {build_state} ...")
                try:
                    proc = subprocess.Popen(
                        cmd, cwd=str(_repo_root), env=env,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        text=True, bufsize=1,
                    )
                    for line in proc.stdout:
                        log_lines.append(line.rstrip("\n"))
                        log_box.code("\n".join(log_lines[-200:]) or "(no output yet)")
                    proc.wait()
                except FileNotFoundError:
                    st.error(f"Couldn't run '{_auto_rscript}'.")
                else:
                    if proc.returncode == 0:
                        st.success(f"Pipeline finished for {an.STATE_NAMES[build_state]}. Reloading data\u2026")
                        st.cache_data.clear()
                        st.session_state["pending_state"] = build_state
                        st.rerun()
                    else:
                        st.error(f"Pipeline exited with code {proc.returncode}. See the log above.")
    else:
        st.caption(f"Data last refreshed {META['built_at']}.")
    st.divider()

    # One row per county of this window's boundaries: value, margin of error and, where the state
    # has them, the cluster results.
    ind_y = D["ind"][D["ind"]["year"] == year].set_index("GEOID")
    sub = pd.DataFrame({"GEOID": list(W["names"]), "NAME": list(W["names"].values())})
    if "NAME" in ind_y.columns:
        # Label counties with their ACS name ("Fairfax city", "Fairfax County"): the bare name on
        # the boundary file is not unique in every state.
        sub["NAME"] = sub["GEOID"].map(ind_y["NAME"].map(an.county_label)).fillna(sub["NAME"])
    sub["value"] = sub["GEOID"].map(ind_y[indicator])
    sub["moe"] = sub["GEOID"].map(ind_y[f"{indicator}_moe"])
    sub["Estimate"] = [an.fmt_value(v, IS_RATE[indicator], indicator) for v in sub["value"]]
    sub["Margin of error (90%)"] = [an.fmt_value(v, IS_RATE[indicator], indicator) for v in sub["moe"]]
    hover = {"GEOID": False, "Estimate": True, "Margin of error (90%)": True}
    if D["full"]:
        loc = D["local"]
        loc = loc[(loc["indicator"] == indicator) & (loc["year"] == year)][["GEOID", "p_fdr", "cluster_raw", "cluster_fdr"]]
        sub = sub.merge(loc, on="GEOID", how="left")
        for col in ("cluster_raw", "cluster_fdr"):
            sub[col] = sub[col].fillna("Not significant")
        sub["FDR p"] = sub["p_fdr"].round(3)
        hover["FDR p"] = True
    cl_col = "cluster_fdr" if view == "Clusters (FDR-adjusted)" else "cluster_raw"
    map_kwargs = dict(geojson=W["geo"], locations="GEOID", featureidkey="properties.GEOID",
                      hover_name="NAME", map_style="white-bg", center=W["centre"], zoom=W["zoom"])

    if view == "Evidence grade" and D["evidence"] is not None:
        ev = D["evidence"][(D["evidence"]["indicator"] == indicator) & (D["evidence"]["year"] == year)][
            ["GEOID", "grade"]].copy()
        sub = sub.merge(ev, on="GEOID", how="left")
        sub["Grade"] = pd.Categorical(sub["grade"], categories=an.GRADE_ORDER, ordered=True)
        hover_eg = {**hover, "Grade": True}
        fig = px.choropleth_map(
            sub, color="Grade", color_discrete_map=an.GRADE_COLORS, category_orders={"Grade": an.GRADE_ORDER},
            hover_data=hover_eg, opacity=0.85, **map_kwargs)
    elif view == "Values":
        fig = px.choropleth_map(
            sub, color="value", color_continuous_scale="Viridis", hover_data=hover,
            opacity=0.8, labels={"value": LABEL[indicator]}, **map_kwargs)
        fig.update_coloraxes(colorbar=dict(orientation="h", yanchor="top", y=-0.02, ypad=6, thickness=12, len=0.6,
                                           title=dict(text=""), **({"tickformat": ".0%"} if IS_RATE[indicator] else {})))
        if sub["value"].nunique() < 2:          # a single county (District of Columbia): no scale to show
            fig.update_coloraxes(showscale=False)
    else:
        sub["Cluster"] = sub[cl_col]
        hover["Cluster"] = True
        fig = px.choropleth_map(
            sub, color="Cluster", color_discrete_map=an.CLUSTER_COLORS, category_orders={"Cluster": an.CLUSTER_ORDER},
            hover_data=hover, opacity=0.85, **map_kwargs)
    map_layout = dict(margin=dict(l=0, r=0, t=0, b=MAP_FOOT), height=MAP_HEIGHT,
                      legend=dict(orientation="h", yanchor="top", y=-0.02, x=0))
    fig.update_layout(**map_layout)
    st.markdown(f'<div class="fa-map-title">{LABEL[indicator]}, {window(year)}</div>', unsafe_allow_html=True)
    st.plotly_chart(fig, width="stretch")

    if D["full"] and W["nb"] is not None:
        with st.expander("Bivariate LISA \u2014 spatial co-clustering of indicator pairs"):
            # Pairs tested by the pipeline when this state's build includes them; otherwise every
            # pair of indicators, computed here on demand.
            from_pipeline = D["bv"] is not None and D["bv_pairs"] is not None
            if from_pipeline:
                bv_pairs = list(zip(D["bv_pairs"]["x_var"], D["bv_pairs"]["y_var"]))
            else:
                bv_pairs = an.bivariate_pairs(list(LABEL))
            if len(bv_pairs):
                x_var, y_var = st.selectbox(
                    "Indicator pair", bv_pairs, key=f"bv_pair_{state}",
                    format_func=lambda pr: f"{LABEL[pr[0]]} (focal) ~ {LABEL[pr[1]]} (lag)")
                if from_pipeline:
                    # The pipeline table lists only the counties significant before FDR correction.
                    bv = D["bv"]
                    bv = bv[(bv["year"] == year) & (bv["x_var"] == x_var) & (bv["y_var"] == y_var)][["GEOID", "cluster_fdr"]]
                else:
                    bv = bivariate_on_the_fly(state, year, x_var, y_var, stamp)[["GEOID", "cluster_fdr"]]
                bv_sub = sub[["GEOID", "NAME"]].merge(bv, on="GEOID", how="left")
                bv_sub["cluster_fdr"] = bv_sub["cluster_fdr"].fillna("Not significant")
                bv_sub["Cluster"] = bv_sub["cluster_fdr"]
                bvfig = px.choropleth_map(
                    bv_sub, color="Cluster", color_discrete_map=an.CLUSTER_COLORS,
                    category_orders={"Cluster": an.CLUSTER_ORDER},
                    hover_data={"GEOID": False, "cluster_fdr": True}, opacity=0.85, **map_kwargs)
                bvfig.update_layout(**map_layout)      # same frame as the main map, so the same view fits
                st.plotly_chart(bvfig, width="stretch")
                st.caption(
                    "Each county's *focal* indicator value is compared against its neighbours' *lagged* indicator value. "
                    "High-High means the focal county has a high focal value and its neighbours have high lagged values. "
                    f"p-values are FDR-adjusted (BH) across {n_counties} {unit}."
                )
            else:
                st.info("Bivariate LISA results not available for the selected window.")
