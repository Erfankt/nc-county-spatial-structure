"""County Spatial Structure explorer.

Shows where a state's counties cluster on ACS indicators and how much of it survives multiple-testing
correction and ACS sampling error. A state's results come from app/data/<ST>/ (built by the R pipeline and
committed to the repository) or are retrieved and calculated in the app itself (app/compute.py) when a
visitor asks for a state that has none yet.
Run locally:  streamlit run app/streamlit_app.py
"""
from __future__ import annotations

import os
import sys
import threading
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import plotly.io as pio
import streamlit as st

import analysis as an
import compute

st.set_page_config(page_title="County Spatial Structure", page_icon=":material/map:", layout="wide")


# -------------------------------------------------------------- theme ("Survey sheet")
# A cool, technical look: pale grey-blue ground, white panels with hairline borders and square corners,
# IBM Plex Sans for text and Plex Mono for labels and numbers, one cartographic blue accent.
# Purely cosmetic -- no functional change to any widget, chart, or data flow below.
_THEME_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500;600&display=swap');

:root {
  --ink: #101c2b;
  --muted: #5a6877;
  --ground: #eef2f5;
  --panel: #ffffff;
  --line: #c9d2db;
  --accent: #0a6c9b;
  --accent-dark: #084f73;
  --accent-soft: #e3f0f7;
}

html, body, .stApp { background-color: var(--ground) !important; }
.stApp, .stApp p, .stApp li, .stApp span, .stApp div, .stApp label { font-family: 'IBM Plex Sans', -apple-system, BlinkMacSystemFont, sans-serif; }
.block-container { padding-top: 4rem; max-width: 1240px; }

/* Material icon glyphs (expander chevrons, select arrows, etc.) must keep their own icon font --
   the broad font-family rule above otherwise turns the glyph ligature into literal text. */
[data-testid="stIconMaterial"],
[class*="material-symbols"],
[class*="MaterialSymbols"] {
  font-family: 'Material Symbols Rounded', 'Material Symbols Outlined', 'Material Icons' !important;
  font-weight: normal !important;
}

h1, h2, h3 { font-family: 'IBM Plex Sans', sans-serif !important; color: var(--ink) !important; letter-spacing: -0.015em; font-weight: 600 !important; }
[data-testid="stMarkdownContainer"] h3 { font-size: 1.05rem !important; text-transform: none; margin-top: 0.3rem; padding-bottom: 0.35rem; border-bottom: 1px solid var(--line); }

.fa-hero { border-bottom: 1px solid var(--ink); padding-bottom: 0.9rem; margin-bottom: 1.1rem; }
.fa-hero .fa-tag { font-family: 'IBM Plex Mono', monospace; font-size: 0.7rem; font-weight: 500; letter-spacing: 0.08em; text-transform: uppercase; color: var(--accent); margin: 0 0 0.35rem 0; }
.fa-hero h1 { margin: 0 0 0.35rem 0 !important; font-size: 1.9rem !important; line-height: 1.15; }
.fa-hero p { color: var(--muted); font-size: 0.85rem; margin: 0; }
.fa-map-title { font-weight: 600; color: var(--ink); font-size: 0.98rem; margin: 0 0 0.5rem 0; }
.fa-controls-kicker { font-family: 'IBM Plex Mono', monospace; font-size: 0.68rem; font-weight: 500; letter-spacing: 0.08em; text-transform: uppercase; color: var(--muted); margin: 0 0 0.3rem 0; }

/* ---- Tabs ---- */
[data-baseweb="tab-list"] { gap: 1.4rem; border-bottom: 1px solid var(--line); }
[data-baseweb="tab"] { font-size: 0.95rem; }
[data-baseweb="tab"][aria-selected="true"] { color: var(--accent) !important; font-weight: 600; }
[data-baseweb="tab-highlight"] { background-color: var(--accent) !important; }

/* ---- Inputs: square, hairline ---- */
[data-baseweb="select"] > div, [data-baseweb="input"] > div, [data-baseweb="base-input"] {
  border-radius: 2px !important; background-color: var(--panel) !important; border-color: var(--line) !important;
}
[data-testid="stWidgetLabel"] p { font-size: 0.8rem; color: var(--muted); font-weight: 500; }

/* ---- Buttons ---- */
.stButton > button, .stDownloadButton > button {
  background-color: var(--panel); color: var(--accent-dark); border: 1px solid var(--accent);
  border-radius: 2px; font-weight: 500; box-shadow: none;
}
.stButton > button[kind="primary"] { background-color: var(--accent); color: #fff; }
.stButton > button:hover, .stDownloadButton > button:hover { background-color: var(--accent-dark); border-color: var(--accent-dark); color: #fff; }
.stButton > button:disabled, .stDownloadButton > button:disabled { background-color: #d5dbe1; border-color: #d5dbe1; color: #fff; opacity: 0.8; }


/* ---- Map switches: a small card laid over the top-left corner of the map ---- */
div:has(> .st-key-maptoggles) { position: relative; height: 0; min-height: 0; margin: 0; padding: 0; }
.st-key-maptoggles {
  position: absolute; z-index: 20; width: 190px; top: calc(1rem + 10px); left: 10px; gap: 4px !important;
}
.st-key-maptoggles [data-testid="stElementContainer"] { width: 190px; }
.st-key-maptoggles label { background: rgba(255,255,255,0.94); padding: 0.25rem 0.6rem; border: 1px solid var(--line); border-radius: 2px; width: 100%; }
.st-key-maptoggles [data-testid="stWidgetLabel"] p { color: var(--ink); font-size: 0.8rem; }

/* ---- Panels ---- */
[data-testid="stExpander"] { border: 1px solid var(--line) !important; border-radius: 2px !important; background: var(--panel); overflow: hidden; }
[data-testid="stAlert"], [data-testid="stAlert"] > div { border-radius: 2px !important; background: var(--panel) !important; background-color: var(--panel) !important; }
[data-testid="stAlert"] { border: 1px solid var(--line); border-left: 4px solid var(--accent); }
[data-testid="stAlert"] p { color: var(--ink) !important; }
[data-testid="stDataFrame"] { border: 1px solid var(--line); border-radius: 2px; overflow: hidden; }
[data-testid="stCaptionContainer"] { color: var(--muted) !important; }
hr { border-color: var(--line) !important; }
.stCodeBlock, pre { border-radius: 2px !important; }
</style>
"""
st.markdown(_THEME_CSS, unsafe_allow_html=True)

# Matching Plotly template: same palette/typography, applied to every chart in the app.
# Explicit color maps elsewhere (cluster/grade/CV-tier colors, the coefficient palette)
# are untouched -- this only sets fonts, backgrounds, gridlines, and the default
# categorical color cycle for charts that don't specify their own colors.
_FA_COLORWAY = [
    "#0a6c9b", "#101c2b", "#7a5195", "#c08a00", "#2a9d8f", "#b5483a",
    "#5c7c99", "#8a8d5a", "#a35c9a", "#4f7942", "#d0743c", "#4a5a68",
]
pio.templates["surveysheet"] = go.layout.Template(
    layout=go.Layout(
        font=dict(family="IBM Plex Sans, -apple-system, sans-serif", color="#101c2b", size=13),
        title=dict(font=dict(family="IBM Plex Sans, sans-serif", color="#101c2b", size=16)),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        colorway=_FA_COLORWAY,
        xaxis=dict(gridcolor="#dbe2e9", linecolor="#c9d2db", zerolinecolor="#c9d2db"),
        yaxis=dict(gridcolor="#dbe2e9", linecolor="#c9d2db", zerolinecolor="#c9d2db"),
        legend=dict(bgcolor="rgba(0,0,0,0)"),
        hoverlabel=dict(bgcolor="#ffffff", bordercolor="#0a6c9b",
                        font=dict(color="#101c2b", family="IBM Plex Sans, sans-serif")),
    )
)
pio.templates.default = "surveysheet"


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


STATES = an.available_states()          # states with results: in the repository, or calculated in this app
ALL_STATES = sorted(an.STATE_NAMES, key=an.STATE_NAMES.get)


# --------------------------------------- retrieve and calculate a state (runs on the server)
def _census_key() -> str | None:
    """The key the visitor typed in, else (optionally) one from the Streamlit secrets. The visitor's key is
    kept only in their own browser session: never stored, logged or written to the results.
    Without any key the Census API still answers, but only a limited number of requests per day."""
    typed = (st.session_state.get("census_key_input") or "").strip().strip("\"'")
    if typed:
        return typed
    try:
        key = st.secrets.get("CENSUS_API_KEY")
    except Exception:                     # no secrets configured
        key = None
    return key or os.environ.get("CENSUS_API_KEY") or None


def key_input(where: str) -> None:
    """Field for the visitor's own Census API key."""
    st.text_input(
        "Your Census API key (optional)", type="password", key=f"census_key_input_{where}",
        help="A free key from api.census.gov/data/key_signup.html. It is used only for your request, kept in "
             "your browser session, and never saved.",
        placeholder="Paste your key; leave empty to try without one",
        value=st.session_state.get("census_key_input", ""),
        on_change=lambda: st.session_state.__setitem__("census_key_input",
                                                       st.session_state.get(f"census_key_input_{where}", "")))
    st.caption("Free at [api.census.gov/data/key_signup.html](https://api.census.gov/data/key_signup.html). "
               "Without a key the Census Bureau limits the number of requests per day.")


@st.cache_resource
def _build_locks() -> dict:
    """One lock per state, shared by all visitors, so that a state is never calculated twice at once."""
    return {}


def calculate(state: str) -> None:
    """Download and analyse one state with a progress bar, then show it."""
    name = an.STATE_NAMES[state]
    lock = _build_locks().setdefault(state, threading.Lock())
    if not lock.acquire(blocking=False):
        st.info(f"{name} is being calculated for another visitor right now. It will be ready in a minute or "
                "two: reload the page then.")
        return
    try:
        bar = st.progress(0.0, text=f"Starting {name} ...")
        compute.build_state(state, key=_census_key(),
                            progress=lambda f, msg: bar.progress(min(max(f, 0.0), 1.0), text=msg))
    except compute.BuildError as e:
        st.error(f"{name} could not be calculated: {e}")
        return
    except Exception as e:                 # anything unexpected: say so, keep the app running
        st.error(f"{name} could not be calculated ({type(e).__name__}: {e}).")
        return
    finally:
        lock.release()
    st.session_state["pending_state"] = state
    st.rerun()


@st.cache_data(show_spinner=False, max_entries=8)
def results_zip(state: str, stamp: float) -> bytes:
    return compute.zip_folder(an.state_dir(state))


# ------------------------------------------------------------- basemap
# Satellite imagery (Esri World Imagery tiles, fetched by the visitor's browser) and the outlines of the
# U.S. states (Census cartographic boundaries via us-atlas, simplified; app/assets/us_states.geojson).
_SATELLITE_TILES = "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"


@st.cache_data(show_spinner=False)
def us_states_geojson() -> dict:
    import json
    return json.loads((Path(__file__).parent / "assets" / "us_states.geojson").read_text(encoding="utf-8"))


def apply_basemap(fig, satellite: bool, show_states: bool) -> None:
    """Add the chosen background under the county layer."""
    layers = []
    if satellite:
        layers.append(dict(sourcetype="raster", source=[_SATELLITE_TILES], below="traces",
                           sourceattribution="Imagery: Esri, Maxar, Earthstar Geographics"))
    if show_states:
        geo = us_states_geojson()
        if not satellite:                  # on a plain map the other states get a light fill for context
            layers.append(dict(sourcetype="geojson", source=geo, type="fill", below="traces",
                               color="#dde4ea", opacity=1.0))
        layers.append(dict(sourcetype="geojson", source=geo, type="line", below="traces",
                           color="#ffffff" if satellite else "#7d8b99", line=dict(width=1.2), opacity=0.95))
    if layers:
        fig.update_layout(map_layers=layers)
    if satellite:
        fig.update_traces(marker_line_color="rgba(255,255,255,0.8)", marker_line_width=0.6, selector=dict(type="choroplethmap"))


# ------------------------------------------------------------- page
# The title names the selected state, so it is filled in once the state control below has been read.
hero = st.container()
(tab_map,) = st.tabs(["Map explorer"])


def show_hero(title: str) -> None:
    hero.markdown(
        f"""
        <div class="fa-hero">
          <div class="fa-tag">County spatial structure &middot; ACS 5-year estimates</div>
          <h1>{title}</h1>
        </div>
        """,
        unsafe_allow_html=True,
    )


# A state calculated in this session is shown as soon as it is ready.
if "pending_state" in st.session_state:
    st.session_state["state"] = st.session_state.pop("pending_state")
if st.session_state.get("state") not in ALL_STATES:
    st.session_state["state"] = "NC"

# ------------------------------------------------------------ map explorer
with tab_map:
    st.markdown('<div class="fa-controls-kicker">Map controls</div>', unsafe_allow_html=True)
    c0, c1, c2, c3 = st.columns([2.3, 2.1, 2, 2.9])
    with c0:
        state = st.selectbox(
            "State", ALL_STATES, key="state",
            format_func=lambda a: an.STATE_NAMES[a] if a in STATES else f"{an.STATE_NAMES[a]} (not calculated)")

    if state not in STATES:
        state_name, unit = an.STATE_NAMES[state], an.county_term(state)
        show_hero("Where do counties cluster?")
        st.info(
            f"{state_name} has no results yet. The app can download its American Community Survey estimates and "
            "county boundaries from the U.S. Census Bureau and run the same analysis as for the other states: "
            "clusters with multiple-testing correction, a check against the margins of error, and evidence "
            "grades. It takes about a minute, more for states with many counties. The results are then kept on "
            "this server, for every visitor."
        )
        key_input("new")
        if st.button(f"Retrieve and calculate {state_name}", type="primary"):
            calculate(state)
        st.stop()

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
            ["Values", "Clusters (FDR-adjusted)"]
        view_help = (
            "**Evidence grade** \u2014 one trust label per county, combining FDR significance, "
            "agreement between the permutation and analytic tests, and resampling stability "
            "(*Robust* down to *Unreliable estimate*).\n\n"
            "**Values** \u2014 the raw indicator value itself, shaded continuously. No cluster "
            "testing involved.\n\n"
            "**Clusters (FDR-adjusted)** \u2014 hotspot/coldspot/outlier labels after correcting "
            f"for testing all {n_counties} {unit} at once."
        )
    else:
        view_opts = ["Values"]
        view_help = "**Values** \u2014 the raw indicator value itself, shaded continuously."
    with c3:
        view = st.radio("Map shows", view_opts, horizontal=True, help=view_help)

    # A state with too few counties for cluster tests gets a title that does not promise any.
    show_hero("Where do counties cluster?" if D["full"] else "County indicators")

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

    # Where these results come from; recalculate from the Census API, or download to keep them.
    built_here = META.get("built_by") == "app"
    if built_here:
        st.caption(f"Calculated in this app from the Census API on {META['built_at']}.")
    with st.expander("Recalculate or download these results"):
        if built_here:
            st.caption(
                "These results were retrieved and calculated in this app. They stay on the server until the app "
                "restarts. To keep them for good, download them and add the folder to app/data/ in the repository."
            )
            st.download_button(f"Download the {state_name} results (zip)", results_zip(state, stamp),
                               file_name=f"{state}_county_spatial_structure.zip", mime="application/zip")
        else:
            st.caption("These results come from the project's R pipeline and are stored in the repository.")
        key_input("re")
        if st.button(f"Recalculate {state_name} from the Census API"):
            calculate(state)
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
    cl_col = "cluster_fdr"
    map_kwargs = dict(geojson=W["geo"], locations="GEOID", featureidkey="properties.GEOID",
                      hover_name="NAME", map_style="white-bg", center=W["centre"], zoom=W["zoom"])

    # The map's own switches sit on top of the map (see the .st-key-maptoggles style), so they are created
    # right before the chart and read before the figure is built.
    st.markdown(f'<div class="fa-map-title">{LABEL[indicator]}, {window(year)}</div>', unsafe_allow_html=True)
    with st.container(key="maptoggles"):
        satellite = st.toggle("Satellite imagery", key="satellite")
        show_states = st.toggle("U.S. states", key="show_states")
    fill = 0.55 if satellite else 0.85          # see the imagery through the counties

    if view == "Evidence grade" and D["evidence"] is not None:
        ev = D["evidence"][(D["evidence"]["indicator"] == indicator) & (D["evidence"]["year"] == year)][
            ["GEOID", "grade"]].copy()
        sub = sub.merge(ev, on="GEOID", how="left")
        sub["Grade"] = pd.Categorical(sub["grade"], categories=an.GRADE_ORDER, ordered=True)
        hover_eg = {**hover, "Grade": True}
        fig = px.choropleth_map(
            sub, color="Grade", color_discrete_map=an.GRADE_COLORS, category_orders={"Grade": an.GRADE_ORDER},
            hover_data=hover_eg, opacity=fill, **map_kwargs)
    elif view == "Values":
        fig = px.choropleth_map(
            sub, color="value", color_continuous_scale="Viridis", hover_data=hover,
            opacity=fill, labels={"value": LABEL[indicator]}, **map_kwargs)
        fig.update_coloraxes(colorbar=dict(orientation="h", yanchor="top", y=-0.02, ypad=6, thickness=12, len=0.6,
                                           title=dict(text=""), **({"tickformat": ".0%"} if IS_RATE[indicator] else {})))
        if sub["value"].nunique() < 2:          # a single county (District of Columbia): no scale to show
            fig.update_coloraxes(showscale=False)
    else:
        sub["Cluster"] = sub[cl_col]
        hover["Cluster"] = True
        fig = px.choropleth_map(
            sub, color="Cluster", color_discrete_map=an.CLUSTER_COLORS, category_orders={"Cluster": an.CLUSTER_ORDER},
            hover_data=hover, opacity=fill, **map_kwargs)
    map_layout = dict(margin=dict(l=0, r=0, t=0, b=MAP_FOOT), height=MAP_HEIGHT,
                      legend=dict(orientation="h", yanchor="top", y=-0.02, x=0))
    fig.update_layout(**map_layout)
    apply_basemap(fig, satellite, show_states)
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
                    hover_data={"GEOID": False, "cluster_fdr": True}, opacity=fill, **map_kwargs)
                bvfig.update_layout(**map_layout)      # same frame as the main map, so the same view fits
                apply_basemap(bvfig, satellite, show_states)
                st.plotly_chart(bvfig, width="stretch")
                st.caption(
                    "Each county's *focal* indicator value is compared against its neighbours' *lagged* indicator value. "
                    "High-High means the focal county has a high focal value and its neighbours have high lagged values. "
                    f"p-values are FDR-adjusted (BH) across {n_counties} {unit}."
                )
            else:
                st.info("Bivariate LISA results not available for the selected window.")
