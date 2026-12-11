import functools
import json
import math
import os
import warnings
import aerosandbox as asb
import dash
import dash_bootstrap_components as dbc
import matplotlib.colors as mcolors
import neuralfoil as nf
import numpy as np
import plotly.graph_objects as go
from dash import ALL, Input, Output, State, ctx, dash_table, dcc, html, no_update
from plotly.subplots import make_subplots

# Inputs
AIRFOILS = lambda: search_airfoils_by_geometry(5.0, 15.0, 0.0, 15.0)
REYNOLDS = 100000   # Re for the NeuralFoil polars
TOP_N = 30          # keep only the top N by Cl_max (None = keep all)

AIRFOIL_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Airfoils", "airfoils.json")

PINNED_PALETTE = [
    "#00d4ff", "#ff6b6b", "#ffd93d", "#6bcb77",
    "#c77dff", "#ff9f1c", "#4cc9f0", "#f72585",
    "#a8e6cf", "#ff8fab", "#b5e48c", "#9bf6ff",
]

PARCOORDS_DIMS = [
    ("thickness",     "t/c (%)",    0.1,    1, ""),
    ("camber",        "Camber (%)", 0.1,    1, ""),
    ("cl_max",        "Cl_max",     0.01,   2, "↑"),
    ("ld_max",        "L/D_max",    0.5,    1, "↑"),
    ("endurance_max", "Cl^1.5/Cd",  0.5,    1, "↑"),
    ("cd_min",        "Cd_min",     0.0005, 4, "↓"),
    ("abs_cm0",       "|Cm_0|",     0.005,  3, "↓"),
]

PARCOORDS_LABELS = {key: label for key, label, *_ in PARCOORDS_DIMS}

PARETO_PLOT_CONFIG = {"displaylogo": False}
PLOT_CONFIG = {"displaylogo": False, "modeBarButtonsToRemove": ["select2d", "lasso2d"]}
PARCOORDS_PLOT_CONFIG = {"staticPlot": True}

PLOTLY_DARK_BASE = dict(
    template="plotly_dark",
    paper_bgcolor="rgba(0,0,0,0)",
    plot_bgcolor="rgba(12,18,32,0.55)",
    font=dict(size=11, color="#e2e8f0"),
)

DARK_AXIS_GRID = dict(
    showgrid=True,
    gridcolor="rgba(255,255,255,0.10)",
    gridwidth=0.5,
    zerolinecolor="rgba(255,255,255,0.18)",
)

DARK_SPIKE_AXIS = dict(
    showspikes=True,
    spikemode="across",
    spikesnap="cursor",
    spikethickness=1,
    spikedash="dot",
    spikecolor="rgba(255,255,255,0.38)",
    **DARK_AXIS_GRID,
)

FILTER_LABEL_STYLE = {"width": "96px", "flexShrink": "0"}

def build_airfoil_json(json_filename=AIRFOIL_JSON):
    db_dir = os.path.join(os.path.dirname(asb.__file__), "geometry", "airfoil", "airfoil_database")
    names = sorted(os.path.splitext(f)[0].lower() for f in os.listdir(db_dir) if f.endswith(".dat"))
    print(f"Building '{json_filename}' from {len(names)} AeroSandbox airfoils (one-off)...")
    airfoil_data = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name in names:
            try:
                af = asb.Airfoil(name=name)
                if af.coordinates is None:
                    continue
                thickness = round(100 * float(af.max_thickness()), 1)
                camber = round(100 * float(af.max_camber()), 1)
            except Exception:
                continue
            if np.isfinite(thickness) and np.isfinite(camber):
                airfoil_data[name] = {"max_thickness_percent": thickness, "max_camber_percent": camber}
    os.makedirs(os.path.dirname(json_filename), exist_ok=True)
    with open(json_filename, "w", encoding="utf-8") as f:
        json.dump(airfoil_data, f, indent=4)
    print(f"  -> Wrote {len(airfoil_data)} airfoils.")
    return airfoil_data

@functools.lru_cache(maxsize=None)
def load_airfoil_data(json_filename=AIRFOIL_JSON):
    try:
        with open(json_filename, "r", encoding="utf-8") as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError) as exc:
        if isinstance(exc, json.JSONDecodeError):
            print(f"[WARNING] '{json_filename}' is not valid JSON, rebuilding it.")
        return build_airfoil_json(json_filename)

def search_airfoils_by_geometry(min_thick=0.0, max_thick=66.4, min_camber=0.0, max_camber=16.4, json_filename=AIRFOIL_JSON):
    print(f"Searching for Thickness: {min_thick}-{max_thick}% | Camber: {min_camber}-{max_camber}%...")
    matched = [
        name for name, specs in load_airfoil_data(json_filename).items()
        if (t := specs.get("max_thickness_percent")) is not None
        and (c := specs.get("max_camber_percent")) is not None
        and min_thick <= t <= max_thick and min_camber <= c <= max_camber
    ]
    print(f"  -> Found {len(matched)} airfoils matching the criteria.")
    return matched

def search_airfoils_by_name(*search_terms, json_filename=AIRFOIL_JSON):
    if not search_terms:
        print("  -> No search terms provided.")
        return []
    print(f"Searching for terms: {', '.join(search_terms)}...")
    terms_lower = [t.lower() for t in search_terms]
    matched = [name for name in load_airfoil_data(json_filename) if any(t in name.lower() for t in terms_lower)]
    print(f"  -> Found {len(matched)} airfoils matching the search terms.")
    return matched

def fetch_af_polar(af_name, re_num):
    print(f"  -> COMPUTING: {af_name} at Re={re_num} using NeuralFoil...")
    alphas = np.linspace(-5, 15, 101)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        airfoil = asb.Airfoil(name=af_name)
    coords = airfoil.coordinates
    if coords is None or len(coords) < 3:
        print(f"  -> SKIPPED: {af_name} is not in the AeroSandbox airfoil database.")
        return None, None
    try:
        aero = nf.get_aero_from_airfoil(airfoil=airfoil, alpha=alphas, Re=re_num)
        cl, cd, cm = aero["CL"], aero["CD"], aero["CM"]
    except Exception as e:
        print(f"  -> ERROR: Failed to compute {af_name} with NeuralFoil: {e}")
        return None, None

    ld = cl / cd
    endurance = (np.maximum(cl, 0.0) ** 1.5) / cd
    idx_cl_max = int(np.argmax(cl))
    idx_ld_max = int(np.argmax(ld))
    idx_alpha0 = int(np.argmin(np.abs(alphas)))

    db_specs = load_airfoil_data().get(af_name, {})
    thickness = db_specs.get("max_thickness_percent", 0.0)
    camber = db_specs.get("max_camber_percent", 0.0)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            t_val = 100.0 * float(airfoil.max_thickness())
            if np.isfinite(t_val):
                thickness = round(t_val, 2)
        except Exception:
            pass
        try:
            c_val = 100.0 * float(airfoil.max_camber())
            if np.isfinite(c_val):
                camber = round(c_val, 2)
        except Exception:
            pass

    polar = {
        "alpha": alphas,
        "cl": cl,
        "cd": cd,
        "cm": cm,
        "ld": ld,
        "coords": coords,
    }
    metrics = {
        "name": af_name,
        "display_name": af_name.upper(),
        "cl_max": float(cl[idx_cl_max]),
        "ld_max": float(ld[idx_ld_max]),
        "endurance_max": float(np.max(endurance)),
        "cd_min": float(np.min(cd)),
        "cm0": float(cm[idx_alpha0]),
        "abs_cm0": float(abs(cm[idx_alpha0])),
        "alpha_stall": float(alphas[idx_cl_max]),
        "thickness": float(thickness),
        "camber": float(camber),
    }
    return polar, metrics

def load_and_compute_data(reynolds_number=REYNOLDS):
    names = AIRFOILS() if callable(AIRFOILS) else AIRFOILS
    names = list(dict.fromkeys(n.lower() for n in names))
    raw_airfoils, records = {}, []
    for name in names:
        polar, metrics = fetch_af_polar(name, reynolds_number)
        if polar is not None and metrics is not None:
            raw_airfoils[name] = polar
            records.append(metrics)
    records.sort(key=lambda r: r["cl_max"], reverse=True)
    if TOP_N is not None:
        records = records[:TOP_N]
        print(f"\n  -> Filtered down to the top {len(records)} airfoils by Cl_max.")
    airfoils = {r["name"]: raw_airfoils[r["name"]] for r in records}
    return airfoils, records

def compute_pareto(records_subset):
    if not records_subset:
        return []
    ordered = sorted(records_subset, key=lambda r: (r["ld_max"], r["cl_max"]), reverse=True)
    pareto, best_cl = [], -np.inf
    for row in ordered:
        if row["cl_max"] > best_cl:
            pareto.append(row)
            best_cl = row["cl_max"]
    pareto.sort(key=lambda r: r["ld_max"])
    return pareto

def _compute_filter_specs(records):
    specs = []
    for key, label, step, decimals, hint in PARCOORDS_DIMS:
        vals = [r[key] for r in records]
        if vals:
            lo = round(math.floor(min(vals) / step) * step, decimals)
            hi = round(math.ceil(max(vals) / step) * step, decimals)
            if hi <= lo:
                hi = round(lo + step, decimals)
        else:
            lo, hi = 0.0, step
        specs.append({
            "key": key,
            "label": label,
            "step": step,
            "hint": hint,
            "min": lo,
            "max": hi,
        })
    return specs

def apply_criteria_filter(records, active_ranges):
    if not active_ranges:
        return [r["name"] for r in records]
    matched = []
    for r in records:
        if all(lo - 1e-9 <= r[key] <= hi + 1e-9 for key, (lo, hi) in active_ranges.items()):
            matched.append(r["name"])
    return matched


def make_pinned_color_map(pinned):
    return {name: PINNED_PALETTE[i % len(PINNED_PALETTE)] for i, name in enumerate(pinned)}


def build_table_rows(records, screened_set, pareto_set):
    rows = []
    for r in records:
        if r["name"] not in screened_set:
            continue
        rows.append({
            "id": r["name"],
            "display_name": r["display_name"],
            "pareto": "★" if r["name"] in pareto_set else "",
            "cl_max": round(r["cl_max"], 3),
            "ld_max": round(r["ld_max"], 1),
            "endurance_max": round(r["endurance_max"], 1),
            "cd_min": round(r["cd_min"], 5),
            "cm0": round(r["cm0"], 4),
            "alpha_stall": round(r["alpha_stall"], 1),
            "thickness": round(r["thickness"], 1),
            "camber": round(r["camber"], 1),
        })
    return rows

def _build_pinned_row_styles(pinned):
    return [
        {
            "if": {"filter_query": f'{{id}} = "{name}"'},
            "borderLeft": f"4px solid {color}",
            "backgroundColor": "rgba(255, 255, 255, 0.05)",
        }
        for name, color in make_pinned_color_map(pinned).items()
    ]

def _build_dropdown_options(records_subset):
    return [
        {"label": f"{r['display_name']}  (Cl {r['cl_max']:.2f}, L/D {r['ld_max']:.0f})", "value": r["name"]}
        for r in records_subset
    ]

def _extract_point_name(pt):
    cd = pt.get("customdata")
    return cd[0] if isinstance(cd, list) and cd else (cd if isinstance(cd, str) else None)

def _make_parcoords_fig(records, color_key, filter_specs, active_ranges=None):
    active_ranges = active_ranges or {}
    dimensions = []
    for spec in filter_specs:
        key = spec["key"]
        dim_dict = dict(
            label=spec["label"],
            range=[spec["min"], spec["max"]],
            values=[r[key] for r in records],
        )
        if key in active_ranges:
            dim_dict["constraintrange"] = active_ranges[key]
        dimensions.append(dim_dict)

    color_vals = [r[color_key] for r in records]
    fig = go.Figure(go.Parcoords(
        line=dict(
            color=color_vals,
            colorscale="Plasma",
            showscale=True,
            cmin=min(color_vals) if color_vals else 0,
            cmax=max(color_vals) if color_vals else 1,
            colorbar=dict(
                title=dict(text=PARCOORDS_LABELS[color_key], font=dict(size=10)),
                thickness=12,
                len=0.88,
                tickfont=dict(size=9),
            ),
        ),
        dimensions=dimensions,
        labelangle=-12,
        labelfont=dict(size=11, color="#f1f5f9"),
        tickfont=dict(size=9, color="#94a3b8"),
        rangefont=dict(size=9, color="#38bdf8"),
    ))
    fig.update_layout(
        **{**PLOTLY_DARK_BASE, "plot_bgcolor": "rgba(0,0,0,0)"},
        margin=dict(l=38, r=48, t=40, b=18),
        height=340,
    )
    return fig

def _make_pareto_fig(records, screened_set, pinned):
    fig = go.Figure()
    screened_recs = [r for r in records if r["name"] in screened_set]
    outside_recs = [r for r in records if r["name"] not in screened_set]
    pinned_set = set(pinned)
    pinned_colors = make_pinned_color_map(pinned)
    screened_by_name = {r["name"]: r for r in screened_recs}

    pareto_recs = compute_pareto(screened_recs)
    pareto_set = {r["name"] for r in pareto_recs}

    if outside_recs:
        fig.add_trace(go.Scatter(
            x=[r["ld_max"] for r in outside_recs],
            y=[r["cl_max"] for r in outside_recs],
            mode="markers",
            marker=dict(color="rgba(148,163,184,0.22)", size=6),
            name="Filtered out",
            hoverinfo="skip",
        ))

    def _customdata(subset):
        return [
            [
                r["name"],
                r["display_name"],
                f"{r['ld_max']:.1f}",
                f"{r['cl_max']:.3f}",
                f"{r['thickness']:.1f}%",
                f"{r['camber']:.1f}%",
                f"{r['cm0']:.4f}",
            ]
            for r in subset
        ]

    hover_tpl = (
        "<b>%{customdata[1]}</b><br>"
        "L/D_max: %{customdata[2]}<br>"
        "Cl_max: %{customdata[3]}<br>"
        "t/c: %{customdata[4]} | Camber: %{customdata[5]} | Cm0: %{customdata[6]}"
        "<extra></extra>"
    )

    unpinned_recs = [r for r in screened_recs if r["name"] not in pinned_set]
    if unpinned_recs:
        fig.add_trace(go.Scatter(
            x=[r["ld_max"] for r in unpinned_recs],
            y=[r["cl_max"] for r in unpinned_recs],
            mode="markers",
            marker=dict(
                color="rgba(148,163,184,0.65)",
                size=8,
                line=dict(width=0.8, color="rgba(255,255,255,0.35)"),
            ),
            customdata=_customdata(unpinned_recs),
            name="Screened",
            hovertemplate=hover_tpl,
        ))

    if pareto_recs:
        fig.add_trace(go.Scatter(
            x=[r["ld_max"] for r in pareto_recs],
            y=[r["cl_max"] for r in pareto_recs],
            mode="lines",
            line=dict(color="#ff4d6d", width=2.2),
            name="Pareto Front",
            hoverinfo="skip",
        ))

    pinned_recs = [screened_by_name[n] for n in pinned if n in screened_by_name]
    if pinned_recs:
        fig.add_trace(go.Scatter(
            x=[r["ld_max"] for r in pinned_recs],
            y=[r["cl_max"] for r in pinned_recs],
            mode="markers",
            marker=dict(
                size=11,
                color=[pinned_colors[r["name"]] for r in pinned_recs],
                line=dict(width=1.5, color="#ffffff"),
            ),
            customdata=_customdata(pinned_recs),
            name="Pinned",
            hovertemplate=hover_tpl,
        ))

    label_recs = [r for r in screened_recs if r["name"] in pareto_set or r["name"] in pinned_set]
    if label_recs:
        fig.add_trace(go.Scatter(
            x=[r["ld_max"] for r in label_recs],
            y=[r["cl_max"] for r in label_recs],
            mode="text",
            text=[r["display_name"] for r in label_recs],
            textposition="top center",
            textfont=dict(
                size=[10 if r["name"] in pinned_set else 9 for r in label_recs],
                color=[pinned_colors[r["name"]] if r["name"] in pinned_set else "#fda4af" for r in label_recs],
            ),
            showlegend=False,
            hoverinfo="skip",
        ))

    fig.update_layout(
        **PLOTLY_DARK_BASE,
        margin=dict(l=55, r=16, t=38, b=46),
        height=485,
        dragmode="select",
        clickmode="event",
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=1.01,
            xanchor="left",
            x=0.0,
            font=dict(size=10),
            bgcolor="rgba(0,0,0,0)",
        ),
        xaxis=dict(title="Max L/D", **DARK_AXIS_GRID),
        yaxis=dict(title="Max Lift (Cl_max)", **DARK_AXIS_GRID),
        uirevision="pareto-ld-cl",
    )
    return fig

def _make_geometry_fig(all_airfoils, pinned):
    valid_pinned = [n for n in pinned if n in all_airfoils]
    title_cfg = dict(text="Geometry Profile (1:1 Aspect)", font=dict(size=11, color="#cbd5e1"), x=0.5, xanchor="center")
    if not valid_pinned:
        fig = go.Figure()
        fig.update_layout(
            **PLOTLY_DARK_BASE,
            title=title_cfg,
            height=480,
            margin=dict(l=16, r=16, t=30, b=20),
            showlegend=False,
            xaxis=dict(visible=False),
            yaxis=dict(visible=False),
            annotations=[dict(
                text="Pin airfoils from the Pareto Explorer, Table, or Presets to compare cross-sections.",
                xref="paper", yref="paper", x=0.5, y=0.5,
                showarrow=False, font=dict(size=12, color="#94a3b8"),
            )],
        )
        return fig

    pinned_colors = make_pinned_color_map(valid_pinned)
    fig = go.Figure()

    for name in valid_pinned:
        coords = all_airfoils[name]["coords"]
        color = pinned_colors[name]
        r_c, g_c, b_c = mcolors.hex2color(color)
        fill_rgba = f"rgba({int(r_c * 255)},{int(g_c * 255)},{int(b_c * 255)},0.14)"

        fig.add_trace(go.Scatter(
            x=coords[:, 0].tolist(),
            y=coords[:, 1].tolist(),
            mode="lines",
            fill="toself",
            fillcolor=fill_rgba,
            line=dict(color=color, width=2.2),
            name=name.upper(),
            showlegend=False,
            hovertemplate=f"<b>{name.upper()}</b><br>x/c: %{{x:.3f}}<br>y/c: %{{y:.4f}}<extra></extra>",
        ))

    fig.update_layout(
        **PLOTLY_DARK_BASE,
        title=title_cfg,
        height=480,
        margin=dict(l=44, r=12, t=30, b=40),
        showlegend=False,
        xaxis=dict(
            title="x/c",
            range=[-0.04, 1.04],
            constrain="domain",
            **DARK_AXIS_GRID,
        ),
        yaxis=dict(
            title="y/c",
            scaleanchor="x",
            scaleratio=1,
            showticklabels=True,
            **DARK_AXIS_GRID,
        ),
    )
    return fig

def _make_alpha_polars_fig(all_airfoils, pinned):
    specs = [
        (1, 1, "cl", "Cl"),
        (1, 2, "cd", "Cd"),
        (2, 1, "cm", "Cm"),
        (2, 2, "ld", "L/D"),
    ]
    fig = make_subplots(
        rows=2,
        cols=2,
        shared_xaxes=True,
        vertical_spacing=0.12,
        horizontal_spacing=0.11,
        subplot_titles=("Cl vs Alpha", "Cd vs Alpha", "Cm vs Alpha", "L/D vs Alpha"),
    )

    pinned_colors = make_pinned_color_map(pinned)

    for name in pinned:
        if name not in all_airfoils:
            continue
        d = all_airfoils[name]
        color = pinned_colors[name]
        for row_idx, col_idx, key, _ in specs:
            fmt = ".5f" if key == "cd" else (".1f" if key == "ld" else ".3f")
            fig.add_trace(
                go.Scatter(
                    x=d["alpha"],
                    y=d[key],
                    mode="lines",
                    name=name.upper(),
                    showlegend=False,
                    line=dict(color=color, width=2.2),
                    hovertemplate=f"{name.upper()}: %{{y:{fmt}}}<extra></extra>",
                ),
                row=row_idx,
                col=col_idx,
            )

    fig.update_layout(
        **PLOTLY_DARK_BASE,
        height=480,
        margin=dict(l=48, r=12, t=30, b=40),
        showlegend=False,
        hovermode="x unified",
    )
    for row_idx, col_idx, _, y_title in specs:
        fig.update_xaxes(**DARK_SPIKE_AXIS, row=row_idx, col=col_idx)
        fig.update_yaxes(title_text=y_title, **DARK_AXIS_GRID, row=row_idx, col=col_idx)
    fig.update_xaxes(matches="x3", row=1, col=2)
    fig.update_xaxes(matches="x3", row=2, col=2)
    fig.update_xaxes(title_text="Alpha (deg)", row=2, col=1)
    fig.update_xaxes(title_text="Alpha (deg)", row=2, col=2)
    fig.update_annotations(font=dict(size=11, color="#cbd5e1"))
    return fig

def _make_drag_polar_fig(all_airfoils, pinned):
    fig = go.Figure()
    pinned_colors = make_pinned_color_map(pinned)

    for name in pinned:
        if name not in all_airfoils:
            continue
        d = all_airfoils[name]
        color = pinned_colors[name]
        fig.add_trace(go.Scatter(
            x=d["cd"],
            y=d["cl"],
            mode="lines",
            name=name.upper(),
            showlegend=False,
            line=dict(color=color, width=2.2),
            customdata=np.column_stack([d["alpha"], d["ld"]]),
            hovertemplate=(
                f"<b>{name.upper()}</b><br>"
                "Cd: %{x:.5f}<br>"
                "Cl: %{y:.3f}<br>"
                "α: %{customdata[0]:.1f}° | L/D: %{customdata[1]:.1f}"
                "<extra></extra>"
            ),
        ))

    fig.update_layout(
        **PLOTLY_DARK_BASE,
        title=dict(text="Drag Polar (Cl vs Cd)", font=dict(size=11, color="#cbd5e1"), x=0.5, xanchor="center"),
        height=480,
        margin=dict(l=48, r=12, t=30, b=40),
        showlegend=False,
        xaxis=dict(title="Cd", **DARK_SPIKE_AXIS),
        yaxis=dict(title="Cl", **DARK_SPIKE_AXIS),
    )
    return fig

def _build_shared_legend(pinned, records_by_name):
    valid_pinned = [n for n in (pinned or []) if n in records_by_name]
    if not valid_pinned:
        return [html.Span("No airfoils pinned", className="small text-muted")]

    pinned_colors = make_pinned_color_map(valid_pinned)
    items = []
    for name in valid_pinned:
        rec = records_by_name[name]
        color = pinned_colors[name]
        items.append(html.Div([
            html.Span(style={
                "display": "inline-block",
                "width": "18px",
                "height": "4px",
                "borderRadius": "2px",
                "backgroundColor": color,
                "marginRight": "6px",
            }),
            html.Span(name.upper(), className="fw-semibold small me-1", style={"color": "#f1f5f9"}),
            html.Span(
                f"({rec['thickness']:.1f}% t/c, {rec['camber']:.1f}% camb)",
                className="small text-muted",
            ),
        ], className="d-inline-flex align-items-center"))
    return items

def _build_status_badges(n_screened, n_total, n_pinned):
    return [
        dbc.Badge(f"Re = {REYNOLDS:,}", color="secondary", className="me-2 px-2 py-1"),
        dbc.Badge(
            f"Screened: {n_screened}/{n_total}",
            color="info" if n_screened < n_total else "primary",
            className="me-2 px-2 py-1",
        ),
        dbc.Badge(f"Pinned: {n_pinned}", color="success" if n_pinned > 0 else "warning", className="px-2 py-1"),
    ]

def create_app():
    print("Computing airfoil aerodynamics via NeuralFoil...")
    all_airfoils, records = load_and_compute_data()
    records_by_name = {r["name"]: r for r in records}
    all_names = [r["name"] for r in records]
    filter_specs = _compute_filter_specs(records)

    initial_pareto = compute_pareto(records)
    initial_pinned = [r["name"] for r in sorted(initial_pareto, key=lambda r: r["cl_max"], reverse=True)[:6]]
    if not initial_pinned:
        initial_pinned = all_names[:5]
    initial_table_rows = build_table_rows(records, set(all_names), {r["name"] for r in initial_pareto})
    initial_pinned_set = set(initial_pinned)
    initial_selected_rows = [i for i, row in enumerate(initial_table_rows) if row["id"] in initial_pinned_set]
    initial_style_conditional = _build_pinned_row_styles(initial_pinned)

    parcoords_color_options = [{"label": label, "value": key} for key, label, *_ in PARCOORDS_DIMS]
    dropdown_options = _build_dropdown_options(records)

    table_columns = [
        {"name": "Airfoil",  "id": "display_name",  "type": "text"},
        {"name": "PF",       "id": "pareto",        "type": "text"},
        {"name": "Cl_max",   "id": "cl_max",        "type": "numeric"},
        {"name": "L/D_max",  "id": "ld_max",        "type": "numeric"},
        {"name": "Cl^1.5/Cd", "id": "endurance_max", "type": "numeric"},
        {"name": "Cd_min",   "id": "cd_min",        "type": "numeric"},
        {"name": "Cm_0",     "id": "cm0",           "type": "numeric"},
        {"name": "α_stall",  "id": "alpha_stall",   "type": "numeric"},
        {"name": "t/c %",    "id": "thickness",     "type": "numeric"},
        {"name": "Camb %",   "id": "camber",        "type": "numeric"},
    ]

    app = dash.Dash(__name__, external_stylesheets=[dbc.themes.DARKLY])
    app.title = "Airfoil Analyzer v2"
    app.index_string = """<!DOCTYPE html>
<html>
    <head>
        {%metas%}
        <title>{%title%}</title>
        {%favicon%}
        {%css%}
        <style>
            :root {
                --Dash-Fill-Inverse-Strong: #1e293b;
                --Dash-Fill-Interactive-Weak: #334155;
                --Dash-Fill-Interactive-Strong: #00d4ff;
                --Dash-Fill-Primary-Hover: #334155;
                --Dash-Fill-Primary-Active: #475569;
                --Dash-Fill-Disabled: #1e293b;
                --Dash-Shading-Strong: rgba(15, 23, 42, 0.92);
                --Dash-Shading-Weak: rgba(30, 41, 59, 0.72);
                --Dash-Text-Primary: #f1f5f9;
                --Dash-Text-Strong: #ffffff;
                --Dash-Text-Weak: #94a3b8;
                --Dash-Text-Disabled: #64748b;
                --Dash-Stroke-Weak: rgba(255, 255, 255, 0.14);
                --Dash-Stroke-Strong: rgba(255, 255, 255, 0.28);
            }
            body {
                background-color: #0b1120 !important;
                color: #e2e8f0;
            }
            .card {
                background-color: #131c31 !important;
                border: 1px solid rgba(255, 255, 255, 0.08) !important;
            }
            .card-header {
                background-color: #18233d !important;
                border-bottom: 1px solid rgba(255, 255, 255, 0.08) !important;
            }
            .dash-table-container .dash-spreadsheet-container .dash-spreadsheet-inner td.focused {
                background-color: rgba(0, 212, 255, 0.14) !important;
                outline: 1px solid #00d4ff !important;
            }
            .dash-table-container .dash-spreadsheet-container .dash-spreadsheet-inner input[type="checkbox"] {
                accent-color: #00d4ff;
                cursor: pointer;
            }
            .criteria-filter-panel .dash-slider-wrapper {
                gap: 6px;
            }
            .criteria-filter-panel input[type="number"] {
                font-size: 11px !important;
                padding: 2px 4px !important;
                width: 66px !important;
                text-align: center;
                background-color: #1e293b !important;
                color: #f1f5f9 !important;
                border: 1px solid rgba(255, 255, 255, 0.16) !important;
                border-radius: 4px;
            }
        </style>
    </head>
    <body>
        {%app_entry%}
        <footer>
            {%config%}
            {%scripts%}
            {%renderer%}
        </footer>
    </body>
</html>"""

    app.layout = dbc.Container([
        dcc.Store(id="screened-store", data=all_names),
        dcc.Store(id="pinned-store", data=initial_pinned),

        # 1. Top Control Bar
        dbc.Card(
            dbc.CardBody([
                dbc.Row([
                    dbc.Col([
                        html.Div([
                            html.H4("Airfoil Analyzer", className="mb-0 me-3 fw-bold"),
                            html.Div(_build_status_badges(len(all_names), len(all_names), len(initial_pinned)), id="status-badges"),
                        ], className="d-flex align-items-center flex-wrap gap-1"),
                    ], lg=5, className="mb-2 mb-lg-0"),
                    dbc.Col([
                        dbc.ButtonGroup([
                            dbc.Button("Pareto Front", id="btn-pin-pareto", size="sm", color="danger", outline=True),
                            dbc.Button("Top 5 Cl_max", id="btn-pin-clmax", size="sm", color="info", outline=True),
                            dbc.Button("Top 5 L/D", id="btn-pin-ld", size="sm", color="info", outline=True),
                            dbc.Button("Top 5 Endurance", id="btn-pin-endurance", size="sm", color="info", outline=True),
                            dbc.Button("Clear", id="btn-clear-pinned", size="sm", color="secondary", outline=True),
                        ], className="flex-wrap"),
                    ], lg=7, className="d-flex justify-content-lg-end align-items-center"),
                ], className="align-items-center g-2"),
                dbc.Row([
                    dbc.Col([
                        html.Label("Pinned Airfoils (focus curves & geometry):", className="small text-muted mb-1"),
                        dcc.Dropdown(
                            id="pinned-dropdown",
                            options=dropdown_options,
                            value=initial_pinned,
                            multi=True,
                            placeholder="Search or select airfoils to compare...",
                        ),
                    ], width=12),
                ], className="mt-2"),
            ], className="py-2 px-3"),
            className="mb-3 mt-2 shadow-sm",
        ),

        # 2. Multi-Objective Screening Card (Parallel Coordinates + Criteria Filters)
        dbc.Card([
            dbc.CardHeader([
                dbc.Row([
                    dbc.Col([
                        html.Span("Multi-Objective Screening", className="fw-semibold me-2"),
                        html.Span("Use the criteria filters on the right to screen candidates across the dashboard", className="text-muted small d-none d-md-inline"),
                    ], md=7, className="d-flex align-items-center"),
                    dbc.Col([
                        html.Div([
                            html.Span("Color:", className="small text-muted me-1"),
                            dbc.Select(
                                id="parcoords-color",
                                options=parcoords_color_options,
                                value="ld_max",
                                size="sm",
                                style={"width": "170px"},
                                className="me-2",
                            ),
                            dbc.Button("Pin Screened", id="btn-pin-screened", size="sm", color="success", outline=True, className="me-1"),
                            dbc.Button("Hide", id="btn-toggle-parcoords", size="sm", color="secondary", outline=True),
                        ], className="d-flex align-items-center justify-content-md-end flex-wrap gap-1"),
                    ], md=5),
                ], className="align-items-center"),
            ], className="py-2 px-3"),
            dbc.Collapse(
                dbc.CardBody([
                    dbc.Row([
                        dbc.Col([
                            dcc.Graph(
                                id="plot-parcoords",
                                figure=_make_parcoords_fig(records, "ld_max", filter_specs),
                                config=PARCOORDS_PLOT_CONFIG,
                            ),
                        ], lg=7),
                        dbc.Col([
                            html.Div([
                                html.Div([
                                    html.Div([
                                        html.Span("Criteria Filters", className="fw-semibold small me-2"),
                                        dbc.Badge(
                                            f"{len(records)} / {len(records)} matching",
                                            id="filter-match-badge",
                                            color="primary",
                                        ),
                                    ], className="d-flex align-items-center"),
                                    dbc.Button(
                                        "Reset All",
                                        id="btn-reset-filters",
                                        size="sm",
                                        color="warning",
                                        outline=True,
                                    ),
                                ], className="d-flex align-items-center justify-content-between pb-2 mb-2", style={"borderBottom": "1px solid rgba(255,255,255,0.08)"}),
                                *(
                                    html.Div([
                                        html.Span(
                                            f"{spec['label']} {spec['hint']}".strip(),
                                            id={"type": "filter-label", "index": spec["key"]},
                                            className="small fw-semibold",
                                            style={**FILTER_LABEL_STYLE, "color": "#cbd5e1"},
                                        ),
                                        html.Div(
                                            dcc.RangeSlider(
                                                id={"type": "filter-slider", "index": spec["key"]},
                                                min=spec["min"],
                                                max=spec["max"],
                                                step=spec["step"],
                                                value=[spec["min"], spec["max"]],
                                                marks=None,
                                                allowCross=False,
                                                allow_direct_input=True,
                                                updatemode="mouseup",
                                                tooltip={"placement": "bottom", "always_visible": False},
                                            ),
                                            style={"flex": "1", "minWidth": "0"},
                                        ),
                                    ], className="d-flex align-items-center gap-2 py-1")
                                    for spec in filter_specs
                                ),
                            ], className="criteria-filter-panel p-2 rounded", style={"backgroundColor": "#0f172a", "border": "1px solid rgba(255,255,255,0.08)"}),
                        ], lg=5),
                    ], className="g-3 align-items-center"),
                ], className="py-2 px-3"),
                id="parcoords-collapse",
                is_open=True,
            ),
        ], className="mb-3 shadow-sm"),

        # 3. Pareto Explorer + Sortable Summary Table
        dbc.Row([
            dbc.Col([
                dbc.Card([
                    dbc.CardHeader([
                        html.Span("Pareto Explorer: Lift vs. Efficiency", className="fw-semibold me-2"),
                        html.Span("Click a point to toggle pin, or box/lasso-select a group", className="text-muted small"),
                    ], className="py-2 px-3 d-flex align-items-center justify-content-between flex-wrap"),
                    dbc.CardBody([
                        dcc.Graph(
                            id="plot-pareto",
                            figure=_make_pareto_fig(records, set(all_names), initial_pinned),
                            config=PARETO_PLOT_CONFIG,
                        ),
                    ], className="p-2"),
                ], className="h-100 shadow-sm"),
            ], lg=6, className="mb-3"),

            dbc.Col([
                dbc.Card([
                    dbc.CardHeader([
                        html.Span("Screened Airfoils & KPIs", className="fw-semibold me-2"),
                        html.Span("Click column headers to sort; check rows to pin", className="text-muted small"),
                    ], className="py-2 px-3 d-flex align-items-center justify-content-between flex-wrap"),
                    dbc.CardBody([
                        dash_table.DataTable(
                            id="airfoil-table",
                            columns=table_columns,
                            data=initial_table_rows,
                            row_selectable="multi",
                            selected_rows=initial_selected_rows,
                            selected_row_ids=initial_pinned,
                            sort_action="native",
                            fixed_rows={"headers": True},
                            style_table={"height": "485px", "overflowY": "auto", "overflowX": "auto"},
                            style_header={
                                "backgroundColor": "#1e293b",
                                "color": "#f8fafc",
                                "fontWeight": "600",
                                "fontSize": "12px",
                                "border": "1px solid rgba(255,255,255,0.08)",
                                "textAlign": "center",
                            },
                            style_cell={
                                "backgroundColor": "#0f172a",
                                "color": "#e2e8f0",
                                "fontSize": "12px",
                                "padding": "6px 8px",
                                "border": "1px solid rgba(255,255,255,0.06)",
                                "textAlign": "right",
                                "minWidth": "62px",
                            },
                            style_cell_conditional=[
                                {"if": {"column_id": "display_name"}, "textAlign": "left", "fontWeight": "600", "minWidth": "88px"},
                                {"if": {"column_id": "pareto"}, "textAlign": "center", "color": "#fbbf24", "minWidth": "38px"},
                            ],
                            style_data_conditional=initial_style_conditional,
                        ),
                    ], className="p-2"),
                ], className="h-100 shadow-sm"),
            ], lg=6, className="mb-3"),
        ], className="g-3"),

        # 4. Unified Side-by-Side Geometry & Aerodynamic Comparison
        dbc.Card([
            dbc.CardHeader([
                html.Span("Geometry & Aerodynamic Comparison", className="fw-semibold me-2"),
                html.Span("Overlaid profiles and polars for pinned airfoils", className="text-muted small d-none d-md-inline"),
            ], className="py-2 px-3 d-flex align-items-center"),
            dbc.CardBody([
                dbc.Row([
                    dbc.Col([
                        dcc.Graph(
                            id="plot-geometry",
                            figure=_make_geometry_fig(all_airfoils, initial_pinned),
                            config=PLOT_CONFIG,
                        ),
                    ], lg=4),
                    dbc.Col([
                        dcc.Graph(
                            id="plot-alpha-polars",
                            figure=_make_alpha_polars_fig(all_airfoils, initial_pinned),
                            config=PLOT_CONFIG,
                        ),
                    ], lg=5),
                    dbc.Col([
                        dcc.Graph(
                            id="plot-drag-polar",
                            figure=_make_drag_polar_fig(all_airfoils, initial_pinned),
                            config=PLOT_CONFIG,
                        ),
                    ], lg=3),
                ], className="g-2 align-items-start"),
            ], className="p-2"),
            dbc.CardFooter(
                html.Div(
                    _build_shared_legend(initial_pinned, records_by_name),
                    id="comparison-legend",
                    className="d-flex flex-wrap justify-content-center align-items-center gap-3 py-1",
                ),
                className="py-2 px-3",
                style={"backgroundColor": "#18233d", "borderTop": "1px solid rgba(255,255,255,0.08)"},
            ),
        ], className="mb-4 shadow-sm"),
    ], fluid=True, className="px-3")

    # Callback 1: Collapse/expand screening card
    @app.callback(
        Output("parcoords-collapse", "is_open"),
        Output("btn-toggle-parcoords", "children"),
        Input("btn-toggle-parcoords", "n_clicks"),
        State("parcoords-collapse", "is_open"),
        prevent_initial_call=True,
    )
    def toggle_parcoords_collapse(_n_clicks, is_open):
        new_open = not is_open
        return new_open, ("Hide" if new_open else "Show")

    # Callback 2: Multi-objective screening via Criteria Filters panel
    @app.callback(
        Output("screened-store", "data"),
        Output("plot-parcoords", "figure"),
        Output({"type": "filter-slider", "index": ALL}, "value"),
        Output({"type": "filter-label", "index": ALL}, "style"),
        Output("filter-match-badge", "children"),
        Output("filter-match-badge", "color"),
        Input({"type": "filter-slider", "index": ALL}, "value"),
        Input("btn-reset-filters", "n_clicks"),
        Input("parcoords-color", "value"),
        prevent_initial_call=True,
    )
    def update_screening(slider_values, _reset_clicks, color_key):
        trigger = ctx.triggered_id
        active_ranges = {}

        if trigger == "btn-reset-filters":
            slider_outs = [[s["min"], s["max"]] for s in filter_specs]
        else:
            for spec, val in zip(filter_specs, slider_values or []):
                if isinstance(val, (list, tuple)) and len(val) == 2 and val[0] is not None and val[1] is not None:
                    lo, hi = sorted((float(val[0]), float(val[1])))
                    if lo > spec["min"] + 1e-9 or hi < spec["max"] - 1e-9:
                        active_ranges[spec["key"]] = [lo, hi]
            slider_outs = [no_update] * len(filter_specs)

        screened = apply_criteria_filter(records, active_ranges)
        fig_out = _make_parcoords_fig(records, color_key, filter_specs, active_ranges=active_ranges)
        label_styles = [
            {**FILTER_LABEL_STYLE, "color": "#38bdf8" if s["key"] in active_ranges else "#cbd5e1"}
            for s in filter_specs
        ]
        badge_text = f"{len(screened)} / {len(records)} matching"
        badge_color = "danger" if len(screened) == 0 else ("info" if active_ranges else "primary")
        return screened, fig_out, slider_outs, label_styles, badge_text, badge_color

    # Callback 3: Single source of truth for pinned airfoils, dropdown, and table
    @app.callback(
        Output("pinned-store", "data"),
        Output("pinned-dropdown", "value"),
        Output("pinned-dropdown", "options"),
        Output("airfoil-table", "data"),
        Output("airfoil-table", "selected_rows"),
        Output("airfoil-table", "selected_row_ids"),
        Output("airfoil-table", "style_data_conditional"),
        Output("status-badges", "children"),
        Input("btn-pin-pareto", "n_clicks"),
        Input("btn-pin-clmax", "n_clicks"),
        Input("btn-pin-ld", "n_clicks"),
        Input("btn-pin-endurance", "n_clicks"),
        Input("btn-pin-screened", "n_clicks"),
        Input("btn-clear-pinned", "n_clicks"),
        Input("plot-pareto", "clickData"),
        Input("plot-pareto", "selectedData"),
        Input("pinned-dropdown", "value"),
        Input("airfoil-table", "selected_row_ids"),
        Input("screened-store", "data"),
        State("pinned-store", "data"),
        prevent_initial_call=True,
    )
    def sync_selection(
        _n_pareto, _n_clmax, _n_ld, _n_endurance, _n_screened, _n_clear,
        click_data, selected_data, dropdown_val, table_row_ids,
        screened_names, current_pinned,
    ):
        trigger = ctx.triggered_id
        screened_list = list(screened_names or [])
        screened_set = set(screened_list)
        screened_recs = [r for r in records if r["name"] in screened_set]
        pareto_recs = compute_pareto(screened_recs)
        pareto_set = {r["name"] for r in pareto_recs}

        current_pinned = [n for n in (current_pinned or []) if n in all_airfoils]
        new_pinned = list(current_pinned)

        if trigger == "screened-store":
            filtered = [n for n in current_pinned if n in screened_set]
            if not filtered and current_pinned and screened_recs:
                new_pinned = [r["name"] for r in sorted(pareto_recs, key=lambda r: r["cl_max"], reverse=True)[:6]]
            else:
                new_pinned = filtered
        elif trigger == "btn-pin-pareto":
            new_pinned = [r["name"] for r in sorted(pareto_recs, key=lambda r: r["cl_max"], reverse=True)]
        elif trigger == "btn-pin-clmax":
            new_pinned = [r["name"] for r in sorted(screened_recs, key=lambda r: r["cl_max"], reverse=True)[:5]]
        elif trigger == "btn-pin-ld":
            new_pinned = [r["name"] for r in sorted(screened_recs, key=lambda r: r["ld_max"], reverse=True)[:5]]
        elif trigger == "btn-pin-endurance":
            new_pinned = [r["name"] for r in sorted(screened_recs, key=lambda r: r["endurance_max"], reverse=True)[:5]]
        elif trigger == "btn-pin-screened":
            new_pinned = screened_list[:8]
        elif trigger == "btn-clear-pinned":
            new_pinned = []
        elif trigger == "plot-pareto":
            prop = ctx.triggered[0]["prop_id"] if ctx.triggered else ""
            if prop.endswith(".clickData"):
                pts = (click_data or {}).get("points") or []
                name = _extract_point_name(pts[0]) if pts else None
                if not name or name not in screened_set:
                    return (no_update,) * 8
                if name in new_pinned:
                    new_pinned = [n for n in new_pinned if n != name]
                else:
                    new_pinned.append(name)
            elif prop.endswith(".selectedData"):
                pts = (selected_data or {}).get("points") or []
                if not pts:
                    return (no_update,) * 8
                picked = []
                for pt in pts:
                    name = _extract_point_name(pt)
                    if name and name in screened_set and name not in picked:
                        picked.append(name)
                if not picked:
                    return (no_update,) * 8
                new_pinned = picked[:12]
        elif trigger in ("pinned-dropdown", "airfoil-table"):
            raw_vals = dropdown_val if trigger == "pinned-dropdown" else table_row_ids
            candidate = list(dict.fromkeys(n for n in (raw_vals or []) if n in screened_set))
            if candidate == current_pinned:
                return (no_update,) * 8
            new_pinned = candidate

        new_pinned = list(dict.fromkeys(n for n in new_pinned if n in screened_set))
        table_rows = build_table_rows(records, screened_set, pareto_set)
        new_pinned_set = set(new_pinned)
        selected_rows = [i for i, row in enumerate(table_rows) if row["id"] in new_pinned_set]
        style_cond = _build_pinned_row_styles(new_pinned)
        dd_opts = _build_dropdown_options(screened_recs)
        badges = _build_status_badges(len(screened_recs), len(records), len(new_pinned))

        return (
            new_pinned,
            new_pinned,
            dd_opts,
            table_rows,
            selected_rows,
            new_pinned,
            style_cond,
            badges,
        )

    # Callback 4: Update Pareto scatter
    @app.callback(
        Output("plot-pareto", "figure"),
        Input("screened-store", "data"),
        Input("pinned-store", "data"),
        prevent_initial_call=True,
    )
    def update_pareto_plot(screened_names, pinned_names):
        return _make_pareto_fig(records, set(screened_names or []), list(pinned_names or []))

    # Callback 5: Update side-by-side comparison panels and shared legend
    @app.callback(
        Output("plot-geometry", "figure"),
        Output("plot-alpha-polars", "figure"),
        Output("plot-drag-polar", "figure"),
        Output("comparison-legend", "children"),
        Input("pinned-store", "data"),
        prevent_initial_call=True,
    )
    def update_comparison_panels(pinned_names):
        pinned = list(pinned_names or [])
        return (
            _make_geometry_fig(all_airfoils, pinned),
            _make_alpha_polars_fig(all_airfoils, pinned),
            _make_drag_polar_fig(all_airfoils, pinned),
            _build_shared_legend(pinned, records_by_name),
        )

    return app

if __name__ == "__main__":
    create_app().run(debug=False)