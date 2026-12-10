"""Step 3: discovery-first figures and dashboard.

Day overview (small multiples / overlay / signal map) is the entry point; the
per-measurement 4-panel figure remains available as a processing audit drill-down.

Run: python analysis/src/03_figures.py
"""
from __future__ import annotations

import contextlib
import csv
import html
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DASH = {"-": "solid", "--": "dash", ":": "dot"}
BADGE = {"norm": "norm = bkg-subtracted + power-normalised",
         "sub": "sub = bkg-subtracted (power unusable)",
         "raw": "raw = no usable background (no subtraction)"}


# --------------------------------------------------------------------- basics
def series(df: pd.DataFrame, quantity: str, box: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    d = df[(df["quantity"] == quantity) & (df["box"] == box)].sort_values("wavelength")
    return (d["wavelength"].to_numpy(dtype=float),
            d["value"].to_numpy(dtype=float),
            d["sd"].fillna(np.nan).to_numpy(dtype=float))


def read_measurement(p: dict, mid: str) -> dict:
    df = pd.read_csv(p["spectra"] / f"{mid}.csv")
    boxes = sorted(int(b) for b in df.loc[df["box"] > 0, "box"].unique())
    labels = {int(b): str(df[(df["box"] == b) & (df["quantity"] == "raw")]["label"].iloc[0])
              for b in boxes}
    data = {"df": df, "boxes": boxes, "labels": labels,
            "w": series(df, "raw", boxes[0])[0]}
    for q in ("raw", "subtracted", "normalized"):
        data[q] = {b: series(df, q, b) for b in boxes}
    data["power"] = series(df, "power", 0)
    return data


def read_log(p: dict) -> dict[str, dict]:
    with p["processing_log"].open(encoding="utf-8", newline="") as fh:
        return {r["id"]: r for r in csv.DictReader(fh)}


def best_quantity(log: dict) -> str:
    """Best available processing level: norm > sub > raw."""
    if log["bg_status"] == "ok":
        return "normalized" if log["power_valid"] in (True, "True") else "subtracted"
    return "raw"


def badge(log: dict) -> str:
    q = best_quantity(log)
    return {"normalized": "norm", "subtracted": "sub", "raw": "raw"}[q]


def background_box(log: dict) -> int | None:
    return int(log["bg_box"]) if str(log["bg_box"]).strip() else None


def style_gate(label: str, index: int, rules: list[dict], palette: list[str]) -> dict:
    is_bkg = label.lower() in ("bkg", "background")
    return {
        "color": C.colour_for(label, index, rules, palette),
        "linestyle": "--" if is_bkg else "-",
        "marker": "o" if is_bkg else None,
    }


def palette_and_style(cfg: dict):
    """Use the installed skill when available; otherwise a self-contained fallback."""
    root = Path(cfg["paths"]["skill_root"])
    if root.exists():
        sys.path[:0] = [str(root / "scripts"), str(root / "assets")]
    try:
        from style_presets import style_context
        from color_palettes import get_palette
        return style_context, get_palette(cfg["figures"]["palette"])
    except ImportError:
        @contextlib.contextmanager
        def style_context(_name, *_args, **_kwargs):
            with plt.rc_context({
                "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                "legend.fontsize": 8, "axes.spines.top": False,
                "axes.spines.right": False,
            }):
                yield
        return style_context, ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#000000"]


def export_figure(fig, target: Path, cfg: dict, prov: dict) -> None:
    """Export via the skill helper when present; otherwise plain Matplotlib."""
    try:
        from figure_export import export_figure as skill_export
    except ImportError:
        for fmt in ("pdf", "png"):
            fig.savefig(f"{target}.{fmt}", dpi=cfg["figures"]["dpi"],
                        facecolor="white", bbox_inches=None)
        (Path(f"{target}.export.json")).write_text(
            json.dumps({"provenance": prov, "formats": ["pdf", "png"],
                        "notice": "fallback export without the visualization skill"},
                       indent=2, ensure_ascii=False), encoding="utf-8")
        return
    skill_export(fig, target, formats=["pdf", "png"], dpi=cfg["figures"]["dpi"],
                 bbox_inches=None, overwrite=True, mkdir=True,
                 provenance=prov, write_manifest=True)


def provenance(p: dict, cfg: dict, mid: str | None = None) -> dict:
    prov = {
        "raw_data": str(p["root"]),
        "transformations": [
            "mean across individually stored scans (NaN-aware)",
            "background subtraction when a unique flat low-level gate is detected",
            "power normalisation S/(P/median(P)) only for valid laser-power traces",
        ],
        "uncertainty": "SD across scans; n reported per measurement in processing_log.csv",
        "missing_data": "NaN retained as gaps; no interpolation or imputation",
        "species_labels": str(p["species_map"]),
        "thresholds": cfg["background"],
        "discovery": cfg.get("discovery", {}),
    }
    if mid:
        prov["measurement"] = mid
    return prov


# ------------------------------------------------------------------ discovery
def prominent_peaks(w: np.ndarray, v: np.ndarray, cfg: dict) -> list[dict]:
    """Exploratory peak screen: height above (median + k*MAD), no smoothing."""
    cfg = cfg.get("discovery", cfg)
    ok = np.isfinite(w) & np.isfinite(v)
    if ok.sum() < 10:
        return []
    w, v = w[ok], v[ok]
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    if mad <= 0:
        return []
    step = float(np.median(np.diff(w))) if len(w) > 1 else 1.0
    threshold = med + cfg["peak_sigma"] * mad
    clean = np.where(np.isfinite(v), v, -np.inf)
    distance = max(1, int(round(cfg["peak_min_distance_nm"] / step)))
    try:
        from scipy.signal import find_peaks
        locs, _ = find_peaks(clean, height=threshold, distance=distance)
    except Exception:
        locs = [i for i in range(1, len(clean) - 1)
                if clean[i] >= clean[i - 1] and clean[i] >= clean[i + 1]
                and clean[i] > threshold]
        locs = [i for i in locs if not any(abs(i - j) < distance for j in locs[:locs.index(i)])]
    half = int(round(cfg["peak_integration_nm"] / step))
    peaks = []
    for i in locs:
        lo, hi = max(0, i - half), min(len(v), i + half + 1)
        area = float(max(0.0, np.nansum(clean[lo:hi] - med) * step))
        peaks.append({"wavelength": float(w[i]), "height": float(clean[i] - med), "area": area})
    return sorted(peaks, key=lambda d: -d["height"])


def excess_map(p: dict, cfg: dict, day: str, mids: list[str], data: dict, log: dict) -> dict:
    """Common-wavelength binned map of robust signal excess for one day."""
    binw = cfg["discovery"]["heatmap_bin_nm"]
    traces = []
    for mid in mids:
        d, l = data[mid], log[mid]
        q, bg = best_quantity(l), background_box(l)
        for b in d["boxes"]:
            if q != "raw" and b == bg:
                continue
            w, v, _ = d[q][b]
            ok = np.isfinite(w) & np.isfinite(v)
            if ok.sum() < 5:
                continue
            w, v = w[ok], v[ok]
            med = float(np.median(v)); mad = float(np.median(np.abs(v - med)))
            exc = np.divide(v - med, mad, out=np.full_like(v, np.nan), where=mad > 0)
            traces.append((mid, b, w, exc))
    if not traces:
        return {"z": np.full((len(mids), 1), np.nan), "edges": np.array([0.0, 1.0]),
                "labels": [m[4:] for m in mids]}
    wmin = min(t[2].min() for t in traces)
    wmax = max(t[2].max() for t in traces)
    edges = np.arange(wmin, wmax + binw, binw)
    if edges[-1] < wmax:
        edges = np.append(edges, edges[-1] + binw)
    z = np.full((len(mids), len(edges) - 1), np.nan)
    for row, mid in enumerate(mids):
        for _, _, w, exc in (t for t in traces if t[0] == mid):
            idx = np.clip(np.digitize(w, edges) - 1, 0, len(edges) - 2)
            for j, val in zip(idx, exc):
                z[row, j] = np.fmax(z[row, j], val)
    return {"z": z, "edges": edges, "labels": [m.split("_", 1)[1] for m in mids]}


# ---------------------------------------------------------- static matplotlib
def plot_panel(ax, data: dict, quantity: str, log: dict, rules: list[dict], palette: list[str],
               title: str, show_sd: bool = True) -> None:
    n_scans = int(log["n_scans"])
    bg = background_box(log)
    for idx, b in enumerate(data["boxes"], 1):
        if quantity != "raw" and b == bg:
            continue
        w, v, sd = data[quantity][b]
        st = style_gate(data["labels"][b], idx, rules, palette)
        ax.plot(w, v, lw=1.0, markersize=2.5, label=f"{data['labels'][b]} (box {b})", **st)
        if show_sd and n_scans > 1 and np.isfinite(sd).any():
            ax.fill_between(w, v - sd, v + sd, color=st["color"], alpha=0.16, lw=0)
    ax.set(title=title, xlabel="Wavelength (nm)")
    ax.grid(True, color="#E4E7EB", lw=0.6, ls=":")
    ax.set_axisbelow(True)
    ax.minorticks_on()


def measurement_figure(p: dict, cfg: dict, mid: str, data: dict, log: dict,
                       rules: list[dict], palette: list[str]) -> None:
    fig, axs = plt.subplots(2, 2, figsize=(cfg["figures"]["width_mm"] / 25.4,
                                           cfg["figures"]["width_mm"] / 25.4 * 0.85),
                            layout="constrained", sharex=True)
    bg_note = (f"bkg = box {log['bg_box']}" if log["bg_status"] == "ok"
               else f"no subtraction ({log['bg_status']})")
    pw_note = "power valid" if log["power_valid"] in (True, "True") else "power invalid: not used"
    plot_panel(axs[0, 0], data, "raw", log, rules, palette, "Raw averaged scans")
    plot_panel(axs[0, 1], data, "subtracted", log, rules, palette,
               f"Background-subtracted — {bg_note}")
    w, v, sd = data["power"]
    axs[1, 0].plot(w, v, color="#000000", lw=1.0)
    if np.isfinite(sd).any():
        axs[1, 0].fill_between(w, v - sd, v + sd, color="#000000", alpha=0.14, lw=0)
    axs[1, 0].set(title=f"Laser power — {pw_note}", xlabel="Wavelength (nm)", ylabel="a.u.")
    axs[1, 0].grid(True, color="#E4E7EB", lw=0.6, ls=":")
    axs[1, 0].set_axisbelow(True)
    plot_panel(axs[1, 1], data, "normalized", log, rules, palette, "Normalised to laser power")
    for ax in axs.flat:
        if not any(np.isfinite(line.get_ydata()).any() for line in ax.lines):
            ax.text(0.5, 0.5, "no data (flagged)", transform=ax.transAxes,
                    ha="center", va="center", color="#666666", fontsize=8)
    handles, labels_ = axs[0, 0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels_, loc="outside lower center", ncol=3, fontsize=7, frameon=False)
    fig.suptitle(f"{mid} · {data['labels'][data['boxes'][0]]} · {log['n_scans']} scans · "
                 f"{log['n_points']} points · best: {BADGE[badge(log)]}", fontsize=10)
    try:
        export_figure(fig, p["figures"] / f"measurement_{mid}", cfg,
                      provenance(p, cfg, mid))
    finally:
        plt.close(fig)


def day_figure(p: dict, cfg: dict, day: str, mids: list[str], data: dict[str, dict],
               log: dict, rules: list[dict], palette: list[str]) -> None:
    n = len(mids)
    cols = min(3, n)
    rows = math.ceil(n / cols)
    fig, axs = plt.subplots(rows, cols, figsize=(cfg["figures"]["width_mm"] / 25.4,
                                                max(75.0, 58.0 * rows) / 25.4),
                            layout="constrained", sharex=True, squeeze=False)
    handles: list = []
    for ax, mid in zip(axs.flat, mids):
        d, l = data[mid], log[mid]
        q, bg = best_quantity(l), background_box(l)
        for idx, b in enumerate(d["boxes"], 1):
            if q != "raw" and b == bg:
                continue
            w, v, _ = d[q][b]
            st = style_gate(d["labels"][b], idx, rules, palette)
            line, = ax.plot(w, v, lw=0.9, markersize=2.5,
                            label=f"{d['labels'][b]} (box {b})", **st)
            if mid == mids[0]:
                handles.append(line)
        finite = [np.isfinite(d[q][b][1]).any() for b in d["boxes"]
                  if not (q != "raw" and b == bg)]
        vals = np.concatenate([d[q][b][1][np.isfinite(d[q][b][1])] for b in d["boxes"]
                               if not (q != "raw" and b == bg)]) if finite else np.array([0.0])
        if vals.size:
            lo, hi = float(vals.min()), float(vals.max())
            ax.text(0.02, 0.93, f"y: {lo:.2g}…{hi:.2g}", transform=ax.transAxes,
                    fontsize=6, color="#555555")
        short = [v.replace("gate ", "t").replace(" us", "") for v in d["labels"].values()]
        labeltxt = "/".join(short)
        labeltxt = labeltxt if len(labeltxt) <= 30 else labeltxt[:28] + "..."
        ax.set_title(f"{d['df']['time'].iloc[0]} · {labeltxt} · {badge(l)}", fontsize=7, loc="left")
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    fig.suptitle(f"Day {day} — {n} measurements, best available processing\n"
                 "Independent y-scales: compare shapes, not heights", fontsize=10)
    for ax in axs[-1]:
        ax.set_xlabel("Wavelength (nm)")
    fig.supylabel("Signal (a.u.)")
    if handles:
        axs[0, 0].legend(handles, [h.get_label() for h in handles],
                         loc="lower left", fontsize=5, frameon=True, framealpha=0.85)
    try:
        export_figure(fig, p["figures"] / f"day_{day}", cfg, provenance(p, cfg))
    finally:
        plt.close(fig)


def signalmap_figure(p: dict, cfg: dict, day: str, mids: list[str], data: dict, log: dict) -> None:
    smap = excess_map(p, cfg, day, mids, data, log)
    z, edges = smap["z"], smap["edges"]
    centers = (edges[:-1] + edges[1:]) / 2
    if len(centers) == 1:
        centers = np.array([centers[0] - (edges[1] - edges[0]) / 2,
                            centers[0] + (edges[1] - edges[0]) / 2])
    fig, ax = plt.subplots(figsize=(cfg["figures"]["width_mm"] / 25.4,
                                    max(70.0, 22.0 * len(mids)) / 25.4), layout="constrained")
    cmap = plt.get_cmap("cividis").copy()
    cmap.set_bad("#FAFAFA")
    finite = z[np.isfinite(z)]
    vmax = float(np.percentile(finite, 95)) if finite.size else 1.0
    im = ax.imshow(z, origin="upper", aspect="auto", cmap=cmap, vmin=0, vmax=vmax,
                   extent=[centers[0], centers[-1], len(mids) - 0.5, -0.5])
    ax.set_yticks(range(len(mids)), smap["labels"])
    ax.set(xlabel="Wavelength (nm)", title=f"Day {day} — signal map (robust excess)")
    cb = fig.colorbar(im, ax=ax, label="(S − median) / MAD (p95-saturated)", shrink=0.8)
    cb.outline.set_visible(False)
    ax.grid(False)
    try:
        export_figure(fig, p["figures"] / f"signalmap_{day}", cfg, provenance(p, cfg))
    finally:
        plt.close(fig)


def campaign_figure(p: dict, cfg: dict, manifest: list[dict]) -> None:
    days = sorted({r["day"] for r in manifest})
    counts = [sum(r["day"] == d for r in manifest) for d in days]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(cfg["figures"]["width_mm"] / 25.4, 100 / 25.4),
                                   layout="constrained", gridspec_kw={"height_ratios": [1, 2]})
    color = "#0072B2"
    ax1.bar(range(len(days)), counts, color=color)
    ax1.set(ylabel="measurements", title="Campaign overview")
    ax1.set_xticks(range(len(days)), days, rotation=60, ha="right", fontsize=7)
    for i, c in enumerate(counts):
        ax1.text(i, c + 0.15, str(c), ha="center", fontsize=7)
    for i, d in enumerate(days):
        for r in (r for r in manifest if r["day"] == d):
            c = "#009E73" if r["dataset"] == "CNN_H2O" else color
            ax2.hlines(i, float(r["lambda_min"]), float(r["lambda_max"]), color=c, lw=2, alpha=0.8)
    ax2.set(yticks=range(len(days)), yticklabels=days, xlabel="Wavelength (nm)",
            title="Wavelength coverage per measurement (green = CNN_H2O)")
    ax2.grid(True, color="#E4E7EB", lw=0.6, ls=":")
    ax2.set_axisbelow(True)
    try:
        export_figure(fig, p["figures"] / "campaign_index", cfg, provenance(p, cfg))
    finally:
        plt.close(fig)


# ------------------------------------------------------------------ dashboard
def build_dashboard(p: dict, cfg: dict, manifest: list[dict], data: dict[str, dict],
                    log: dict, rules: list[dict], palette: list[str]) -> None:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    rows = [r for r in manifest if r["id"] in data]
    by_day: dict[str, list[str]] = {}
    for r in rows:
        by_day.setdefault(r["day"], []).append(r["id"])
    days = sorted(by_day)
    all_mids = [mid for d in days for mid in by_day[d]]
    mid_index = {mid: i for i, mid in enumerate(all_mids)}
    layout = dict(template="plotly_white", font=dict(size=10, color="#222222"),
                  paper_bgcolor="white", plot_bgcolor="white", autosize=True,
                  margin=dict(l=46, r=10, t=18, b=30), hoverlabel=dict(font_size=10))
    no_modebar = {"displayModeBar": False, "responsive": True}

    # ---- campaign strip
    ov = go.Figure()
    for day in days:
        ov.add_trace(go.Bar(x=[day], y=[len(by_day[day])], name=day, showlegend=False,
                            marker_color="#0072B2"))
    ov.update_layout(**{**layout, "margin": dict(l=32, r=6, t=6, b=22),
                        "font": dict(size=9, color="#222222"), "autosize": False},
                     height=165, showlegend=False, width=360)
    ov.update_xaxes(tickangle=-45, tickfont=dict(size=8), gridcolor="#E4E7EB",
                    showgrid=False)
    ov.update_yaxes(title_text="n", gridcolor="#E4E7EB", zeroline=False,
                    tickfont=dict(size=8))

    # ---- measurement audit drill-down (existing four panels, cleaned)
    titles = ["Raw averaged scans (a.u.)", "Background-subtracted (a.u.)",
              "Laser power (a.u.)", "Power-normalised (a.u.)"]
    detail = make_subplots(rows=4, cols=1, shared_xaxes=True, vertical_spacing=0.025,
                           subplot_titles=titles, row_heights=[0.28, 0.28, 0.16, 0.28])
    buttons = []
    partial = []
    for mid in all_mids:
        d, l = data[mid], log[mid]
        vis = []
        for idx, b in enumerate(d["boxes"], 1):
            st = style_gate(d["labels"][b], idx, rules, palette)
            name = f"{d['labels'][b]} (box {b})"
            for q, row in (("raw", 1), ("subtracted", 2), ("normalized", 4)):
                w, v, sd = d[q][b]
                detail.add_trace(go.Scattergl(
                    x=w, y=v, mode="lines", name=name, visible=False,
                    line=dict(color=st["color"], dash=DASH[st["linestyle"]], width=1.3),
                    hovertemplate="%{x:.2f} nm<br>%{y:.4g}<extra>" + name + "</extra>"),
                    row=row, col=1)
                vis.append(True)
        w, v, sd = d["power"]
        detail.add_trace(go.Scattergl(x=w, y=v, mode="lines", name="laser power", visible=False,
                                      line=dict(color="#000000", width=1.1)), row=3, col=1)
        vis.append(True)
        partial.append(vis)
        buttons.append({
            "label": f"{mid[:6]} · {mid[7:]} · {d['df']['time'].iloc[0]} · {badge(l)}",
            "method": "update",
            "args": [{"visible": vis}, {"title.text":
                     f"{mid} — {', '.join(d['labels'].values())} — {l['n_scans']} scans — "
                     f"bkg: {l['bg_status']} — power: "
                     f"{'valid' if l['power_valid'] in (True, 'True') else 'invalid'}"}]})
    n_total = sum(len(v) for v in partial)
    vis_arrays, offset = [], 0
    for vis in partial:
        full = [False] * n_total
        full[offset:offset + len(vis)] = [True] * len(vis)
        vis_arrays.append(full)
        offset += len(vis)
    for b, vis in zip(buttons, vis_arrays):
        b["args"][0]["visible"] = vis
    for i, trace in enumerate(detail.data):
        trace.visible = vis_arrays[0][i]
    detail.update_layout(**{**layout, "margin": dict(r=20, t=12, l=52, b=30)},
                         height=820, hovermode="x unified",
                         legend=dict(orientation="h", yanchor="bottom", y=1.01, x=0))
    detail.update_xaxes(title_text="Wavelength (nm)", row=4, col=1)
    detail.update_yaxes(title_text="a.u.", row=1, col=1)
    detail.update_yaxes(gridcolor="#E4E7EB", zeroline=False)

    # ---- per-day discovery figures
    day_sections = []
    overlay_states = {}
    for day in days:
        mids = by_day[day]
        n = len(mids)
        mids = sorted(mids, key=lambda m: m.split("_", 1)[1])
        processed = [m for m in mids if badge(log[m]) != "raw"]
        raws = [m for m in mids if badge(log[m]) == "raw"]

        def card_html(mid: str, is_raw: bool = False) -> str:
            d, l = data[mid], log[mid]
            q, bg = best_quantity(l), background_box(l)
            fig = go.Figure()
            xs, ymax = [], -np.inf
            for idx, b in enumerate(d["boxes"], 1):
                if q != "raw" and b == bg:
                    continue
                w, v, sd = d[q][b]
                st = style_gate(d["labels"][b], idx, rules, palette)
                fig.add_trace(go.Scattergl(
                    x=w, y=v, mode="lines", name=d["labels"][b],
                    line=dict(color=st["color"], dash=DASH[st["linestyle"]], width=1.2),
                    hovertemplate="%{x:.2f} nm<br>%{y:.4g}<extra>" +
                                  html.escape(d["labels"][b]) + "</extra>"))
                fin = np.isfinite(w) & np.isfinite(v)
                if fin.any():
                    xs.extend(w[fin])
                    ymax = max(ymax, float(v[fin].max()))
            if xs:
                xlo, xhi = min(xs), max(xs)
                pad = max((xhi - xlo) * 0.01, 1e-6)
                xrange = [xlo - pad, xhi + pad]
            else:
                xrange = [0, 1]
            yhi = ymax * 1.02 if ymax > 0 else 1.0
            yrange = [0.0, yhi]
            fig.update_layout(**{**layout, "margin": dict(l=44, r=8, t=8, b=30)},
                              height=210, showlegend=False)
            fig.update_xaxes(range=xrange, title_text="λ (nm)", tickfont=dict(size=8))
            fig.update_yaxes(range=yrange, gridcolor="#E4E7EB", zeroline=False,
                             tickfont=dict(size=8))
            labels = ", ".join(d["labels"].values())
            head = (f"<div class='card-head'><b>{html.escape(str(d['df']['time'].iloc[0]))}</b>"
                    f"<span class='card-badge'>{badge(l)}</span></div>"
                    f"<div class='card-sub'>{html.escape(labels)}</div>")
            cls = "spec-card raw" if is_raw else "spec-card"
            return (f"<div class='{cls}' onclick='showDetail({mid_index[mid]})' "
                    f"title='Open processing detail for {mid}'>{head}"
                    + fig.to_html(full_html=False, include_plotlyjs=False,
                                  div_id='card_' + mid.replace('_', '_'), config=no_modebar)
                    + "</div>")

        def legend_html(group: list[str]) -> str:
            seen: dict[str, dict] = {}
            for m in group:
                d = data[m]
                for idx, b in enumerate(d["boxes"], 1):
                    if d["labels"][b] not in seen:
                        seen[d["labels"][b]] = style_gate(d["labels"][b], idx, rules, palette)
            items = []
            for label, st in seen.items():
                dash = "dashed" if st["linestyle"] == "--" else "solid"
                items.append(
                    f"<span class='lg'><i style='border-top:2px {dash} {st['color']}'></i>"
                    f"{html.escape(label)}</span>")
            return "<div class='legend-group'>" + "".join(items) + "</div>"

        cards_p = "".join(card_html(m) for m in processed)
        cards_r = "".join(card_html(m, True) for m in raws)
        grid_html = (
            "<div class='mode-panel' data-mode='grid'>"
            + ("<div class='group-caption'>Processed spectra — normalised or background-subtracted</div>"
               + legend_html(processed) + "<div class='card-grid'>" + cards_p + "</div>"
               if processed else "")
            + ("<div class='group-caption'>Raw spectra — no reliable background measured; "
               "not subtracted</div>"
               + legend_html(raws) + "<div class='card-grid raw-grid'>" + cards_r + "</div>"
               if raws else "")
            + "</div>")

        overlay = go.Figure()
        state_flags = {"all": [], "norm": [], "sub": [], "raw": []}
        for mid in mids:
            d, l = data[mid], log[mid]
            q, bg, state = best_quantity(l), background_box(l), badge(l)
            for idx, b in enumerate(d["boxes"], 1):
                if q != "raw" and b == bg:
                    continue
                w, v, sd = d[q][b]
                st = style_gate(d["labels"][b], idx, rules, palette)
                overlay.add_trace(go.Scattergl(
                    x=w, y=v, mode="lines",
                    name=f"{d['df']['time'].iloc[0]} · {d['labels'][b]} · {state}",
                    line=dict(color=st["color"], dash=DASH[st["linestyle"]], width=1.2),
                    hovertemplate=f"{mid} · %{{x:.2f}} nm<br>%{{y:.4g}}<extra>"
                                  f"{d['labels'][b]} · {state}</extra>"))
                for key in ("all", state):
                    state_flags[key].append(True)
                for key in ("norm", "sub", "raw"):
                    if key != state:
                        state_flags[key].append(False)
        overlay_states[day] = state_flags
        overlay.update_layout(**{**layout, "margin": dict(l=50, r=12, t=12, b=35)},
                              height=470,
                              legend=dict(orientation="h", yanchor="bottom", y=1.01, x=0))
        overlay.update_xaxes(title_text="Wavelength (nm)", gridcolor="#E4E7EB")
        overlay.update_yaxes(title_text="best available signal (a.u.)", gridcolor="#E4E7EB",
                             zeroline=False)

        smap = excess_map(p, cfg, day, mids, data, log)
        centers = (smap["edges"][:-1] + smap["edges"][1:]) / 2
        finite = smap["z"][np.isfinite(smap["z"])]
        heat = go.Figure(go.Heatmap(
            x=centers, y=smap["labels"], z=smap["z"], colorscale="Cividis",
            zmin=0, zmax=float(np.percentile(finite, 95)) if finite.size else 1,
            hoverongaps=False, colorbar=dict(title="excess (p95 sat.)")))
        heat.update_layout(**{**layout, "margin": dict(l=55, r=30, t=10, b=35)},
                           height=max(230, 28 * n + 90),
                           xaxis_title="Wavelength (nm)", yaxis_title="measurement (HHMM)")

        peak_rows = []
        for mid in mids:
            d, l = data[mid], log[mid]
            q, bg = best_quantity(l), background_box(l)
            for idx, b in enumerate(d["boxes"], 1):
                if q != "raw" and b == bg:
                    continue
                w, v, sd = d[q][b]
                for pk in prominent_peaks(w, v, cfg)[:3]:
                    peak_rows.append(
                        "<tr><td>" + html.escape(mid.split("_", 1)[1]) + "</td><td>" +
                        html.escape(d["labels"][b]) + f" · {badge(l)}</td><td>{pk['wavelength']:.2f}</td>"
                        f"<td>{pk['height']:.1f}×MAD</td><td>{pk['area']:.3g}</td><td>"
                        f"<button class='jump' onclick='showDetail({mid_index[mid]})'>view</button>"
                        "</td></tr>")
        peak_table = (
            "<table class='peaks'><thead><tr><th>HHMM</th><th>gate · state</th><th>λ (nm)</th>"
            "<th>height</th><th>area (a.u.·nm)</th><th></th></tr></thead><tbody>"
            + "".join(peak_rows) + "</tbody></table>") if peak_rows else "<p>No prominent peaks found.</p>"

        day_sections.append(f"""
<section class="day-block" data-day="{day}" style="display:none">
  {grid_html}
  <div class="mode-panel" data-mode="overlay" style="display:none">
    <div class="section-head"><span class="hint">Overlay — all spectra on a shared axis. Filter by processing state:</span>
      <button class="mini" onclick="setOverlay('{day}','all')">all</button>
      <button class="mini" onclick="setOverlay('{day}','norm')">norm</button>
      <button class="mini" onclick="setOverlay('{day}','sub')">sub</button>
      <button class="mini" onclick="setOverlay('{day}','raw')">raw</button></div>
    {overlay.to_html(full_html=False, include_plotlyjs=False, div_id='overlay_'+day, config=no_modebar)}
  </div>
  <div class="mode-panel" data-mode="heatmap" style="display:none">
    <div class="section-head"><span class="hint">Colour = (S − median)/MAD in
      {cfg['discovery']['heatmap_bin_nm']} nm bins (p95-saturated); gaps are white.</span></div>
    {heat.to_html(full_html=False, include_plotlyjs=False, div_id='heat_'+day, config=no_modebar)}
  </div>
  <div class="mode-panel" data-mode="peaks" style="display:none">
    <div class="section-head"><span class="hint">Exploratory screen: local maxima above median +
      {cfg['discovery']['peak_sigma']}×MAD of each trace, no smoothing; area over ±{cfg['discovery']['peak_integration_nm']} nm.
      Not a statistical significance test.</span></div>
    {peak_table}
  </div>
</section>""")

    chips = "".join(
        f"<button class='chip' data-day='{d}' onclick='setDay(\"{d}\")'>{d} "
        f"<span class='count'>{len(by_day[d])}</span></button>" for d in days)
    detail_options = "".join(
        f"<option value='{i}'>{html.escape(b['label'])}</option>" for i, b in enumerate(buttons))
    js_payload = json.dumps({
        "vis": vis_arrays,
        "titles": [b["args"][1]["title.text"] for b in buttons],
        "overlays": overlay_states,
    })

    doc = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>REMPI dashboard</title>
<style>
:root {{ --ink:#20242a; --muted:#5f6b76; --line:#dde3e9; --accent:#0072B2; --bg:#f7f9fb; }}
* {{ box-sizing:border-box; }}
body {{ margin:0; background:var(--bg); color:var(--ink);
        font:13px/1.45 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }}
.wrap {{ max-width:1900px; margin:auto; padding:12px 18px 48px; }}
.hero {{ display:flex; gap:18px; align-items:flex-start; justify-content:space-between; }}
.hero-text {{ flex:1; min-width:0; }}
h1 {{ font-size:20px; margin:0 0 4px; }}
h2 {{ font-size:15px; margin:0 0 6px; }}
h3 {{ font-size:14px; margin:8px 0 4px; }}
.intro {{ color:var(--muted); font-size:12px; margin:0; }}
.campaign {{ flex:0 0 370px; }}
.card {{ background:white; border:1px solid var(--line); border-radius:8px;
         padding:10px 12px; margin:10px 0; box-shadow:0 1px 2px rgba(0,0,0,.03); }}
.toolbar {{ position:sticky; top:0; z-index:20; background:rgba(247,249,251,.97);
            border-bottom:1px solid var(--line); padding:7px 0; }}
.row {{ display:flex; flex-wrap:wrap; gap:6px; align-items:center; margin:4px 0; }}
button {{ font:inherit; font-size:12px; cursor:pointer; border:1px solid var(--line);
          background:white; color:var(--ink); border-radius:5px; padding:4px 9px; }}
button:hover {{ border-color:var(--accent); }}
button.active {{ background:var(--accent); border-color:var(--accent); color:white; }}
button.jump, button.mini {{ padding:2px 7px; font-size:11px; }}
.chip {{ font-variant-numeric:tabular-nums; }}
.count {{ background:#eef3f7; color:#345; border-radius:9px; padding:0 5px; font-size:10px; }}
.hint {{ color:var(--muted); font-size:11px; }}
.section-head {{ display:flex; flex-wrap:wrap; gap:6px; align-items:center; margin:4px 0 2px; }}
.plotly-graph-div, .js-plotly-plot, .plot-container {{ width:100% !important; }}
.card-grid {{ display:grid; grid-template-columns:repeat(auto-fill,minmax(360px,1fr));
             gap:14px; align-items:start; }}
.spec-card {{ background:#fff; border:1px solid #c9e2ea; border-radius:12px;
              padding:12px; cursor:pointer; transition:border-color .15s,box-shadow .15s; }}
.spec-card:hover {{ border-color:#0072B2; box-shadow:0 2px 8px rgba(0,114,178,.15); }}
.spec-card.raw {{ background:repeating-linear-gradient(135deg,#ffffff,#ffffff 8px,#f1f7fa 8px,#f1f7fa 16px);
                  border-color:#bcd7e2; }}
.card-head {{ display:flex; justify-content:space-between; align-items:center; font-size:12px; }}
.card-badge {{ font-size:10px; color:#5f6b76; background:#eef3f7; border-radius:8px; padding:1px 6px; }}
.card-sub {{ font-size:10px; color:#5f6b76; margin:2px 0 4px; white-space:nowrap;
             overflow:hidden; text-overflow:ellipsis; }}
.group-caption {{ font-weight:bold; font-size:12px; margin:12px 0 4px; }}
.legend-group {{ display:flex; flex-wrap:wrap; gap:14px; margin:2px 0 10px; font-size:11px; }}
.lg i {{ display:inline-block; width:20px; margin-right:5px; vertical-align:middle; }}
table {{ border-collapse:collapse; width:100%; font-size:11px; }}
th,td {{ border-bottom:1px solid var(--line); padding:4px 7px; text-align:left; }}
th {{ background:#f2f5f8; }}
select {{ font:inherit; font-size:12px; padding:3px 6px; max-width:520px; }}
</style></head><body>
<div class="wrap">
  <div class="hero">
    <div class="hero-text">
      <h1>REMPI dashboard</h1>
      <p class="intro">Browse a whole day at once to find where the signal is, then open a measurement
      to inspect the processing steps. Each panel has <b>its own wavelength and intensity range</b>,
      tightly fitted to its data. Badges: <b>norm</b> = background-subtracted + power-normalised,
      <b>sub</b> = background-subtracted only, <b>raw</b> = no reliable background. Colours are
      consistent per gate/species across days; background gates are grey dashed. NaN values remain
      gaps (never interpolated).</p>
    </div>
    <div class="campaign">{ov.to_html(full_html=False, include_plotlyjs=True, div_id='campaignPlot', config=no_modebar)}</div>
  </div>

  <div class="toolbar">
    <div class="row"><b>View:</b>
      <button class="mode active" data-mode="grid" onclick="setMode('grid')">Day overview</button>
      <button class="mode" data-mode="overlay" onclick="setMode('overlay')">Overlay</button>
      <button class="mode" data-mode="heatmap" onclick="setMode('heatmap')">Signal map</button>
      <button class="mode" data-mode="peaks" onclick="setMode('peaks')">Prominent peaks</button>
      <button onclick="showDetail(0)">Measurement detail</button>
    </div>
    <div class="row"><b>Day:</b>{chips}</div>
  </div>

  {''.join(day_sections)}

  <section id="detail" class="card" style="display:none">
    <div class="row"><b>Processing audit</b>
      <select id="detailSelect" onchange="showDetail(+this.value)">{detail_options}</select>
      <button onclick="stepDetail(-1)">← prev</button>
      <button onclick="stepDetail(1)">next →</button>
      <span class="hint" id="detailTitle"></span>
    </div>
    {detail.to_html(full_html=False, include_plotlyjs=False, div_id='detailPlot', config=no_modebar)}
  </section>

  <p class="hint">Static PDF/PNG equivalents: <code>analysis/outputs/figures_static/</code>;
  processed tables: <code>analysis/outputs/spectra/</code>; QC list:
  <code>analysis/outputs/qc_report.md</code>.</p>
</div>
<script>
const PAYLOAD = {js_payload};
let current = 0;
function setMode(mode) {{
  document.querySelectorAll('.mode').forEach(b => b.classList.toggle('active', b.dataset.mode === mode));
  document.querySelectorAll('.mode-panel').forEach(el => {{
    el.style.display = el.dataset.mode === mode ? 'block' : 'none';
  }});
  document.getElementById('detail').style.display = 'none';
}}
function setDay(day) {{
  document.querySelectorAll('.chip').forEach(b => b.classList.toggle('active', b.dataset.day === day));
  document.querySelectorAll('.day-block').forEach(el => {{
    el.style.display = el.dataset.day === day ? 'block' : 'none';
  }});
  document.getElementById('detail').style.display = 'none';
}}
function showDetail(i) {{
  current = (i + PAYLOAD.vis.length) % PAYLOAD.vis.length;
  Plotly.restyle('detailPlot', {{visible: PAYLOAD.vis[current]}});
  document.getElementById('detailTitle').textContent = PAYLOAD.titles[current];
  document.getElementById('detailSelect').value = String(current);
  document.getElementById('detail').style.display = 'block';
  document.getElementById('detail').scrollIntoView({{behavior:'smooth', block:'start'}});
}}
function stepDetail(d) {{ showDetail(current + d); }}
function setOverlay(day, state) {{
  const v = PAYLOAD.overlays[day][state];
  if (!v) return;
  Plotly.restyle('overlay_' + day, {{visible: v}});
}}
document.addEventListener('DOMContentLoaded', () => setDay('{days[0]}'));
</script>
</body></html>"""
    p["dashboard"].write_text(doc, encoding="utf-8")


def main() -> None:
    cfg = C.read_config()
    p = C.make_output_dirs(cfg)
    ctx, palette = palette_and_style(cfg)
    from style_presets import style_context
    rules = C.load_species_map(p["species_map"])
    with p["manifest"].open(encoding="utf-8", newline="") as fh:
        manifest = list(csv.DictReader(fh))
    log = read_log(p)
    mids = [r["id"] for r in manifest if (p["spectra"] / f"{r['id']}.csv").exists()]
    print(f"loading {len(mids)} processed measurements")
    data = {mid: read_measurement(p, mid) for mid in mids}

    with style_context(cfg["figures"]["style"], palette_name=cfg["figures"]["palette"]):
        campaign_figure(p, cfg, manifest)
        print("campaign index done", flush=True)
        by_day: dict[str, list[str]] = {}
        for r in manifest:
            if r["id"] in data:
                by_day.setdefault(r["day"], []).append(r["id"])
        for i, (day, group) in enumerate(sorted(by_day.items()), 1):
            day_figure(p, cfg, day, group, data, log, rules, palette)
            signalmap_figure(p, cfg, day, group, data, log)
            print(f"day {day} done", flush=True)
        for i, mid in enumerate(mids, 1):
            measurement_figure(p, cfg, mid, data[mid], log[mid], rules, palette)
            if i % 20 == 0 or i == len(mids):
                print(f"measurement figures {i}/{len(mids)}", flush=True)

    build_dashboard(p, cfg, manifest, data, log, rules, palette)
    print(f"dashboard: {p['dashboard'].relative_to(C.ANALYSIS_DIR)}")


if __name__ == "__main__":
    main()
