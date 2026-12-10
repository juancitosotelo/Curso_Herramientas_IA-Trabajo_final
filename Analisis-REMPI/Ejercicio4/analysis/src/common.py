"""Shared parsing, QC and labelling helpers for the REMPI pipeline.

Raw data are only ever read. Every derived artefact is written under analysis/outputs/.
"""
from __future__ import annotations

import csv
import math
import os
import re
import tomllib
import warnings
from pathlib import Path

import numpy as np

ANALYSIS_DIR = Path(__file__).resolve().parent.parent


# --------------------------------------------------------------------------- config
def read_config() -> dict:
    with (ANALYSIS_DIR / "config.toml").open("rb") as fh:
        return tomllib.load(fh)


def paths(cfg: dict) -> dict:
    env_root = os.environ.get("REMPI_ROOT")
    root = Path(env_root).resolve() if env_root else (ANALYSIS_DIR / cfg["paths"]["root"]).resolve()
    if not root.exists():
        raise FileNotFoundError(
            f"Raw-data root not found: {root}. Copy the date folders next to analysis/ "
            "or set REMPI_ROOT to their location.")
    out = ANALYSIS_DIR / cfg["paths"]["out"]
    return {
        "root": root,
        "out": out,
        "spectra": out / "spectra",
        "figures": out / "figures_static",
        "manifest": out / "manifest.csv",
        "processing_log": out / "processing_log.csv",
        "qc_report": out / "qc_report.md",
        "dashboard": out / "dashboard.html",
        "species_map": ANALYSIS_DIR / cfg["paths"]["species_map"],
    }


def make_output_dirs(cfg: dict) -> dict:
    p = paths(cfg)
    for key in ("out", "spectra", "figures"):
        p[key].mkdir(parents=True, exist_ok=True)
    return p


# ---------------------------------------------------------------------- measurement
def iter_measurements(root: Path) -> list[dict]:
    """Return metadata for every folder containing a *_CFG.txt file."""
    out = []
    for cfg_file in sorted(root.rglob("*_CFG.txt")):
        folder = cfg_file.parent
        rel = folder.relative_to(root)
        parts = rel.parts
        dataset = "CNN_H2O" if parts and parts[0] == "CNN_H2O" else "main"
        day = parts[1] if dataset == "CNN_H2O" else parts[0]
        hhmm = re.search(r"data_(\d{4})_", cfg_file.name).group(1)
        out.append(
            {
                "id": f"{day}_{hhmm}",
                "dataset": dataset,
                "day": day,
                "time_folder": parts[-1],
                "hhmm": hhmm,
                "folder": folder,
            }
        )
    return out


def file_for(m: dict, tag: str) -> Path:
    hits = sorted(m["folder"].glob(f"*_{tag}.dat")) + sorted(m["folder"].glob(f"*_{tag}.txt"))
    if not hits:
        raise FileNotFoundError(f"missing {tag} in {m['folder']}")
    return hits[0]


# ------------------------------------------------------------------------- tables
def load_table(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        rows.append([float(v) for v in line.split()])
    return np.asarray(rows, dtype=float)


def split_scans(table: np.ndarray) -> list[np.ndarray]:
    """Split a stacked SCN/AI table at each wavelength reset."""
    blocks: list[list[np.ndarray]] = []
    current: list[np.ndarray] = []
    for row in table:
        if current and row[0] <= current[-1][0]:
            blocks.append(np.asarray(current))
            current = []
        current.append(row)
    if current:
        blocks.append(np.asarray(current))
    return blocks


def parse_cfg(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    def num(key: str) -> float:
        m = re.search(rf"{key}\s*=\s*([-\d.E+]+)", text)
        return float(m.group(1)) if m else math.nan
    def integer(key: str) -> int:
        m = re.search(rf"{key}\s*=\s*(\d+)", text)
        return int(m.group(1)) if m else 0
    def stamp(key: str) -> str:
        m = re.search(rf'{key}\s*=\s*"([^"]+)"', text)
        return m.group(1) if m else ""
    return {
        "lambda_min": num("lamb_min"),
        "lambda_max": num("lamb_max"),
        "delta": num("delta"),
        "nscan_cfg": integer("nscan"),
        "ntrace": integer("ntrace"),
        "start": stamp("start"),
        "end": stamp("end"),
    }


def parse_box(path: Path) -> list[dict]:
    boxes = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        bits = line.split()
        if len(bits) != 3 or not bits[0].isdigit():
            continue
        t0, t1 = float(bits[1]) * 1e6, float(bits[2]) * 1e6  # seconds -> microseconds
        boxes.append({"index": int(bits[0]), "start_us": t0, "end_us": t1, "center_us": (t0 + t1) / 2})
    return boxes


# --------------------------------------------------------------------------- QC
def finite(values) -> np.ndarray:
    v = np.asarray(values, dtype=float)
    return v[np.isfinite(v)]


def box_metrics(values, min_points: int = 20) -> dict:
    v = finite(values)
    n = int(v.size)
    if n < min_points:
        return {"n": n, "median": math.nan, "mad": math.nan, "mad_frac": math.inf,
                "max_over_median": math.inf, "p95_over_median": math.inf}
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    return {
        "n": n,
        "median": med,
        "mad": mad,
        "mad_frac": mad / med if med > 0 else math.inf,
        "max_over_median": float(v.max() / med) if med > 0 else math.inf,
        "p95_over_median": float(np.percentile(v, 95) / med) if med > 0 else math.inf,
    }


def background_override(m: dict, rules: list[dict]) -> int | None:
    """Explicit bkg_box from species_map.csv: exact time > day > dataset-wide."""
    best = None
    for r in rules:
        if r["bkg_box"] is None:
            continue
        if r["dataset"] and r["dataset"] != m["dataset"]:
            continue
        if r["day"] and r["day"] != m["day"]:
            continue
        if r["time"] and r["time"] not in (m["hhmm"], m["time_folder"]):
            continue
        score = 4 * bool(r["time"]) + 2 * bool(r["day"]) + bool(r["dataset"])
        if best is None or score > best[0]:
            best = (score, r["bkg_box"])
    return best[1] if best else None


def detect_background(columns: list[np.ndarray], cfg: dict, override: int | None = None) -> dict:
    """Conservative background-gate detection.

    A gate is a background candidate if its relative scatter is small, its level is
    at/below the lowest gate, and it is not tied with another flat gate. If zero or
    several candidates exist, subtraction is skipped and the case is flagged.
    An explicit override from the species map takes precedence.
    """
    metrics = [box_metrics(c, cfg["min_points"]) for c in columns]
    if override is not None and 1 <= override <= len(columns):
        return {"status": "ok", "box": override, "candidates": [override],
                "metrics": metrics, "reason": "explicit bkg_box override from species_map.csv"}
    medians = [m["median"] for m in metrics]
    fracs = [m["mad_frac"] for m in metrics]
    if len(columns) < 2 or not all(np.isfinite(medians)):
        return {"status": "none", "box": None, "candidates": [], "metrics": metrics,
                "reason": "fewer than two usable gates" if len(columns) < 2 else "non-finite gate level"}
    smallest = min(fracs)
    lowest = min(medians)
    candidates = [
        i + 1 for i, (f, med) in enumerate(zip(fracs, medians))
        if np.isfinite(f)
        and f <= cfg["max_mad_fraction"]
        and f <= smallest * cfg["tie_factor"] + 1e-9
        and med <= lowest * cfg["level_factor"]
        and (cfg.get("max_level") is None or med <= cfg["max_level"])
    ]
    if len(candidates) == 1:
        return {"status": "ok", "box": candidates[0], "candidates": candidates,
                "metrics": metrics, "reason": "unique flat, low-level gate"}
    if not candidates:
        return {"status": "none", "box": None, "candidates": [], "metrics": metrics,
                "reason": "no flat low-level gate (all gates carry signal or are unusable)"}
    return {"status": "ambiguous", "box": None, "candidates": candidates, "metrics": metrics,
            "reason": f"several equally flat gates: {candidates}"}


def power_status(values, cfg: dict) -> dict:
    """Judge a laser-power trace after removing its wavelength trend.

    A smooth wavelength-dependent power curve is usable even if its overall CV is
    large; a flat/noisy or negative trace is not. Accepts a stacked (scan, point)
    matrix or a single averaged trace.
    """
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 2:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            with np.errstate(invalid="ignore"):
                trace = np.nanmean(arr, axis=0)
        v = finite(arr)
    else:
        trace = arr
        v = finite(arr)
    if v.size < 10:
        return {"valid": False, "median": math.nan, "mad": math.nan,
                "positive_fraction": math.nan, "cv": math.nan, "trend_snr": math.nan,
                "reason": "too few power samples"}
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    pos = float(np.mean(v > 0))
    cv = float(np.std(v) / abs(med)) if med != 0 else math.inf

    window = int(cfg["smooth_window"])
    if window % 2 == 0:
        window += 1
    pad = window // 2
    padded = np.pad(trace, (pad, pad), mode="edge")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        smooth = np.asarray([np.nanmedian(padded[i:i + window]) for i in range(len(trace))])
    ok = np.isfinite(trace) & np.isfinite(smooth)
    noise = float(np.median(np.abs(trace[ok] - smooth[ok]))) if ok.any() else math.inf
    amplitude = float(np.nanpercentile(smooth[ok], 95) - np.nanpercentile(smooth[ok], 5)) if ok.any() else 0.0
    trend_snr = amplitude / noise if noise > 0 else math.inf

    reasons = []
    if med <= 0:
        reasons.append("non-positive median")
    if pos < cfg["min_positive_fraction"]:
        reasons.append(f"only {pos:.0%} positive samples")
    if trend_snr < cfg["min_trend_snr"]:
        reasons.append(f"trend/noise={trend_snr:.1f} < {cfg['min_trend_snr']}")
    return {
        "valid": not reasons,
        "median": med,
        "mad": mad,
        "positive_fraction": pos,
        "cv": cv,
        "trend_snr": trend_snr,
        "reason": "; ".join(reasons) if reasons else "valid laser-power trace",
    }


# ---------------------------------------------------------------------- labelling
def load_species_map(path: Path) -> list[dict]:
    rules = []
    if not path.exists():
        return rules
    with path.open(encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            if not row.get("label"):
                continue
            rules.append({
                "dataset": row.get("dataset", "").strip(),
                "day": row.get("day", "").strip(),
                "time": row.get("time", "").strip(),
                "box_index": int(row["box_index"]) if row.get("box_index", "").strip() else None,
                "gate_center_us": float(row["gate_center_us"]) if row.get("gate_center_us", "").strip() else None,
                "label": row["label"].strip(),
                "color": row.get("color", "").strip(),
                "bkg_box": int(row["bkg_box"]) if row.get("bkg_box", "").strip() else None,
            })
    return rules


def label_for(m: dict, box: dict, rules: list[dict]) -> tuple[str, str]:
    """Resolve a gate label: explicit measurement > day > gate time > auto."""
    for r in rules:
        if (r["day"] == m["day"] and r["time"] in (m["hhmm"], m["time_folder"])
                and r["box_index"] == box["index"]):
            return r["label"], "explicit"
    for r in rules:
        if r["day"] == m["day"] and r["box_index"] == box["index"] and not r["time"]:
            return r["label"], "day"
    for r in rules:
        if r["gate_center_us"] is not None and r["box_index"] == box["index"]:
            same_dataset = not r["dataset"] or r["dataset"] == m["dataset"]
            if same_dataset and abs(r["gate_center_us"] - box["center_us"]) <= 0.2:
                return r["label"], "gate-estimate"
    return f"gate {box['center_us']:.2f} us", "auto"


def colour_for(label: str, index: int, rules: list[dict], palette: list[str]) -> str:
    for r in rules:
        if r["label"] == label and r["color"]:
            return r["color"]
    if label.lower() in ("bkg", "background"):
        return "#777777"
    return palette[(index - 1) % len(palette)]


def join_flags(flags: list[str]) -> str:
    return ";".join(dict.fromkeys(flags))
