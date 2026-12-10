"""Step 2: average scans, detect/subtract background, normalise to laser power.

Run: python analysis/src/02_process.py
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C


LOG_FIELDS = [
    "id", "day", "time", "n_boxes", "n_points", "n_scans", "bg_box", "bg_status",
    "bg_reason", "bg_gate_us", "power_valid", "power_reason", "all_max_diff", "flags",
]
SPECTRUM_FIELDS = ["id", "day", "time", "wavelength", "box", "label", "quantity", "value", "sd", "n"]


def nan_mean_sd(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Column-wise mean/SD/count, NaN-aware; SD is NaN when fewer than 2 scans."""
    with np.errstate(invalid="ignore"):
        count = np.sum(np.isfinite(matrix), axis=0)
        total = np.nansum(np.where(np.isfinite(matrix), matrix, 0.0), axis=0)
        mean = np.divide(total, count, out=np.full_like(total, np.nan, dtype=float), where=count > 0)
        if matrix.shape[0] > 1:
            ss = np.nansum(np.where(np.isfinite(matrix), (matrix - mean) ** 2, 0.0), axis=0)
            sd = np.sqrt(np.divide(ss, np.maximum(count - 1, 1)))
            sd = np.where(count > 1, sd, np.nan)
        else:
            sd = np.full_like(mean, np.nan)
    return mean, sd, count


def main() -> None:
    cfg = C.read_config()
    p = C.make_output_dirs(cfg)
    rules = C.load_species_map(p["species_map"])
    log_rows = []
    review: list[tuple[str, str]] = []

    measurements = C.iter_measurements(p["root"])
    for k, m in enumerate(measurements, 1):
        all_table = C.load_table(C.file_for(m, "ALL"))
        scn_blocks = C.split_scans(C.load_table(C.file_for(m, "SCN")))
        ai_blocks = C.split_scans(C.load_table(C.file_for(m, "AI")))
        cfg_meta = C.parse_cfg(C.file_for(m, "CFG"))
        boxes = C.parse_box(C.file_for(m, "BOX"))
        n = min(len(all_table), min(len(b) for b in scn_blocks))
        w = all_table[:n, 0]
        nb = all_table.shape[1] - 1

        raw = np.stack([b[:n, 1:nb + 1] for b in scn_blocks])
        raw_mean, raw_sd, raw_n = nan_mean_sd(raw)
        bg = C.detect_background([raw_mean[:, j] for j in range(nb)], cfg["background"],
                                 C.background_override(m, rules))
        labels = [C.label_for(m, box, rules)[0] for box in boxes]

        diffs = []
        for j in range(nb):
            d = np.abs(all_table[:n, j + 1] - raw_mean[:, j])
            diffs.append(float(np.nanmax(d)) if np.isfinite(d).any() else math.nan)
        all_max_diff = max(diffs)

        if bg["status"] == "ok":
            sub = np.stack([raw[:, :, j] - raw[:, :, bg["box"] - 1] for j in range(nb)])
        else:
            sub = np.full((nb, raw.shape[0], n), np.nan)
        sub_mean, sub_sd, sub_n = nan_mean_sd(np.moveaxis(sub, 0, 2))

        power = np.stack([b[:n, 1] for b in ai_blocks])
        power_mean, power_sd, power_n = nan_mean_sd(power)
        pwr = C.power_status(power, cfg["power"])
        p_ref = float(np.nanmedian(power_mean)) if pwr["valid"] else math.nan
        floor = cfg["power"]["min_power_fraction"] * p_ref
        with np.errstate(invalid="ignore", divide="ignore"):
            if pwr["valid"]:
                ratio = power_mean[:, None] / p_ref  # (n_points, 1) -> one column per gate
                good = (power_mean[:, None] > floor) & np.isfinite(sub_mean)
                norm = np.where(good, sub_mean / ratio, np.nan)
                norm_sd = np.where(good & np.isfinite(sub_sd), sub_sd / ratio, np.nan)
            else:
                norm = np.full_like(sub_mean, np.nan)
                norm_sd = np.full_like(sub_sd, np.nan)

        out_rows = []
        for j in range(nb):
            for q, vals, sds in (("raw", raw_mean[:, j], raw_sd[:, j]),
                                 ("subtracted", sub_mean[:, j], sub_sd[:, j]),
                                 ("normalized", norm[:, j], norm_sd[:, j])):
                out_rows.extend({
                    "id": m["id"], "day": m["day"], "time": m["hhmm"],
                    "wavelength": f"{w[i]:.6f}", "box": j + 1, "label": labels[j],
                    "quantity": q, "value": f"{vals[i]:.10g}",
                    "sd": f"{sds[i]:.10g}" if np.isfinite(sds[i]) else "",
                    "n": int(raw_n[:, j][i]),
                } for i in range(n))
        out_rows.extend({
            "id": m["id"], "day": m["day"], "time": m["hhmm"],
            "wavelength": f"{w[i]:.6f}", "box": 0, "label": "laser power",
            "quantity": "power", "value": f"{power_mean[i]:.10g}",
            "sd": f"{power_sd[i]:.10g}" if np.isfinite(power_sd[i]) else "",
            "n": int(power_n[i]),
        } for i in range(n))
        with (p["spectra"] / f"{m['id']}.csv").open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=SPECTRUM_FIELDS)
            writer.writeheader()
            writer.writerows(out_rows)

        flags = []
        if all_max_diff > cfg["scans"]["all_tolerance"]:
            flags.append("all_vs_scans_mismatch")
        if np.isnan(all_table[:, 1:]).mean() > cfg["scans"]["max_nan_fraction"]:
            flags.append("high_nan")
        if bg["status"] != "ok":
            flags.append(f"bg_{bg['status']}")
        if not pwr["valid"]:
            flags.append("power_invalid")
        if len(scn_blocks) < cfg["scans"]["min_scans"]:
            flags.append("few_scans")
        if len(scn_blocks) != cfg_meta["nscan_cfg"]:
            flags.append("scan_count_differs_from_cfg")
        log_rows.append({
            "id": m["id"], "day": m["day"], "time": m["hhmm"],
            "n_boxes": nb, "n_points": n, "n_scans": len(scn_blocks),
            "bg_box": bg["box"] or "", "bg_status": bg["status"],
            "bg_reason": bg["reason"],
            "bg_gate_us": f"{boxes[bg['box']-1]['center_us']:.3f}" if bg["box"] else "",
            "power_valid": pwr["valid"], "power_reason": pwr["reason"],
            "all_max_diff": f"{all_max_diff:.3g}", "flags": C.join_flags(flags),
        })
        if flags:
            review.append((m["id"], C.join_flags(flags)))
        if k % 20 == 0 or k == len(measurements):
            print(f"processed {k}/{len(measurements)}", flush=True)

    with p["processing_log"].open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=LOG_FIELDS)
        writer.writeheader()
        writer.writerows(log_rows)

    bg_counts = {s: sum(r["bg_status"] == s for r in log_rows) for s in ("ok", "none", "ambiguous")}
    pw_valid = sum(r["power_valid"] in (True, "True") for r in log_rows)
    lines = [
        "# QC report — REMPI processing",
        "",
        f"Measurements: **{len(log_rows)}**. Background: "
        f"**{bg_counts['ok']} subtracted**, {bg_counts['none']} none, "
        f"{bg_counts['ambiguous']} ambiguous. Valid laser power: **{pw_valid}/{len(log_rows)}**.",
        "",
        "Background rule: a gate is a candidate when MAD/median <= "
        f"{cfg['background']['max_mad_fraction']}, its median <= "
        f"{cfg['background']['level_factor']}x the lowest gate, and it is not tied "
        f"(within {cfg['background']['tie_factor']}x) with another flat gate. "
        "Exactly one candidate -> subtracted; zero or several -> **no subtraction**, flagged.",
        "",
        f"Power rule: median > 0, >= {cfg['power']['min_positive_fraction']:.0%} positive samples, "
        f"and (p95-p5 of the moving-median trend)/MAD(residuals) >= "
        f"{cfg['power']['min_trend_snr']} (window {cfg['power']['smooth_window']}). "
        "A smooth wavelength trend is therefore valid; a flat/noisy trace is not. "
        "When invalid, no power normalisation is produced; the trace is still plotted.",
        "",
        "## Measurements flagged for review",
        "",
        "| id | flags |",
        "|---|---|",
    ]
    lines += [f"| {i} | {f} |" for i, f in review] or ["| — | none |"]
    lines += ["", "Generated by `02_process.py`; raw files were never modified.", ""]
    p["qc_report"].write_text("\n".join(lines), encoding="utf-8")
    print(f"logs: {p['processing_log'].name}, {p['qc_report'].name}")
    print(f"background ok/none/ambiguous: {bg_counts}; power valid: {pw_valid}/{len(log_rows)}")


if __name__ == "__main__":
    main()
