"""Step 1: inventory every measurement and write the day/time manifest.

Run: python analysis/src/01_inventory.py
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C


FIELDS = [
    "id", "dataset", "day", "time_folder", "hhmm", "n_boxes",
    "gate_centers_us", "labels", "label_sources", "lambda_min", "lambda_max",
    "delta", "n_points", "nscan_cfg", "nscan_actual", "nan_pct",
    "bg_box", "bg_status", "bg_candidates", "bg_reason",
    "power_median", "power_valid", "power_reason", "qc_flags",
    "needs_review", "start", "end",
]


def main() -> None:
    cfg = C.read_config()
    p = C.make_output_dirs(cfg)
    root = p["root"]
    rules = C.load_species_map(p["species_map"])
    rows = []

    for m in C.iter_measurements(root):
        meta = C.parse_cfg(C.file_for(m, "CFG"))
        boxes = C.parse_box(C.file_for(m, "BOX"))
        all_table = C.load_table(C.file_for(m, "ALL"))
        scn_table = C.load_table(C.file_for(m, "SCN"))
        scn_blocks = C.split_scans(scn_table)
        ai_blocks = C.split_scans(C.load_table(C.file_for(m, "AI")))
        n_scans = len(scn_blocks)
        n = min(len(all_table), min(len(b) for b in scn_blocks))
        power_matrix = np.stack([b[:n, 1] for b in ai_blocks])

        columns = [all_table[:, j] for j in range(1, all_table.shape[1])]
        bg = C.detect_background(columns, cfg["background"], C.background_override(m, rules))
        power = C.power_status(power_matrix, cfg["power"])
        labels, sources = [], []
        for box in boxes:
            label, source = C.label_for(m, box, rules)
            labels.append(label)
            sources.append(source)

        nan_pct = 100.0 * float(np.isnan(all_table[:, 1:]).mean())
        flags = []
        if nan_pct > 100 * cfg["scans"]["max_nan_fraction"]:
            flags.append("high_nan")
        if bg["status"] == "none":
            flags.append("bg_none")
        elif bg["status"] == "ambiguous":
            flags.append("bg_ambiguous")
        if not power["valid"]:
            flags.append("power_invalid")
        if n_scans != meta["nscan_cfg"]:
            flags.append("scan_count_differs_from_cfg")
        if n_scans < cfg["scans"]["min_scans"]:
            flags.append("few_scans")
        if all(s == "auto" for s in sources) and rules:
            flags.append("no_species_label")
        if all(np.isfinite(x["median"]) and x["median"] <= 0 for x in bg["metrics"]):
            flags.append("zero_signal")

        rows.append({
            "id": m["id"], "dataset": m["dataset"], "day": m["day"],
            "time_folder": m["time_folder"], "hhmm": m["hhmm"],
            "n_boxes": len(boxes),
            "gate_centers_us": " ".join(f"{b['center_us']:.3f}" for b in boxes),
            "labels": " / ".join(labels), "label_sources": " / ".join(sources),
            "lambda_min": f"{all_table[0, 0]:.3f}",
            "lambda_max": f"{all_table[-1, 0]:.3f}",
            "delta": f"{meta['delta']:.4f}", "n_points": len(all_table),
            "nscan_cfg": meta["nscan_cfg"], "nscan_actual": n_scans,
            "nan_pct": f"{nan_pct:.1f}",
            "bg_box": bg["box"] or "", "bg_status": bg["status"],
            "bg_candidates": " ".join(map(str, bg["candidates"])), "bg_reason": bg["reason"],
            "power_median": f"{power['median']:.6g}",
            "power_valid": power["valid"], "power_reason": power["reason"],
            "qc_flags": C.join_flags(flags),
            "needs_review": bool(flags),
            "start": meta["start"], "end": meta["end"],
        })

    with p["manifest"].open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"manifest: {p['manifest'].relative_to(C.ANALYSIS_DIR)}  ({len(rows)} measurements)")
    print(f"{'day':10s} {'dataset':9s} {'n':>3s} {'lambda range':>18s} {'bg ok':>6s} {'review':>7s}")
    by_day: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        by_day.setdefault((r["dataset"], r["day"]), []).append(r)
    for (dataset, day), group in sorted(by_day.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        lam = sorted(float(r["lambda_min"]) for r in group), sorted(float(r["lambda_max"]) for r in group)
        ok = sum(r["bg_status"] == "ok" for r in group)
        review = sum(r["needs_review"] in (True, "True") for r in group)
        print(f"{day:10s} {dataset:9s} {len(group):3d} "
              f"{f'{lam[0][0]:.1f}-{lam[1][-1]:.1f} nm':>18s} {ok:6d} {review:7d}")
    print(f"\nbackground status: ok={sum(r['bg_status']=='ok' for r in rows)}, "
          f"none={sum(r['bg_status']=='none' for r in rows)}, "
          f"ambiguous={sum(r['bg_status']=='ambiguous' for r in rows)}")
    print(f"power valid: {sum(r['power_valid'] in (True, 'True') for r in rows)}/{len(rows)}")
    print(f"needs review: {sum(r['needs_review'] in (True, 'True') for r in rows)}/{len(rows)}")


if __name__ == "__main__":
    main()
