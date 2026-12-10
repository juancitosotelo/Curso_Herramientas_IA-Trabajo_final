# REMPI analysis (day-first dashboard)

Automated inventory, background subtraction, scan averaging, laser-power normalisation and
visualisation of the spectra under the parent folder. **Raw files are never modified**: every
derived artefact lives in `analysis/outputs/`.

## Run

From the `Ejercicio4` folder:

```powershell
python analysis\src\01_inventory.py     # manifest.csv: what exists, per day / time
python analysis\src\02_process.py       # processed spectra + processing_log.csv + qc_report.md
python analysis\src\03_figures.py       # static figures + dashboard.html
python analysis\src\04_report.py        # 3-page PDF report (English)
python analysis\src\04a_report_es.py    # 3-page PDF report (Spanish)
```

Requires Python 3.12+, NumPy, pandas, Matplotlib, Plotly. The figure style/palette come from the
installed `scientific-visualization` skill (`config.toml → paths.skill_root`).

## Input format discovered in the raw folders

Each measurement folder contains five files:

| file | content |
|---|---|
| `*_CFG.txt` | wavelength range, step, declared `nscan`/`ntrace`, acquisition start/end |
| `*_BOX.txt` | temporal gates (start/end in seconds); the pipeline reports their centre in µs |
| `*_SCN.dat` | wavelength + one column per gate, **one block per individual scan** |
| `*_ALL.dat` | wavelength + one column per gate, averaged (verified against `SCN`) |
| `*_AI.dat` | laser power vs wavelength, in the same scan blocks |

Days are the top-level date folders; `CNN_H2O/<day>/<time>` is treated as a separate dataset.

## Processing rules

1. **Averaging.** Individual scan blocks are averaged NaN-aware. The mean, SD and number of valid
   scans are stored for every point; `ALL` is cross-checked against this mean (`all_max_diff` in
   `processing_log.csv`). NaN is kept as a gap — never interpolated or imputed.
2. **Background detection** (per measurement, on the averaged gates). A gate is a candidate when
   `MAD/median <= 0.05`, its median is at most 1.2× the lowest gate, and it is not tied (within
   1.10×) with another flat gate. Exactly one candidate → background is subtracted **scan by scan**
   before averaging. Zero candidates ("all gates carry signal") or several equally flat candidates
   → **no subtraction**, flagged for review. Thresholds are in `config.toml → [background]`.
3. **Laser power.** A trace is valid when its median is positive, at least 90 % of samples are
   positive, and the moving-median trend has (p95−p5)/MAD(residuals) ≥ 3 (window 11 points). This
   accepts a smooth wavelength-dependent power curve but rejects flat/noisy or negative traces.
   When valid: `S_norm = S / (P / median(P))`, masking points where `P < 0.20 × median(P)`.
   When invalid: no normalisation is produced; the raw power trace is still plotted. Thresholds in
   `config.toml → [power]`.
4. **Uncertainty** is the SD across the *actual* stored scans (not the declared `nscan`); with one
   scan no band is drawn. Individual scans remain in the original `_SCN.dat` files.

## Outputs (`analysis/outputs/`)

- `manifest.csv` — one row per measurement: day, time, gates in µs, labels, wavelength coverage,
  scan counts, NaN %, background decision, power validity, QC flags. This is the "what was taken
  on each day" catalogue.
- `spectra/<id>.csv` — long-format processed data: `raw`, `subtracted`, `normalized`, `power`,
  each with `value`, `sd`, `n`.
- `processing_log.csv`, `qc_report.md` — decisions and the list of measurements needing review.
- `figures_static/` — `campaign_index` (days + wavelength coverage), `day_<day>` (all measurements
  of a day as small multiples, **independent y-scales**, processing-state badge per panel),
  `signalmap_<day>` (day signal map), `measurement_<id>` (raw / subtracted / power / normalised
  audit figure). Colour-blind-safe Okabe–Ito palette plus redundant line styles/markers, named SD
  bands. Each export has a `.export.json` provenance manifest.
- `dashboard.html` — **day-first** interactive viewer (~12 MB, self-contained):
  1. campaign strip and day chips,
  2. day overview — CSS-grid cards (auto-fill, min 360 px), sorted by measurement time, split into
     a processed group (`norm` / `sub`) and a hatched raw group. Each card is clickable, has an
     HTML header and a 210 px Plotly figure with **its own tightly fitted wavelength range and a
     y-range starting at 0**; one HTML legend row per gate group,
  3. overlay mode — all traces of a day on a shared axis, with buttons to show only normalised,
     subtracted or raw traces,
  4. signal map — colour = (S − median)/MAD per trace in 0.5 nm bins (p95-saturated colour scale),
     so features at very different intensities are visible together,
  5. prominent peaks — exploratory local maxima above median + 5×MAD, linked to the detail view,
  6. measurement detail — the four-panel processing audit via dropdown, peak-table "view" button,
     or prev/next buttons.

  **Best available trace** per measurement: background found + power valid → normalised;
  background found + power invalid → subtracted only; no reliable background → raw regardless of
  power. The detected background gate is hidden in processed panels and kept in raw panels.
  The compact campaign bar chart sits beside the introduction, the toolbar is sticky,
  Plotly mode bars are hidden and every figure autosizes to the window width.
  Static and interactive outputs are deliberately separate. A 3-page PDF explaining the
  pipeline, HTML construction, views, limitations and reproduction is written to
  `outputs/REMPI_dashboard_report.pdf`; the Spanish translation is
  `outputs/REMPI_dashboard_report_ES.pdf`.

## Adding species names

Fill `analysis/species_map.csv`. Columns:

```
dataset,day,time,box_index,gate_center_us,label,color,bkg_box,notes
main,220222,11h53m21s,2,23.793,153,,,confirmed bkg/153/184
```

- Priority: exact `day`+`time`+`box_index` → `day`+`box_index` → gate-time match within ±0.2 µs
  (only within the same `dataset`, marked `gate-estimate`) → automatic `gate XX.XX us`.
- Leave `dataset` empty to allow a gate-time estimate across datasets; normally keep it set.
- Add one row per gate. After editing, re-run steps 1–3; no raw data are touched.
- `bkg_box` is optional: set it to the 1-based gate index when you know the background in a case
  that automatic detection marked ambiguous/none (priority: exact time → day → dataset-wide).
  An override forces subtraction and is recorded in `bg_reason`; no override means skip-and-flag.

Currently seeded with the 2026-11-27 label: `220222 11h53 → bkg / 153 / 184` (boxes 1/2/3).

## QC flag glossary

`high_nan` (incomplete scan), `bg_none` / `bg_ambiguous` (no subtraction performed),
`power_invalid` (no normalisation performed), `few_scans`, `scan_count_differs_from_cfg`,
`all_vs_scans_mismatch`, `no_species_label`, `zero_signal`.

## Note on the run

At the time of this run the raw `220221` folder was no longer present in `Ejercicio4` (74
measurements were found instead of the 79 seen during the initial exploration). If it comes back
from OneDrive, simply re-run the three commands; everything will be regenerated.

## Sharing / GitHub

The scripts are portable: `03_figures.py` falls back to built-in styles/palettes and a plain
Matplotlib exporter if the installed skills are absent. Install dependencies with
`pip install -r analysis/requirements.txt`. The raw-data root is `analysis/..` by default;
set the environment variable `REMPI_ROOT` to another folder if the date folders live elsewhere.
`dashboard.html` is self-contained and can be opened without Python.

Keep `dashboard.html`, the PDFs, `manifest.csv`, `qc_report.md`, scripts, config and species map
in Git. The large `outputs/figures_static/` and `outputs/spectra/` folders are ignored via
`analysis/.gitignore` (they can be regenerated).

This pipeline uses the installed `exploratory-data-analysis` and `scientific-visualization`
skills (Scientific Agent Skills, arXiv:2609.00065, https://doi.org/10.48550/arXiv.2609.00065).
