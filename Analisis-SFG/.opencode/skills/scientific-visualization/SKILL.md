---
name: Scientific Visualization
description: Plot raw vibrational spectra with publication-quality conventions (cm-1 axes, sample/polarization styling, replicates vs averages, high-DPI exports). Use when creating or improving spectra figures.
---

# Scientific visualization of spectra

Read `../../../docs/data-conventions.md` first. It defines the raw-data-only rule and the file format.

## Input rules

- Use **only** raw `.txt` files directly inside date folders (`09/09/<sample>/<date>/*.txt`).
- Never read or plot anything under `Procesados/`, including `AVG-*.txt` and `Normalizados (sin promediar)/`.
- Raw files have 7 metadata lines plus a column-header line; load with `pd.read_csv(path, sep="\t", skiprows=8, header=None, names=["wavenumber", "PMT", "VIS", "IR", "Norm/I", "Norm/V*I"])`.
- Choose the spectral column explicitly: `PMT` (raw detector signal) or `Norm/I` / `Norm/V*I` (normalized). State the choice in the caption/legend. Raw files use decimal dots; the decimal-comma, two-column format belongs only to the excluded processed files.

## Figure conventions

- x-axis: wavenumber with units, `Wavenumber (cm⁻¹)`; y-axis: `Intensity (a.u.)`.
- Use the same axis limits when comparing samples/conditions; note any deliberate zoom.
- Use one consistent color per sample/condition and a fixed linestyle per polarization (`ssp` solid, `ppp` dashed, `sps` dotted). Add a legend with readable labels.
- Show individual replicates faintly (alpha ≈ 0.3–0.5) with the group mean in bold, or mean ± standard deviation — state clearly which is shown.
- Keep water/reference spectra visually distinct (e.g. grey dashed) and label them.
- Do not smooth or baseline-correct silently; if applied (e.g. SciPy `savgol_filter`), state the parameters in the caption or legend.

## Output

- Save figures to `outputs/figures/` with `dpi=300` and `bbox_inches="tight"`.
- Name files like `<sample>_<date>_<polarization>.png`; optionally also save `.pdf`.
- Use matplotlib (seaborn for styling is fine). Return a short description of what each figure shows.

## Quick template

```python
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(df["wavenumber"], df["Norm/V*I"], lw=1.2, label="ssp, replicate a")
ax.set(xlabel=r"Wavenumber (cm$^{-1}$)", ylabel="Intensity (a.u.)")
ax.legend()
fig.savefig("outputs/figures/example.png", dpi=300, bbox_inches="tight")
```
