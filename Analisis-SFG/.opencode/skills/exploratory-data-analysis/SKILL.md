---
name: Exploratory Data Analysis
description: First-pass exploration of the raw spectra dataset — file inventory, filename metadata, grid/NaN integrity checks, replicate summaries, outlier detection and PCA. Use when exploring a new batch of spectra or before fitting models.
---

# Exploratory data analysis of spectra

Read `../../../docs/data-conventions.md` first. It defines the raw-data-only rule, file format and metadata encoded in filenames. Never use files under `Procesados/`.

## Workflow

1. **Inventory.** Glob `09/09/*/*/*.txt`, skip any path with a `Procesados` part. Record sample, date, analyte, concentration, condition, polarization and replicate parsed from the filename.
2. **Integrity.** For each file: 7 metadata lines + 1 header line, six tab-separated columns with decimal dots, increasing wavenumber grid (≈2700–3900 cm⁻¹, step 5), no NaNs or duplicates. Read the `Sample:` metadata line. Confirm grids match across files being compared.
3. **Summaries.** Per group (sample/date/condition/polarization): number of replicates, mean and standard deviation at each wavenumber, peak position and peak intensity.
4. **Outliers.** Compare replicate traces visually; flag spectra whose intensity at diagnostic wavenumbers deviates strongly from their group (e.g. |z| > 2–3). Investigate before averaging.
5. **Dimensionality.** For a batch of spectra, standardize with `StandardScaler`, run PCA, report explained variance, plot scores colored by sample/condition and loadings vs wavenumber. Interpret loadings as spectral regions driving separation.
6. **Visualize.** Use the `scientific-visualization` skill for all plots. Save overview figures to `outputs/figures/`.

## Reporting

Summarize findings as: dataset size, any data-quality issues, obvious spectral differences between groups, outliers, and PCA structure. Do not proceed to modeling or normalization choices until these checks are reported.

## Useful snippets

```python
from pathlib import Path
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

RAW_COLUMNS = ["wavenumber", "PMT", "VIS", "IR", "Norm/I", "Norm/V*I"]
SPECTRUM = "Norm/V*I"  # or "PMT" / "Norm/I", depending on the question

files = [
    p for p in sorted(Path("09/09").glob("*/*/*.txt"))
    if "Procesados" not in p.parts
]

df = pd.read_csv(files[0], sep="\t", skiprows=8, header=None, names=RAW_COLUMNS)

matrix = pd.concat(
    [
        pd.read_csv(
            p, sep="\t", skiprows=8, header=None, names=RAW_COLUMNS
        )[SPECTRUM]
        for p in files
    ],
    axis=1,
).T

scores = PCA(n_components=3).fit_transform(StandardScaler().fit_transform(matrix))
```
