# Analisis_SFG

Exploratory analysis and visualization of raw vibrational (SFG) spectra from the `09/09` dataset.

## Data

```
09/
└── 09/
    ├── Cinámico/          # dates: 0901, 0907, 0908, 0909
    └── Ferúlico/          # dates: 0921, 0923, 0925, 0928
```

Only `.txt` files located **directly inside a date folder** are valid raw data. Every `Procesados/` folder — including `AVG-*.txt` and `Normalizados (sin promediar)/` — is excluded from git and from all analysis. See [docs/data-conventions.md](docs/data-conventions.md) for the full convention.

Raw files begin with metadata lines, then a tab-separated table with **six columns and decimal dots** (wavenumber, PMT, VIS, IR, Norm/I, Norm/V*I):

```python
import pandas as pd

df = pd.read_csv(
    "09/09/Cinámico/0908/H2O ssp a.txt",
    sep="\t",
    skiprows=8,
    header=None,
    names=["wavenumber", "PMT", "VIS", "IR", "Norm/I", "Norm/V*I"],
)
```

## Setup

Requires Python 3.11+.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

If PowerShell blocks script activation, call `.\.venv\Scripts\python.exe` directly, or run `Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass` first.

## OpenCode skills

Two project skills are available:

- `scientific-visualization` — plotting conventions for spectra figures.
- `exploratory-data-analysis` — first-pass EDA workflow.

Mention them as `@scientific-visualization` / `@exploratory-data-analysis`, or let the agent load them automatically when relevant.
