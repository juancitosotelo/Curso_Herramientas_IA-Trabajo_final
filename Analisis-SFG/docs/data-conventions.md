# Data conventions

## Scope: raw data only

The only valid inputs are raw `.txt` files located **directly** in a date folder:

```
09/09/<sample>/<date>/<name>.txt
```

Never use files under any `Procesados/` directory. That includes `AVG-*.txt` and everything in `Normalizados (sin promediar)/`. Those directories are excluded by `.gitignore` (`**/Procesados/`) and must be skipped by every inventory, loader, plot and analysis step. They remain on disk but are not part of the project's active data.

## Layout

- Samples: `Cinámico`, `Ferúlico` (note the accents in paths; use UTF-8).
- Dates: `0901`, `0907`, `0908`, `0909` (Cinámico) and `0921`, `0923`, `0925`, `0928` (Ferúlico).
- Each date folder holds raw spectra and a `Procesados/` subfolder (excluded).

## Raw file format

All 211 raw files share the same structure:

- 7 metadata lines, for example:

  ```
  Type: SFG plot
  Sample:  H2O ppp
  Note: 
  Acquisitions per measurement:  50
  Analyze mode:  Mean

  Data:
  ```

- 1 header line at line 8 (0-based index 7):
  `Wavenumber	 PMT	 VIS	IR	 Norm/I	Norm/V*I`
- Data rows: tab-separated, **6 columns**, **decimal dot**, no further headers.

| Column | Meaning |
| --- | --- |
| `Wavenumber` | cm⁻¹, typically 2700–3900 in steps of 5 |
| `PMT` | detector signal (raw spectrum) |
| `VIS`, `IR` | beam intensities used for normalization |
| `Norm/I` | spectrum normalized by IR |
| `Norm/V*I` | spectrum normalized by VIS × IR |

The `Sample:` metadata line carries the sample/polarization label; prefer it as a cross-check against the filename.

### Loading recipe

```python
from pathlib import Path
import pandas as pd

RAW_ROOT = Path("09/09")
RAW_COLUMNS = ["wavenumber", "PMT", "VIS", "IR", "Norm/I", "Norm/V*I"]

def raw_files():
    for path in sorted(RAW_ROOT.glob("*/*/*.txt")):
        if "Procesados" in path.parts:
            continue
        yield path

def load_spectrum(path):
    return pd.read_csv(
        path,
        sep="\t",
        skiprows=8,
        header=None,
        names=RAW_COLUMNS,
    )
```

Which spectrum column to use (`PMT`, `Norm/I` or `Norm/V*I`) is an analysis choice — confirm it before producing results.

## Filename metadata

Two naming styles occur:

- `<analyte> <concentration> [<condition>] <polarization> <replicate letter>.txt`, e.g. `HCin 2mM BAS1 ssp c.txt`, `HFer 2mM AC2 ppp b.txt`, `H2O ssp a.txt`.
- `<analyte>-<polarization><replicate number>.txt`, e.g. `H2O-ppp1.txt` (in `Cinámico/0901`).

Polarizations: `ssp`, `ppp`, `sps`. Conditions include `BAS1`–`BAS5`, `AC1`–`AC3`, `H2O tarde`, etc. Treat these strings as categorical metadata parsed from the filename or the `Sample:` metadata line; there is no separate metadata file.

## Excluded processed files (reference only)

Files under `Procesados/` use a different format: no header, **two tab-separated columns with decimal comma** (wavenumber, intensity). They are ignored by git and must never be used as inputs.

## Checks before analysis

- Confirm identical wavenumber grids across all files being compared.
- Check for missing values and duplicate wavenumbers.
- Keep replicate traces distinguishable; average only after inspecting them.
