# SEBAL Evapotranspiration — Planetary Computer Landsat 9 + CDS ERA5-Land

Open, GEE-free implementation of the **SEBAL** surface-energy-balance model for
daily actual evapotranspiration (ETa, mm/day):

> λE = Rn − G0 − H  →  ETa

| Input | Source | Auth |
|-------|--------|------|
| Landsat 9 C2-L2 (SR + ST_B10) | Microsoft **Planetary Computer** (STAC) | none |
| ERA5-Land hourly + daily met  | Copernicus **CDS** (`cdsapi`)           | `~/.cdsapirc` |
| MODIS MOD16A3GF (validation)  | Planetary Computer                      | none |
| ECOSTRESS L3T JET (validation)| NASA **Earthdata** (`earthaccess`)      | `~/.netrc` |

> **Why ERA5 is from CDS, not PC:** PC's `era5-pds` is a static copy ending
> Dec 2020 with no downward-longwave band; Landsat 9 starts late 2021, so they
> never overlap. CDS ERA5-Land has the full variable set and present coverage.

📖 **Step-by-step methodology with all equations:** [docs/SEBAL_METHODOLOGY.md](docs/SEBAL_METHODOLOGY.md)

## Layout

```
.
├── run.py                 # CLI entry point
├── src/sebal/             # package
│   ├── config.py          # constants + default AOI / run settings
│   ├── sources.py         # Landsat / ERA5 / MODIS / ECOSTRESS data access
│   ├── model.py           # SEBAL energy balance + ETa, FAO-56 ET0
│   ├── validation.py      # internal diagnostics + cross-checks
│   └── viz.py             # ET maps, RGB, comparison & difference plots
├── reference/             # original methodology docx + GEE notebook
├── requirements.txt
└── output/<date>/         # all results for a run (see below)
```

## Setup

```bash
python3.11 -m venv .venv && source .venv/bin/activate   # 3.11/3.12 (geospatial wheels)
pip install -r requirements.txt
```

**CDS** (ERA5-Land) — create `~/.cdsapirc`:
```
url: https://cds.climate.copernicus.eu/api
key: <your-personal-access-token>
```
Accept the [ERA5-Land licence](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land?tab=download#manage-licences) once.

**Earthdata** (ECOSTRESS, optional) — register at https://urs.earthdata.nasa.gov, then:
```bash
printf 'machine urs.earthdata.nasa.gov login %s password %s\n' USER PASS >> ~/.netrc
chmod 600 ~/.netrc
```

## Usage

```bash
python run.py compute  --date 2023-10-08      # fetch + run SEBAL
python run.py validate --date 2023-10-08      # diagnostics + MODIS/ET0/ECOSTRESS
python run.py all      --date 2023-10-08      # both
python run.py find-pairs                       # coincident L9 + ECOSTRESS dates
```

Key options: `--lon/--lat` (AOI centre), `--buffer-deg` (AOI half-width, default
0.15° ≈ 16 km), `--max-cloud`, `--overpass-hour` (UTC), `--skip-modis/-et0/-ecostress`.

## Outputs — `output/<date>/`

| File | Description |
|------|-------------|
| `landsat_rgb.png` | Landsat 9 true-colour quick-look |
| `sebal_et.tif` | multiband GeoTIFF: ETa, Rn, G0, H, LST, NDVI, albedo |
| `sebal_et.png` | SEBAL ETa map |
| `ecostress_et.png` | same-/near-date ECOSTRESS ETdaily map (70 m) |
| `sebal_vs_ecostress.png` | side-by-side maps + correlation scatter |
| `difference.png` | SEBAL − ECOSTRESS difference map + histogram |
| `et0_kc.png` | implied crop coefficient Kc = ETa/ET0 |
| `diag_*.png` | energy-balance / EF / ET–NDVI diagnostics |
| `report.txt` | text summary of all checks |

## Validation

Four independent lines (see `report.txt`):
1. **Internal diagnostics** — energy balance, anchor sanity, EF, ET–NDVI, clamps.
2. **MODIS MOD16A3GF** — PC has only *annual* ET (≤2024): spatial-pattern check.
3. **FAO-56 ET₀ × Kc** — same-date magnitude rail; Kc should stay <1.3 and reach
   ~1.0 over well-watered vegetation.
4. **ECOSTRESS (70 m)** — same-date cross-comparison. Selector requires a
   **daytime** overpass (evening passes upscale to ~0) and AOI coverage.

Example (2023-10-08, identical-date ECOSTRESS): **bias +0.35 mm/day, RMSE 1.23,
Spearman ρ = 0.67** over 208k pixels — strong agreement.

## Caveats
- SEBAL needs a clear scene with both wet (high-NDVI) and dry (bare) pixels for
  the hot/cold anchors. If anchor selection fails, widen `--buffer-deg`.
- Daily Rn uses a clear-sky approximation; results are physically reasonable but
  not flux-tower validated.
