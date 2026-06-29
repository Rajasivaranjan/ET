"""Validation: internal diagnostics + MODIS / FAO-56 ET0 / ECOSTRESS checks."""

from __future__ import annotations

import os

import numpy as np

from . import sources, viz
from .config import (COLD_ALB, COLD_NDVI, HOT_ALB_HI, HOT_ALB_LO, HOT_NDVI)

BAND_ORDER = ["ETa", "Rn", "G0", "H", "LST", "NDVI", "albedo"]


def load_sebal_tif(tif):
    """Open the multiband SEBAL GeoTIFF into a dict of named DataArrays."""
    import rioxarray  # noqa: F401
    da = rioxarray.open_rasterio(tif, masked=True)
    names = da.attrs.get("long_name")
    labels = list(names) if isinstance(names, (list, tuple)) and len(names) == da.sizes["band"] \
        else BAND_ORDER[: da.sizes["band"]]
    out = {lab: da.isel(band=i) for i, lab in enumerate(labels)}
    out["_crs"] = da.rio.crs
    return out


# ---------------------------------------------------------------------------
def internal_diagnostics(S, outdir, report):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    eta, Rn, G0, H = (S[k].values for k in ("ETa", "Rn", "G0", "H"))
    ndvi, lst, alb = S["NDVI"].values, S["LST"].values, S["albedo"].values
    avail = Rn - G0
    LE = avail - H
    with np.errstate(invalid="ignore", divide="ignore"):
        EF = np.where(avail > 1, LE / avail, np.nan)
    fin = lambda a: a[np.isfinite(a)]

    report.append("\n=== ENERGY BALANCE (instantaneous) ===")
    for nm, a in (("Rn", Rn), ("G0", G0), ("H", H), ("LE", LE)):
        v = fin(a)
        report.append(f"  {nm:3s} mean={v.mean():7.1f}  p5={np.percentile(v,5):7.1f}  "
                      f"p95={np.percentile(v,95):7.1f}  W/m2")
    report.append(f"  EF  mean={np.nanmean(EF):.2f}    "
                  f"ETa mean={fin(eta).mean():.2f}  p95={np.percentile(fin(eta),95):.2f} mm/day")

    cold = (ndvi > COLD_NDVI) & (alb > COLD_ALB) & np.isfinite(lst)
    hot = (ndvi < HOT_NDVI) & (alb > HOT_ALB_LO) & (alb < HOT_ALB_HI) & np.isfinite(lst)
    T_cold, T_hot = np.percentile(lst[cold], 5), np.percentile(lst[hot], 95)
    report.append("\n=== ANCHOR SANITY ===")
    report.append(f"  T_cold={T_cold-273.15:.2f}C (NDVI~{np.nanmean(ndvi[cold]):.2f})   "
                  f"T_hot={T_hot-273.15:.2f}C (NDVI~{np.nanmean(ndvi[hot]):.2f})   "
                  f"dT={T_hot-T_cold:.1f}K {'OK' if T_hot-T_cold>8 else 'WEAK'}")
    report.append("\n=== CLAMP / CONSISTENCY ===")
    report.append(f"  H at 700: {(fin(H)>=699.5).mean()*100:.2f}%   "
                  f"ETa at 15: {(fin(eta)>=14.9).mean()*100:.2f}%")
    m = np.isfinite(eta) & np.isfinite(ndvi)
    r = np.corrcoef(eta[m], ndvi[m])[0, 1]
    report.append(f"  corr(ETa,NDVI)={r:+.2f} {'OK' if r>0.3 else 'WEAK'}")

    os.makedirs(outdir, exist_ok=True)
    ef = fin(EF)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    ax[0].hist(ef, bins=40, color="#2a6f97"); ax[0].set(title="EF histogram", xlabel="EF")
    hb = ax[1].hexbin(ndvi[m], eta[m], gridsize=50, mincnt=1, cmap="viridis")
    fig.colorbar(hb, ax=ax[1], label="count")
    ax[1].set(title=f"ETa vs NDVI (r={r:+.2f})", xlabel="NDVI", ylabel="ETa (mm/day)")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "diag_ef_ndvi.png"), dpi=120,
                                    bbox_inches="tight"); plt.close(fig)

    fig, ax = plt.subplots(2, 2, figsize=(11, 9))
    for a, arr, t in zip(ax.ravel(), [Rn, G0, H, LE], ["Rn", "G0", "H", "LE"]):
        im = a.imshow(arr, cmap="turbo"); a.set_title(f"{t} (W/m2)"); a.axis("off")
        fig.colorbar(im, ax=a, shrink=0.8)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "diag_fluxes.png"), dpi=120,
                                    bbox_inches="tight"); plt.close(fig)
    report.append(f"  figures: {outdir}/diag_ef_ndvi.png, diag_fluxes.png")


# ---------------------------------------------------------------------------
def modis_check(S, lon, lat, outdir, report):
    report.append("\n=== MODIS MOD16A3GF (annual) CROSS-CHECK ===")
    modis, year = sources.fetch_modis_annual(S["_crs"], lon, lat)
    if modis is None:
        report.append("  no MODIS item found -- skipping."); return
    from rasterio.enums import Resampling
    minx, miny, maxx, maxy = S["ETa"].rio.bounds()
    modis = modis.rio.clip_box(minx, miny, maxx, maxy)
    ours = S["ETa"].rio.reproject_match(modis, resampling=Resampling.average)
    md = (modis / 365.0).values.ravel(); o = ours.values.ravel()
    m = np.isfinite(o) & np.isfinite(md)
    o, md = o[m], md[m]
    if o.size < 10:
        report.append("  too few overlapping pixels -- skipping."); return
    report.append(f"  year {year}: SEBAL clear-day {o.mean():.2f} vs MODIS annual-mean-daily "
                  f"{md.mean():.2f} mm/day")
    report.append(f"  spatial Pearson={np.corrcoef(o,md)[0,1]:+.2f} "
                  "(pattern check; magnitude offset expected)")


def et0_kc_check(S, et0_info, outdir, report):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ET0 = et0_info["ET0"]
    eta = S["ETa"].values
    ndvi = S["NDVI"].values
    Kc = eta / ET0
    kcf = Kc[np.isfinite(Kc)]
    cold = (ndvi > COLD_NDVI) & np.isfinite(eta)
    report.append("\n=== FAO-56 ET0 x Kc MAGNITUDE BOUND ===")
    report.append(f"  ET0={ET0:.2f} mm/day (Tmean={et0_info['Tmean']:.1f}C, "
                  f"VPD={et0_info['VPD']:.2f}kPa, Rn={et0_info['Rn']:.1f} MJ/m2/d)")
    report.append(f"  implied Kc mean={kcf.mean():.2f} p95={np.percentile(kcf,95):.2f}   "
                  f"vegetated Kc={np.nanmean(eta[cold])/ET0:.2f}   "
                  f"Kc>1.3: {(kcf>1.3).mean()*100:.2f}%")
    report.append("  VERDICT: " + ("OK -- bounded" if (kcf > 1.3).mean() < 0.05 else "CHECK"))

    os.makedirs(outdir, exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    ax[0].hist(kcf[kcf < 2], bins=50, color="#1b7837")
    ax[0].axvline(1.0, color="k", ls="--", lw=1); ax[0].axvline(1.3, color="r", ls="--", lw=1)
    ax[0].set(title="Implied Kc = ETa/ET0", xlabel="Kc", ylabel="pixels")
    im = ax[1].imshow(np.clip(Kc, 0, 1.5), cmap="RdYlGn"); ax[1].axis("off")
    ax[1].set_title("Kc map (0-1.5)"); fig.colorbar(im, ax=ax[1], label="Kc")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "et0_kc.png"), dpi=120,
                                    bbox_inches="tight"); plt.close(fig)


def ecostress_check(S, lon, lat, date, outdir, report):
    """Same-date ECOSTRESS comparison: saves ET map, comparison, difference."""
    from rasterio.enums import Resampling
    report.append("\n=== ECOSTRESS L3T JET (~70 m) CROSS-COMPARISON ===")
    try:
        eco, meta = sources.find_ecostress_etdaily(
            S["_crs"], S["ETa"].rio.bounds(), lon, lat, date)
    except Exception as exc:
        report.append(f"  ECOSTRESS unavailable ({exc}). Needs NASA Earthdata login "
                      "in ~/.netrc."); return
    if eco is None:
        report.append("  no covering daytime ECOSTRESS scene found -- skipping."); return

    ours = S["ETa"].rio.reproject_match(eco, resampling=Resampling.average)
    viz.save_ecostress_map(eco, os.path.join(outdir, "ecostress_et.png"), meta["date"])
    stats = viz.save_comparison(ours, eco, meta["date"],
                                os.path.join(outdir, "sebal_vs_ecostress.png"))
    within1 = viz.save_difference(ours, eco, meta["date"],
                                  os.path.join(outdir, "difference.png"))
    report.append(f"  scene {meta['date']} ({meta['offset_days']:+d} d, "
                  f"overpass {meta['overpass_local']}h local), n={stats['n']:,}")
    report.append(f"  bias={stats['bias']:+.2f}  RMSE={stats['rmse']:.2f}  "
                  f"Pearson={stats['pearson']:.2f}  Spearman={stats['spearman']:.2f}  "
                  f"|Δ|≤1mm: {within1:.0f}%")
    report.append(f"  figures: ecostress_et.png, sebal_vs_ecostress.png, difference.png")
