"""Plotting and image export for SEBAL outputs."""

from __future__ import annotations

import os

import numpy as np

from .config import ET_PALETTE, SR_OFFSET, SR_SCALE


def _km_extent(da):
    minx, miny, maxx, maxy = da.rio.bounds()
    return [minx / 1000, maxx / 1000, miny / 1000, maxy / 1000]


def _et_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("et", ET_PALETTE)


# ---------------------------------------------------------------------------
def save_landsat_rgb(ds, path, title="Landsat 9 true colour"):
    """True-colour (R/G/B) Landsat quick-look with a 2-98% contrast stretch."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import rioxarray  # noqa: F401  (registers the .rio accessor for the extent)

    def band(name):
        raw = ds[name].astype("float32")
        return (raw * SR_SCALE + SR_OFFSET).where(raw != 0).values

    rgb = np.dstack([band("red"), band("green"), band("blue")])
    finite = rgb[np.isfinite(rgb)]
    lo, hi = np.percentile(finite, 2), np.percentile(finite, 98)
    rgb = np.clip((rgb - lo) / (hi - lo), 0, 1)
    rgb = np.nan_to_num(rgb, nan=0.0)

    try:
        ext = _km_extent(ds["red"])
    except Exception:
        ext = None
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.imshow(rgb, extent=ext)
    ax.set_title(title); ax.set_xlabel("UTM E (km)"); ax.set_ylabel("UTM N (km)")
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=140, bbox_inches="tight"); plt.close(fig)


def save_et_map(eta, path, title, vmax=7.0, cmap=None):
    """ET map (mm/day) with colour bar."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cmap = cmap or _et_cmap()
    ext = _km_extent(eta)
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(eta.values, cmap=cmap, vmin=0, vmax=vmax, extent=ext)
    fig.colorbar(im, ax=ax, label="ET (mm/day)")
    ax.set_title(title); ax.set_xlabel("UTM E (km)"); ax.set_ylabel("UTM N (km)")
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=140, bbox_inches="tight"); plt.close(fig)


def save_ecostress_map(eco, path, date, vmax=7.0):
    """ECOSTRESS ETdaily map (mm/day)."""
    arr = eco.copy()
    arr = arr.where(arr > 0)
    save_et_map(arr, path, f"ECOSTRESS ETdaily — {date}", vmax=vmax, cmap="YlGnBu")


# ---------------------------------------------------------------------------
def save_comparison(ours, eco, date, path):
    """3-panel SEBAL vs ECOSTRESS: two maps + density correlation. Returns stats."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    o, e = ours.values, eco.values
    m = np.isfinite(o) & np.isfinite(e) & (e > 0)
    ov, ev = o[m], e[m]
    pear = float(np.corrcoef(ov, ev)[0, 1])
    so, se = ov.argsort().argsort().astype(float), ev.argsort().argsort().astype(float)
    spear = float(np.corrcoef(so, se)[0, 1])
    bias = float(np.mean(ov - ev)); rmse = float(np.sqrt(np.mean((ov - ev) ** 2)))
    slope, icpt = np.polyfit(ev, ov, 1)
    vmax = float(np.nanpercentile(np.concatenate([ov, ev]), 98))
    ext = _km_extent(ours)

    fig, ax = plt.subplots(1, 3, figsize=(18, 5.6))
    for a, arr, t in ((ax[0], o, "SEBAL ETa"),
                      (ax[1], np.where(e > 0, e, np.nan), f"ECOSTRESS ETdaily ({date})")):
        im = a.imshow(arr, cmap="YlGnBu", vmin=0, vmax=vmax, extent=ext)
        a.set_title(f"{t}  (mm/day)"); a.set_xlabel("UTM E (km)"); a.set_ylabel("UTM N (km)")
        fig.colorbar(im, ax=a, shrink=0.82, label="mm/day")
    hb = ax[2].hexbin(ev, ov, gridsize=60, mincnt=1, bins="log", cmap="viridis")
    lim = max(ov.max(), ev.max())
    ax[2].plot([0, lim], [0, lim], "k--", lw=1.2, label="1:1")
    ax[2].plot([0, lim], [icpt, slope * lim + icpt], "r-", lw=1.4,
               label=f"fit y={slope:.2f}x+{icpt:.2f}")
    ax[2].set(xlim=(0, lim), ylim=(0, lim), xlabel="ECOSTRESS ET (mm/day)",
              ylabel="SEBAL ET (mm/day)", title="Correlation")
    ax[2].legend(loc="upper left", fontsize=9)
    fig.colorbar(hb, ax=ax[2], shrink=0.82, label="pixel count (log)")
    txt = (f"n = {ov.size:,}\nPearson r = {pear:.2f}\nSpearman = {spear:.2f}\n"
           f"bias = {bias:+.2f} mm/d\nRMSE = {rmse:.2f} mm/d")
    ax[2].text(0.97, 0.03, txt, transform=ax[2].transAxes, ha="right", va="bottom",
               fontsize=10, bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    fig.suptitle(f"SEBAL vs ECOSTRESS — {date} ({ov.size:,} px @70 m)", fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=140, bbox_inches="tight"); plt.close(fig)
    return dict(n=int(ov.size), pearson=pear, spearman=spear, bias=bias, rmse=rmse)


def save_difference(ours, eco, date, path):
    """SEBAL - ECOSTRESS difference map + histogram."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    o, e = ours.values, eco.values
    m = np.isfinite(o) & np.isfinite(e) & (e > 0)
    diff = np.where(m, o - e, np.nan)
    d = diff[np.isfinite(diff)]
    dmax = float(np.nanpercentile(np.abs(d), 98)) or 1.0
    within1 = float((np.abs(d) <= 1).mean() * 100)
    ext = _km_extent(ours)

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.6))
    im = ax[0].imshow(diff, cmap="RdBu_r", vmin=-dmax, vmax=dmax, extent=ext)
    ax[0].set_title("SEBAL − ECOSTRESS  (mm/day)")
    ax[0].set_xlabel("UTM E (km)"); ax[0].set_ylabel("UTM N (km)")
    fig.colorbar(im, ax=ax[0], shrink=0.82, label="ΔET (mm/day)")
    ax[1].hist(d, bins=70, color="#888")
    ax[1].axvline(0, color="k", lw=1)
    ax[1].axvline(float(d.mean()), color="r", ls="--", lw=1.3, label=f"mean {d.mean():+.2f}")
    ax[1].axvline(float(np.median(d)), color="b", ls=":", lw=1.3, label=f"median {np.median(d):+.2f}")
    ax[1].set(title="Difference distribution", xlabel="SEBAL − ECOSTRESS (mm/day)", ylabel="pixels")
    ax[1].legend(loc="upper right", fontsize=9)
    ax[1].text(0.02, 0.97, f"n={d.size:,}\nmean={d.mean():+.2f}\nmedian={np.median(d):+.2f}\n"
               f"RMSE={np.sqrt(np.mean(d**2)):.2f}\n|Δ|≤1mm: {within1:.0f}%",
               transform=ax[1].transAxes, ha="left", va="top", fontsize=10,
               bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    fig.suptitle(f"SEBAL − ECOSTRESS difference — {date}", fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=140, bbox_inches="tight"); plt.close(fig)
    return within1
