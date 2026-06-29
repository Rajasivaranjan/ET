"""Data access for SEBAL.

Landsat 9 (Microsoft Planetary Computer), ERA5-Land (Copernicus CDS),
MODIS MOD16A3GF (Planetary Computer), ECOSTRESS L3T JET (NASA Earthdata).
"""

from __future__ import annotations

import datetime
import math
import os
import tempfile

import numpy as np

from .config import (PC_STAC_URL, SR_OFFSET, SR_SCALE, ST_OFFSET, ST_SCALE)


# ===========================================================================
# Landsat 9 -- Planetary Computer
# ===========================================================================
def fetch_landsat9(lon, lat, date, buffer_deg, max_cloud, window_days=1):
    """Least-cloudy Landsat 9 L2 scene on/around `date`, loaded to UTM 30 m.

    Returns (dataset, stac_item, date_str).
    """
    import planetary_computer
    import pystac_client
    from odc.stac import stac_load

    d0 = datetime.date.fromisoformat(date)
    d1 = d0 + datetime.timedelta(days=window_days)
    catalog = pystac_client.Client.open(PC_STAC_URL, modifier=planetary_computer.sign_inplace)
    items = list(catalog.search(
        collections=["landsat-c2-l2"],
        intersects={"type": "Point", "coordinates": [lon, lat]},
        datetime=f"{d0.isoformat()}/{d1.isoformat()}",
        query={"platform": {"eq": "landsat-9"}, "eo:cloud_cover": {"lt": max_cloud}},
    ).items())
    if not items:
        raise SystemExit(
            f"No Landsat 9 scene for {date} (cloud<{max_cloud}%). "
            "Try another date or raise --max-cloud.")
    item = min(items, key=lambda it: it.properties["eo:cloud_cover"])
    date_str = item.properties["datetime"][:10]

    bands = ("blue", "green", "red", "nir08", "swir16", "swir22", "lwir11", "qa_pixel")
    ds = stac_load([item], bands=bands, crs="utm", resolution=30,
                   lon=(lon - buffer_deg, lon + buffer_deg),
                   lat=(lat - buffer_deg, lat + buffer_deg), chunks={}).isel(time=0)
    return ds.load(), item, date_str


def surface_parameters(ds):
    """Albedo (Liang 2001), NDVI, LST, emissivity -- water/cloud masked."""
    qa = ds["qa_pixel"].astype("uint16")
    clear = (((qa & (1 << 1)) == 0) & ((qa & (1 << 3)) == 0)
             & ((qa & (1 << 4)) == 0) & ((qa & (1 << 5)) == 0))

    def sr(name):
        raw = ds[name].astype("float32")
        return (raw * SR_SCALE + SR_OFFSET).where((raw != 0) & clear)

    b2, b3, b4 = sr("blue"), sr("green"), sr("red")
    b5, b6, b7 = sr("nir08"), sr("swir16"), sr("swir22")

    albedo = (0.356 * b2 + 0.130 * b4 + 0.373 * b5
              + 0.085 * b6 + 0.072 * b7 - 0.018).clip(0.05, 0.90)
    ndvi = ((b5 - b4) / (b5 + b4)).clip(-1.0, 1.0)
    mndwi = (b3 - b6) / (b3 + b6)
    non_water = mndwi < 0.0

    emis = np.where(ndvi >= 0.16, 1.009 + 0.047 * np.log(ndvi.where(ndvi > 0, 1e-6)),
                    np.where(ndvi > 0, 0.95, 0.92))
    emissivity = ndvi.copy(data=emis).clip(0.90, 1.00)

    lst_raw = ds["lwir11"].astype("float32")
    lst = (lst_raw * ST_SCALE + ST_OFFSET).where((lst_raw != 0) & clear)

    return (albedo.where(non_water), ndvi.where(non_water),
            lst.where(non_water), emissivity.where(non_water))


# ===========================================================================
# ERA5-Land -- Copernicus CDS
# ===========================================================================
def _cds_retrieve(variables, year, month, day, times, area):
    import cdsapi
    req = {"variable": variables, "year": year, "month": month, "day": day,
           "time": times, "area": area, "data_format": "netcdf",
           "download_format": "unarchived"}
    tmp = tempfile.NamedTemporaryFile(suffix=".nc", delete=False); tmp.close()
    cdsapi.Client().retrieve("reanalysis-era5-land", req, tmp.name)
    return tmp.name


def _pt(era, lat, lon):
    latn = "latitude" if "latitude" in era.coords else "lat"
    lonn = "longitude" if "longitude" in era.coords else "lon"
    return era.sel({latn: lat, lonn: lon}, method="nearest")


def fetch_era5land_overpass(lon, lat, date_str, hour=5):
    """Scalar overpass forcing for SEBAL (T, RH, pressure, wind, Rs/Rl down)."""
    import xarray as xr
    y, m, d = date_str.split("-")
    area = [lat + 0.3, lon - 0.3, lat - 0.3, lon + 0.3]
    f = _cds_retrieve(
        ["2m_temperature", "2m_dewpoint_temperature", "10m_u_component_of_wind",
         "10m_v_component_of_wind", "surface_pressure",
         "surface_solar_radiation_downwards", "surface_thermal_radiation_downwards"],
        y, m, d, [f"{hour-1:02d}:00", f"{hour:02d}:00"], area)
    era = xr.open_dataset(f)
    tname = "valid_time" if "valid_time" in era.coords else "time"
    pt = _pt(era, lat, lon)
    at = lambda n, i: float(pt[n].isel({tname: i}).values)

    T_air_K, Td_K = at("t2m", -1), at("d2m", -1)
    u10, v10, pressure = at("u10", -1), at("v10", -1), at("sp", -1)
    Rs_down = max((at("ssrd", -1) - at("ssrd", 0)) / 3600.0, 0.0)
    Rl_down = max((at("strd", -1) - at("strd", 0)) / 3600.0, 0.0)
    era.close(); os.unlink(f)

    T_air_C, Td_C = T_air_K - 273.15, Td_K - 273.15
    e_act = 0.6108 * math.exp(17.27 * Td_C / (Td_C + 237.3))
    e_sat = 0.6108 * math.exp(17.27 * T_air_C / (T_air_C + 237.3))
    return dict(T_air_K=T_air_K, T_air_C=T_air_C, RH_pct=100.0 * e_act / e_sat,
                pressure=pressure, wind_speed=math.hypot(u10, v10),
                Rs_down=Rs_down, Rl_down=Rl_down, e_act=e_act)


def fetch_era5land_daily(lon, lat, date_str):
    """Daily aggregates for FAO-56 ET0 (Tmax/min/mean, dewpoint, wind, P, Rs)."""
    import xarray as xr
    y, m, d = date_str.split("-")
    area = [lat + 0.3, lon - 0.3, lat - 0.3, lon + 0.3]
    f = _cds_retrieve(
        ["2m_temperature", "2m_dewpoint_temperature", "10m_u_component_of_wind",
         "10m_v_component_of_wind", "surface_pressure",
         "surface_solar_radiation_downwards"],
        y, m, d, [f"{h:02d}:00" for h in range(24)], area)
    era = xr.open_dataset(f)
    pt = _pt(era, lat, lon)
    t2m = pt["t2m"].values - 273.15
    ssrd = pt["ssrd"].values.astype(float)
    inc = np.diff(ssrd)
    daily = dict(
        Tmax=float(np.nanmax(t2m)), Tmin=float(np.nanmin(t2m)),
        Tmean=float(np.nanmean(t2m)),
        Tdew=float(np.nanmean(pt["d2m"].values - 273.15)),
        u10=float(np.nanmean(np.hypot(pt["u10"].values, pt["v10"].values))),
        P_kPa=float(np.nanmean(pt["sp"].values)) / 1000.0,
        Rs_MJ=float(inc[inc > 0].sum()) / 1e6)
    era.close(); os.unlink(f)
    return daily


# ===========================================================================
# MODIS MOD16A3GF (annual ET) -- Planetary Computer
# ===========================================================================
def fetch_modis_annual(crs, lon, lat, year=2024):
    """Annual MODIS ET [mm/year] reprojected to `crs`. Returns DataArray or None."""
    import planetary_computer
    import pystac_client
    import rioxarray  # noqa: F401
    from rasterio.enums import Resampling

    cat = pystac_client.Client.open(PC_STAC_URL, modifier=planetary_computer.sign_inplace)
    items = [it for it in cat.search(
        collections=["modis-16A3GF-061"],
        intersects={"type": "Point", "coordinates": [lon, lat]},
        datetime=f"{year}-01-01/{year}-12-31").items() if it.id.startswith("MOD16")]
    if not items:
        return None, None
    import rioxarray
    modis = rioxarray.open_rasterio(items[0].assets["ET_500m"].href, masked=True).squeeze()
    modis = (modis.where(modis <= 32760) * 0.1).rio.reproject(crs, resampling=Resampling.average)
    return modis, items[0].properties["start_datetime"][:4]


# ===========================================================================
# ECOSTRESS L3T JET (daily ET, ~70 m) -- NASA Earthdata
# ===========================================================================
def _ecostress_login():
    import earthaccess
    return earthaccess.login()


def find_ecostress_etdaily(crs, bounds, lon, lat, date_str, window_days=20):
    """Same-/near-date ECOSTRESS daily ET clipped to the AOI (in `crs`).

    Selects the nearest **daytime** (08-15 h local) overpass that actually
    covers the AOI (>5000 valid pixels) -- evening passes upscale to ~0 and
    partial-swath orbits clip only a tile corner.  Returns (eco_da, meta).
    """
    import earthaccess
    import rioxarray  # noqa: F401
    from rasterio.enums import Resampling

    earthaccess.login()
    td = datetime.date.fromisoformat(date_str)
    win = ((td - datetime.timedelta(days=window_days)).isoformat(),
           (td + datetime.timedelta(days=window_days)).isoformat())
    res = earthaccess.search_data(short_name="ECO_L3T_JET",
                                  bounding_box=(lon - 0.18, lat - 0.18, lon + 0.18, lat + 0.18),
                                  temporal=win, count=120)
    if not res:
        return None, None

    def gd(r):
        s = r["umm"]["TemporalExtent"]["RangeDateTime"]["BeginningDateTime"]
        return datetime.datetime.fromisoformat(s.replace("Z", "+00:00"))
    lh = lambda r: (gd(r).hour + gd(r).minute / 60 + lon / 15) % 24
    target = datetime.datetime.fromisoformat(date_str + "T05:00:00+00:00")
    pool = sorted([r for r in res if 8 <= lh(r) <= 15] or res,
                  key=lambda r: abs((gd(r) - target).total_seconds()))

    minx, miny, maxx, maxy = bounds
    asset = lambda r, t: next((u for u in r.data_links() if u.endswith(f"_{t}.tif")), None)
    dl = tempfile.mkdtemp()
    chosen = etf = None
    for r in pool[:8]:
        u = asset(r, "ETdaily")
        if not u:
            continue
        f = earthaccess.download([u], dl)[0]
        da = rioxarray.open_rasterio(f, masked=True).squeeze().rio.reproject(crs)
        try:
            nv = int(np.isfinite(da.rio.clip_box(minx, miny, maxx, maxy).values).sum())
        except Exception:
            nv = 0
        if nv > 5000:
            chosen, etf = r, f
            break
    if chosen is None:
        return None, None

    extra = earthaccess.download([u for u in (asset(chosen, "cloud"), asset(chosen, "water")) if u], dl)
    fmap = {os.path.basename(x).split("_")[-1].replace(".tif", ""): x for x in [etf] + extra}
    eco = rioxarray.open_rasterio(fmap["ETdaily"], masked=True).squeeze()
    for lyr in ("cloud", "water"):
        if lyr in fmap:
            mk = rioxarray.open_rasterio(fmap[lyr], masked=True).squeeze()
            eco = eco.where(mk.rio.reproject_match(eco) == 0)
    eco = eco.rio.reproject(crs, resampling=Resampling.average).rio.clip_box(minx, miny, maxx, maxy)
    meta = dict(date=gd(chosen).date().isoformat(),
                overpass_local=round(lh(chosen), 1),
                offset_days=(gd(chosen).date() - td).days)
    return eco, meta
