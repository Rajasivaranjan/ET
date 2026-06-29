#!/usr/bin/env python3
"""
SEBAL evapotranspiration pipeline — CLI.

Sources: Landsat 9 (Planetary Computer) + ERA5-Land (Copernicus CDS);
validation against MODIS (PC), FAO-56 ET0 (CDS) and ECOSTRESS (NASA Earthdata).

Usage
-----
  python run.py compute  --date 2023-10-08
  python run.py validate --date 2023-10-08
  python run.py all      --date 2023-10-08          # compute + validate
  python run.py find-pairs                          # coincident L9 + ECOSTRESS dates

Outputs are written to  output/<date>/ :
  landsat_rgb.png  sebal_et.tif  sebal_et.png
  ecostress_et.png  sebal_vs_ecostress.png  difference.png  et0_kc.png
  diag_*.png  report.txt
"""

from __future__ import annotations

import argparse
import datetime
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from sebal import config as C
from sebal import model, sources, validation, viz


def _outdir(date):
    d = os.path.join("output", date)
    os.makedirs(d, exist_ok=True)
    return d


def _write_geotiff(path, arrays):
    import rioxarray  # noqa: F401
    import xarray as xr
    ds = xr.Dataset(arrays).rio.write_crs(arrays["albedo"].rio.crs)
    ds.rio.to_raster(path)


# ---------------------------------------------------------------------------
def compute(args):
    out = _outdir(args.date)
    print(f"[1/4] Landsat 9 (Planetary Computer) for {args.date} ...")
    ds, item, date_str = sources.fetch_landsat9(
        args.lon, args.lat, args.date, args.buffer_deg, args.max_cloud)
    print(f"      {item.id}  cloud={item.properties['eo:cloud_cover']:.1f}%")
    albedo, ndvi, lst, emis = sources.surface_parameters(ds)
    viz.save_landsat_rgb(ds, os.path.join(out, "landsat_rgb.png"),
                         f"Landsat 9 true colour — {date_str}")

    print("[2/4] ERA5-Land meteorology (CDS) ...")
    met = sources.fetch_era5land_overpass(args.lon, args.lat, date_str, args.overpass_hour)
    rho, u200, ustar = model.air_scalars(met)
    print(f"      T={met['T_air_C']:.1f}C RH={met['RH_pct']:.0f}% "
          f"Rs={met['Rs_down']:.0f} Rl={met['Rl_down']:.0f} W/m2")

    print("[3/4] SEBAL energy balance ...")
    Rn, G0 = model.net_radiation_and_soil_flux(albedo, ndvi, lst, emis, met)
    H, anchors = model.sensible_heat(lst, ndvi, albedo, Rn, G0, met, rho, u200, ustar)
    doy = datetime.datetime.strptime(date_str, "%Y-%m-%d").timetuple().tm_yday
    eta = model.daily_eta(Rn, G0, H, albedo, args.lat, doy)
    print(f"      anchors T_cold={anchors['T_cold']-273.15:.1f}C "
          f"T_hot={anchors['T_hot']-273.15:.1f}C "
          f"(stability loop: {anchors['n_iter']} iters)")

    print("[4/4] writing outputs ...")
    _write_geotiff(os.path.join(out, "sebal_et.tif"),
                   {"ETa": eta, "Rn": Rn, "G0": G0, "H": H,
                    "LST": lst, "NDVI": ndvi, "albedo": albedo})
    viz.save_et_map(eta, os.path.join(out, "sebal_et.png"),
                    f"SEBAL Actual ET — {date_str}")
    v = eta.values
    fin = v[__import__("numpy").isfinite(v)]
    print(f"      ETa mean={fin.mean():.2f}  range {fin.min():.2f}-{fin.max():.2f} mm/day")
    print(f"      -> {out}/  (landsat_rgb.png, sebal_et.tif, sebal_et.png)")


def validate(args):
    out = _outdir(args.date)
    tif = os.path.join(out, "sebal_et.tif")
    if not os.path.exists(tif):
        sys.exit(f"{tif} not found -- run `compute --date {args.date}` first.")
    S = validation.load_sebal_tif(tif)
    report = [f"SEBAL VALIDATION REPORT — {args.date}"]

    validation.internal_diagnostics(S, out, report)
    if not args.skip_modis:
        try:
            validation.modis_check(S, args.lon, args.lat, out, report)
        except Exception as exc:
            report.append(f"\n[MODIS check failed: {exc!r}]")
    if not args.skip_et0:
        try:
            daily = sources.fetch_era5land_daily(args.lon, args.lat, args.date)
            doy = datetime.datetime.strptime(args.date, "%Y-%m-%d").timetuple().tm_yday
            et0 = model.fao56_et0(daily, args.lat, doy, args.elev)
            validation.et0_kc_check(S, et0, out, report)
        except Exception as exc:
            report.append(f"\n[ET0 check failed: {exc!r}]")
    if not args.skip_ecostress:
        try:
            validation.ecostress_check(S, args.lon, args.lat, args.date, out, report)
        except Exception as exc:
            report.append(f"\n[ECOSTRESS check failed: {exc!r}]")

    text = "\n".join(report)
    print(text)
    with open(os.path.join(out, "report.txt"), "w") as fh:
        fh.write(text + "\n")
    print(f"\n[saved] {out}/report.txt")


def find_pairs(args):
    """List dates with both a low-cloud Landsat 9 and a daytime ECOSTRESS scene."""
    import earthaccess
    import planetary_computer
    import pystac_client
    cat = pystac_client.Client.open(C.PC_STAC_URL, modifier=planetary_computer.sign_inplace)
    ls = {it.properties["datetime"][:10]: round(it.properties["eo:cloud_cover"], 1)
          for it in cat.search(collections=["landsat-c2-l2"],
                               intersects={"type": "Point", "coordinates": [args.lon, args.lat]},
                               datetime=f"{args.start}/{args.end}",
                               query={"platform": {"eq": "landsat-9"},
                                      "eo:cloud_cover": {"lt": args.max_cloud}}).items()}
    earthaccess.login()
    eco = earthaccess.search_data(short_name="ECO_L3T_JET",
                                  bounding_box=(args.lon-0.18, args.lat-0.18, args.lon+0.18, args.lat+0.18),
                                  temporal=(args.start, args.end), count=2000)
    ed = {}
    for r in eco:
        s = r["umm"]["TemporalExtent"]["RangeDateTime"]["BeginningDateTime"]
        g = datetime.datetime.fromisoformat(s.replace("Z", "+00:00"))
        lh = (g.hour + g.minute/60 + args.lon/15) % 24
        if 8 <= lh <= 15:
            ed.setdefault(g.date().isoformat(), round(lh, 1))
    print(f"Landsat9: {len(ls)} scenes   ECOSTRESS daytime: {len(ed)} scenes")
    print("\nCoincident dates (L9 cloud% / ECO overpass h):")
    for d in sorted(set(ls) & set(ed)):
        print(f"  {d}   L9={ls[d]}%   ECO={ed[d]}h")


# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(sp):
        sp.add_argument("--date", required=True, help="acquisition date YYYY-MM-DD")
        sp.add_argument("--lon", type=float, default=C.DEFAULT_LON)
        sp.add_argument("--lat", type=float, default=C.DEFAULT_LAT)

    c = sub.add_parser("compute", help="fetch data + run SEBAL")
    common(c)
    c.add_argument("--buffer-deg", type=float, default=C.DEFAULT_BUFFER_DEG)
    c.add_argument("--max-cloud", type=float, default=C.DEFAULT_MAX_CLOUD)
    c.add_argument("--overpass-hour", type=int, default=C.DEFAULT_OVERPASS_HOUR_UTC)

    v = sub.add_parser("validate", help="diagnostics + MODIS/ET0/ECOSTRESS")
    common(v)
    v.add_argument("--elev", type=float, default=C.DEFAULT_ELEV_M)
    v.add_argument("--skip-modis", action="store_true")
    v.add_argument("--skip-et0", action="store_true")
    v.add_argument("--skip-ecostress", action="store_true")

    a = sub.add_parser("all", help="compute then validate")
    common(a)
    a.add_argument("--buffer-deg", type=float, default=C.DEFAULT_BUFFER_DEG)
    a.add_argument("--max-cloud", type=float, default=C.DEFAULT_MAX_CLOUD)
    a.add_argument("--overpass-hour", type=int, default=C.DEFAULT_OVERPASS_HOUR_UTC)
    a.add_argument("--elev", type=float, default=C.DEFAULT_ELEV_M)
    a.add_argument("--skip-modis", action="store_true")
    a.add_argument("--skip-et0", action="store_true")
    a.add_argument("--skip-ecostress", action="store_true")

    fp = sub.add_parser("find-pairs", help="list coincident L9 + ECOSTRESS dates")
    fp.add_argument("--lon", type=float, default=C.DEFAULT_LON)
    fp.add_argument("--lat", type=float, default=C.DEFAULT_LAT)
    fp.add_argument("--start", default="2022-01-01")
    fp.add_argument("--end", default=datetime.date.today().isoformat())
    fp.add_argument("--max-cloud", type=float, default=20.0)

    args = p.parse_args()
    if args.cmd == "compute":
        compute(args)
    elif args.cmd == "validate":
        validate(args)
    elif args.cmd == "all":
        compute(args)
        validate(args)
    elif args.cmd == "find-pairs":
        find_pairs(args)


if __name__ == "__main__":
    main()
