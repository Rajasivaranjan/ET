"""SEBAL surface energy balance, daily ETa, and FAO-56 reference ET0."""

from __future__ import annotations

import math

import numpy as np

from .config import (CP, G_GRAV, GSC, K_VON, LAMBDA_VAP, SIGMA, SIGMA_DAY,
                     COLD_ALB, COLD_NDVI, HOT_ALB_HI, HOT_ALB_LO, HOT_NDVI)


# ---------------------------------------------------------------------------
def esat(Tc):
    """Saturation vapour pressure [kPa] at temperature Tc [C]."""
    return 0.6108 * math.exp(17.27 * Tc / (Tc + 237.3))


def air_scalars(met):
    """Air density and friction velocity from ERA5 overpass scalars."""
    Tv = met["T_air_K"] / (1.0 - 0.378 * (met["e_act"] * 1000.0) / met["pressure"])
    rho_air = met["pressure"] / (287.058 * Tv)
    u200 = met["wind_speed"] * math.log(200.0 / 0.1) / math.log(10.0 / 0.1)
    u_star = K_VON * u200 / math.log(200.0 / 0.1)
    return rho_air, u200, u_star


# ---------------------------------------------------------------------------
def net_radiation_and_soil_flux(albedo, ndvi, lst, emissivity, met):
    """Step 4 -- net radiation Rn and soil heat flux G0.

    ERA5 downward short/long-wave are applied as a uniform AOI field.
    """
    Rs_down, Rl_down = met["Rs_down"], met["Rl_down"]
    Rl_up = emissivity * SIGMA * lst ** 4
    Rn = ((1 - albedo) * Rs_down + Rl_down - Rl_up
          - (1 - emissivity) * Rl_down).clip(min=0)

    lst_C = lst - 273.15
    ndvi_a = abs(ndvi) + 0.001
    G0 = ((lst_C / albedo) * (0.0038 * albedo + 0.0074 * albedo ** 2)
          * (1 - 0.98 * ndvi_a ** 4) * Rn).clip(0, None)
    G0 = G0.where(G0 < 0.5 * Rn, 0.5 * Rn)   # cap at 50% of Rn
    return Rn, G0


def stability_loop(lst_v, H, hot_zone, T_cold, T_hot, H_hot, rc,
                   u200, u_star, T_air_K, max_iter=10, tol=1e-2):
    """Monin-Obukhov stability solver (iterative dT/r_ah calibration).

    Re-derives the dT = a*lst + b anchor line each pass, updating both the
    friction velocity ``u_star`` and aerodynamic resistance ``r_ah`` from the
    current stability length L. Iterates up to ``max_iter`` times and stops
    early once the hot-pixel resistance ``r_hot`` changes by less than ``tol``
    (fractional) between iterations.

    Returns the converged H field and the number of iterations performed.
    """
    log_z = math.log(200.0 / 0.1)
    r_hot_prev = None
    n_iter = 0
    for n_iter in range(1, max_iter + 1):
        L = (-rc * u_star ** 3 * T_air_K) / (H * K_VON * G_GRAV + 1e-6)
        arg = 1.0 - 32.0 / L                       # (1 - 16*z/L), z=2
        x = np.power(np.where(arg > 0, arg, 1.0), 0.25)

        psi_h_u = 2.0 * np.log((x ** 2 + 1.0) / 2.0)
        psi_h_s = -10.0 / L                        # -5*z/L, z=2
        psi_h = np.where(L > 0, psi_h_s, psi_h_u)

        psi_m_u = (2.0 * np.log((x + 1.0) / 2.0)
                   + np.log((x ** 2 + 1.0) / 2.0)
                   - 2.0 * np.arctan(x) + math.pi / 2.0)
        psi_m_s = -1000.0 / L                      # -5*z/L, z=200
        psi_m = np.where(L > 0, psi_m_s, psi_m_u)

        # update friction velocity each iteration, then resistance from it
        u_star = np.clip(K_VON * u200 / (log_z - psi_m), 0.05, 5.0)
        r_ah_c = np.clip((math.log(2.0 / 0.1) - psi_h) / (u_star * K_VON),
                         10.0, 500.0)

        r_hot = max(np.nanmean(r_ah_c[hot_zone]), 10.0)
        dT_hot = H_hot * r_hot / rc
        a = dT_hot / (T_hot - T_cold)
        b = -a * T_cold
        dT = np.maximum(lst_v * a + b, 0.0)
        H = dT * rc / r_ah_c

        if r_hot_prev is not None and abs(r_hot - r_hot_prev) <= tol * r_hot_prev:
            break
        r_hot_prev = r_hot

    return H, n_iter


def sensible_heat(lst, ndvi, albedo, Rn, G0, met, rho_air, u200, u_star):
    """Step 5 -- hot/cold anchor calibration + Monin-Obukhov stability loop."""
    lst_v, ndvi_v, alb_v = lst.values, ndvi.values, albedo.values

    def pctl(arr, mask, q):
        sel = arr[mask & np.isfinite(arr)]
        if sel.size == 0:
            raise SystemExit("Anchor-pixel selection empty; widen the AOI.")
        return float(np.percentile(sel, q))

    cold_mask = (ndvi_v > COLD_NDVI) & (alb_v > COLD_ALB)
    hot_mask = (ndvi_v < HOT_NDVI) & (alb_v > HOT_ALB_LO) & (alb_v < HOT_ALB_HI)
    T_cold = pctl(lst_v, cold_mask, 5)
    T_hot = pctl(lst_v, hot_mask, 95)

    hot_zone = lst_v >= 0.995 * T_hot
    Rn_hot = max(np.nanmean(Rn.values[hot_zone]), 0.0)
    G0_hot = max(np.nanmean(G0.values[hot_zone]), 0.0)
    H_hot = max(Rn_hot - G0_hot, 10.0)

    rc = rho_air * CP
    r_ah = max(math.log(2.0 / 0.1) / (u_star * K_VON), 10.0)
    dT_hot = H_hot * r_ah / rc
    a = dT_hot / (T_hot - T_cold)
    b = -a * T_cold
    dT = np.maximum(lst_v * a + b, 0.0)
    H = dT * rc / r_ah

    H, n_iter = stability_loop(lst_v, H, hot_zone, T_cold, T_hot, H_hot, rc,
                               u200, u_star, met["T_air_K"])

    H = np.clip(H, 0, 700)
    anchors = dict(T_cold=T_cold, T_hot=T_hot, H_hot=H_hot, n_iter=n_iter)
    return lst.copy(data=H), anchors


def daily_eta(Rn, G0, H, albedo, lat_deg, doy):
    """Step 6 -- evaporative fraction conserved to 24 h net radiation -> ETa."""
    LE_avail = Rn - G0
    LE_inst = LE_avail - H
    denom = LE_avail.where(abs(LE_avail) >= 1, 1.0)
    Lambda = (LE_inst / denom).clip(0.0, 1.0)

    lat_rad = math.radians(lat_deg)
    delta = 0.409 * math.sin(2 * math.pi * doy / 365 - 1.39)
    dr = 1.0 + 0.033 * math.cos(2 * math.pi * doy / 365)
    ws = math.acos(-math.tan(lat_rad) * math.tan(delta))
    Ra_24 = (24 * 60 / math.pi * GSC) * dr * (
        ws * math.sin(lat_rad) * math.sin(delta)
        + math.cos(lat_rad) * math.cos(delta) * math.sin(ws))
    Rs_24 = 0.75 * Ra_24
    Rn_24 = ((1 - albedo) * Rs_24 / 0.0864 - 110.0 * 0.75).clip(min=0)

    ETa = (Lambda * Rn_24 * 86400.0 / LAMBDA_VAP).clip(0.0, 15.0)
    return ETa.rename("ETa")


# ---------------------------------------------------------------------------
def fao56_et0(daily, lat_deg, doy, elev_m):
    """FAO-56 Penman-Monteith reference ET0 [mm/day] from daily ERA5 met.

    `daily` is the dict returned by sources.fetch_era5land_daily().
    """
    Tmax, Tmin, Tmean = daily["Tmax"], daily["Tmin"], daily["Tmean"]
    Tdew, u10, P, Rs = daily["Tdew"], daily["u10"], daily["P_kPa"], daily["Rs_MJ"]

    u2 = u10 * 4.87 / math.log(67.8 * 10 - 5.42)
    ea = esat(Tdew)
    es = (esat(Tmax) + esat(Tmin)) / 2.0
    Delta = 4098 * esat(Tmean) / (Tmean + 237.3) ** 2
    gamma = 0.000665 * P

    phi = math.radians(lat_deg)
    dr = 1 + 0.033 * math.cos(2 * math.pi / 365 * doy)
    dec = 0.409 * math.sin(2 * math.pi / 365 * doy - 1.39)
    ws = math.acos(-math.tan(phi) * math.tan(dec))
    Ra = 24 * 60 / math.pi * GSC * dr * (
        ws * math.sin(phi) * math.sin(dec)
        + math.cos(phi) * math.cos(dec) * math.sin(ws))
    Rso = (0.75 + 2e-5 * elev_m) * Ra
    Rns = (1 - 0.23) * Rs
    Rnl = (SIGMA_DAY * (((Tmax + 273.16) ** 4 + (Tmin + 273.16) ** 4) / 2)
           * (0.34 - 0.14 * math.sqrt(ea)) * (1.35 * min(Rs / Rso, 1.0) - 0.35))
    Rn = Rns - Rnl

    ET0 = ((0.408 * Delta * Rn + gamma * 900 / (Tmean + 273) * u2 * (es - ea))
           / (Delta + gamma * (1 + 0.34 * u2)))
    return dict(ET0=ET0, Tmean=Tmean, u2=u2, Rs=Rs, Rn=Rn, VPD=es - ea)
