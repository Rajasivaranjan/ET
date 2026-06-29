# SEBAL — Step-by-Step Methodology

A detailed walk-through of how this implementation turns a **Landsat 9 scene**
and **ERA5-Land meteorology** into a daily **actual evapotranspiration (ETa)**
map, one step at a time. Each step lists the physics, the exact equations used
in the code, and where to find them in [`src/sebal/`](../src/sebal/).

> **Core idea.** Evapotranspiration consumes energy (latent heat). SEBAL never
> measures ET directly — it solves the surface **energy balance** and takes the
> latent heat flux as the *residual* of what's left after heating the air and
> soil:
>
> $$\lambda E = R_n - G_0 - H$$
>
> | Term | Name | Meaning |
> |------|------|---------|
> | $R_n$ | net radiation | energy absorbed at the surface |
> | $G_0$ | soil heat flux | energy stored in the soil |
> | $H$ | sensible heat flux | energy heating the air |
> | $\lambda E$ | latent heat flux | energy used to evaporate water → **ET** |
>
> The genius of SEBAL is its **self-calibration**: it fixes $H$ at two *anchor
> pixels* (a hot/dry one and a cold/wet one) so the absolute accuracy of the
> satellite land-surface temperature barely matters — only its *relative*
> spatial pattern does.

---

## Pipeline overview

```
Landsat 9 (PC) ─┐
                ├─► surface parameters ─► Rn ─► G0 ─┐
ERA5-Land (CDS)─┘        (α, NDVI, ε, LST)          ├─► H (anchors + stability) ─► EF ─► ETa
                                                     └─► (Rn − G0)
```

| Step | What | Code |
|------|------|------|
| 1 | Acquire Landsat 9 scene | [`sources.fetch_landsat9`](../src/sebal/sources.py) |
| 2 | Meteorology + air scalars | [`sources.fetch_era5land_overpass`](../src/sebal/sources.py), [`model.air_scalars`](../src/sebal/model.py) |
| 3 | Surface parameters | [`sources.surface_parameters`](../src/sebal/sources.py) |
| 4 | Net radiation $R_n$ & soil heat $G_0$ | [`model.net_radiation_and_soil_flux`](../src/sebal/model.py) |
| 5 | Sensible heat $H$ | [`model.sensible_heat`](../src/sebal/model.py) |
| 6 | Evaporative fraction → daily ETa | [`model.daily_eta`](../src/sebal/model.py) |

---

## Step 1 — Landsat 9 acquisition

We search the **Planetary Computer** STAC catalog for the least-cloudy Landsat 9
Collection-2 Level-2 scene over the AOI and load eight bands onto the native UTM
30 m grid: `blue, green, red, nir08, swir16, swir22, lwir11 (thermal), qa_pixel`.

Collection-2 stores reflectance and temperature as scaled integers; we undo the
USGS scaling:

$$\rho = \text{DN} \times 0.0000275 - 0.2 \qquad
T_s = \text{DN} \times 0.00341802 + 149.0 \ \text{[K]}$$

The `qa_pixel` bitmask removes cloud, cloud-shadow, dilated-cloud and snow pixels
(bits 1, 3, 4, 5).

---

## Step 2 — Meteorology and air scalars

From **ERA5-Land** at the satellite overpass hour we read 2 m temperature,
2 m dewpoint, 10 m wind components, surface pressure, and the downward
short/long-wave radiation. Radiation in ERA5 is *accumulated*, so the
instantaneous flux is the hourly difference:

$$R_s^{\downarrow},\, R_l^{\downarrow} = \frac{\text{acc}(t) - \text{acc}(t-1)}{3600}\ \text{[W m}^{-2}\text{]}$$

Relative humidity comes from the dewpoint via the actual/saturation vapour
pressure ratio:

$$e^\circ(T) = 0.6108\,\exp\!\Big(\tfrac{17.27\,T}{T+237.3}\Big)\ \text{[kPa]},
\qquad RH = 100\,\frac{e^\circ(T_{dew})}{e^\circ(T_{air})}$$

These scalars are then converted to the aerodynamic quantities SEBAL needs
([`model.air_scalars`](../src/sebal/model.py)):

$$T_v = \frac{T_{air}}{1 - 0.378\,e_{act}/P}, \qquad
\rho_{air} = \frac{P}{287.058\,T_v}\ \text{[kg m}^{-3}\text{]}$$

Wind is extrapolated from 10 m to a **200 m blending height** (above which it is
assumed spatially uniform) over a reference roughness $z_{0m}=0.1$ m, giving the
friction velocity $u_*$:

$$u_{200} = u_{10}\,\frac{\ln(200/0.1)}{\ln(10/0.1)},\qquad
u_* = \frac{k\,u_{200}}{\ln(200/0.1)}$$

where $k = 0.41$ is the von Kármán constant.

---

## Step 3 — Surface parameters

All from the masked Landsat bands ([`sources.surface_parameters`](../src/sebal/sources.py)).

**Broadband albedo** (Liang 2001) — fraction of solar radiation reflected:

$$\alpha = 0.356\,b_2 + 0.130\,b_4 + 0.373\,b_5 + 0.085\,b_6 + 0.072\,b_7 - 0.018$$

(blue, red, NIR, SWIR1, SWIR2; clipped to [0.05, 0.90]).

**NDVI** — vegetation greenness / cover:

$$\text{NDVI} = \frac{b_5 - b_4}{b_5 + b_4} = \frac{\text{NIR}-\text{Red}}{\text{NIR}+\text{Red}}$$

**Water mask** — open water is removed using MNDWI (water keeps energy budgets
that SEBAL's land formulation mishandles):

$$\text{MNDWI} = \frac{\text{Green}-\text{SWIR1}}{\text{Green}+\text{SWIR1}};\quad
\text{keep land where MNDWI} < 0$$

**Emissivity** — how efficiently the surface radiates thermal energy, from NDVI:

$$\varepsilon =
\begin{cases}
1.009 + 0.047\ln(\text{NDVI}) & \text{NDVI} \ge 0.16\\
0.95 & 0 < \text{NDVI} < 0.16\\
0.92 & \text{NDVI} \le 0
\end{cases}\quad\text{(clipped [0.90, 1.00])}$$

**Land Surface Temperature** $T_s$ from the thermal band (Step 1 scaling).

---

## Step 4 — Net radiation $R_n$ and soil heat flux $G_0$

### Net radiation
Energy absorbed = incoming shortwave not reflected + incoming longwave not
re-emitted ([`model.net_radiation_and_soil_flux`](../src/sebal/model.py)):

$$R_n = (1-\alpha)R_s^{\downarrow} + R_l^{\downarrow} - R_l^{\uparrow} - (1-\varepsilon)R_l^{\downarrow}$$

The outgoing longwave follows Stefan–Boltzmann, $R_l^{\uparrow} = \varepsilon\,\sigma\,T_s^4$
with $\sigma = 5.67\times10^{-8}$. The last term removes the reflected portion of
the incoming longwave, so this simplifies to:

$$R_n = (1-\alpha)R_s^{\downarrow} + \varepsilon R_l^{\downarrow} - \varepsilon\sigma T_s^4 \quad(\ge 0)$$

Physically: **dark, cool, vegetated** surfaces absorb the most net radiation.

### Soil heat flux
The fraction of $R_n$ conducted into the soil (Bastiaanssen 2000) — larger for
bare, hot soil; near zero under dense canopy:

$$\frac{G_0}{R_n} = \frac{T_s\,[^\circ\text{C}]}{\alpha}\,(0.0038\alpha + 0.0074\alpha^2)\,(1 - 0.98\,\text{NDVI}^4)$$

capped to the physical range $0 \le G_0 \le 0.5\,R_n$.

---

## Step 5 — Sensible heat flux $H$ (the heart of SEBAL)

$H$ is the energy heating the air. It can't be observed directly, so SEBAL
calibrates it from the imagery itself using two **anchor pixels**.

### 5a. Anchor pixels
- **Cold/wet pixel** — dense, well-watered vegetation (NDVI > 0.60, α > 0.10).
  Nearly all available energy goes to ET, so $H \approx 0$ and the near-surface
  air–surface temperature difference $dT \approx 0$. We take
  $T_{cold}$ = 5th-percentile LST of these pixels.
- **Hot/dry pixel** — bare soil (NDVI < 0.20, 0.10 < α < 0.35). No ET, so all
  available energy becomes sensible heat: $H_{hot} = R_n - G_0$. We take
  $T_{hot}$ = 95th-percentile LST.

### 5b. The dT–LST relationship
SEBAL assumes the surface-to-air temperature difference $dT$ is a **linear
function of LST**, anchored so $dT(T_{cold})=0$ and $dT(T_{hot})=dT_{hot}$:

$$dT = a\,T_s + b,\qquad a = \frac{dT_{hot}}{T_{hot}-T_{cold}},\quad b = -a\,T_{cold}$$

where $dT_{hot}$ is back-calculated at the hot pixel from its known $H_{hot}$:

$$dT_{hot} = \frac{H_{hot}\,r_{ah}}{\rho_{air} c_p},\qquad
H = \frac{\rho_{air} c_p\, dT}{r_{ah}}$$

with $c_p = 1004$ J kg⁻¹ K⁻¹ and $r_{ah}$ the aerodynamic resistance to heat
transport between $z_1=0.1$ m and $z_2=2$ m.

> This is why SEBAL is robust to LST bias: $dT$ depends on the *difference*
> between a pixel's LST and the anchor temperatures, so a uniform offset in LST
> cancels out.

### 5c. Atmospheric stability loop (Monin–Obukhov)
$r_{ah}$ itself depends on atmospheric stability, which depends on $H$ — a
circular dependency solved by **iterating to convergence** rather than a fixed
number of passes ([`model.stability_loop`](../src/sebal/model.py)). The loop runs
up to `max_iter = 10` times but **stops early** once the calibration has settled:
when the hot-pixel aerodynamic resistance $r_{ah}^{hot}$ changes by less than
`tol = 1 %` (fractional) between two consecutive iterations. This adaptively
spends just enough iterations for the scene at hand — typically only a handful —
instead of always running a hard-coded count, and the actual number used is
reported back as `n_iter`. Each iteration:

**1. Obukhov length** (stability scale; sign tells stable vs unstable):

$$L = \frac{-\rho_{air} c_p\, u_*^3\, T_{air}}{k\,g\,H}$$

**2. Stability corrections** $\psi$ — unstable ($L<0$, daytime convection) uses
Paulson (1970), stable ($L>0$) uses linear forms. With $x = (1 - 16z/L)^{1/4}$:

$$\psi_h = 2\ln\!\Big(\tfrac{x^2+1}{2}\Big),\qquad
\psi_m = 2\ln\!\Big(\tfrac{x+1}{2}\Big) + \ln\!\Big(\tfrac{x^2+1}{2}\Big) - 2\arctan x + \tfrac{\pi}{2}$$

$$\text{(stable)}\quad \psi_h = -\tfrac{5z}{L}\ (z=2),\qquad \psi_m = -\tfrac{5z}{L}\ (z=200)$$

**3. Update friction velocity and resistance:**

$$u_* = \frac{k\,u_{200}}{\ln(200/0.1) - \psi_m},\qquad
r_{ah} = \frac{\ln(2/0.1) - \psi_h}{u_*\,k}$$

(clamped to physical ranges), then recompute $dT$ and $H$. After convergence,
$H$ is clipped to [0, 700] W m⁻².

---

## Step 6 — Evaporative fraction → daily ETa

### Instantaneous latent heat (residual)

$$\lambda E = R_n - G_0 - H$$

### Evaporative fraction
The key to going from one instant to a daily total. $\Lambda$ — the share of
available energy used for ET — is nearly **constant through daylight hours**:

$$\Lambda = \frac{\lambda E}{R_n - G_0} = \frac{R_n - G_0 - H}{R_n - G_0}\quad\in[0,1]$$

### 24-hour net radiation
We can't use the instantaneous $R_n$ for a daily total, so we rebuild a daily
$R_n$ from solar geometry. Daily extraterrestrial radiation $R_a$ (FAO-56) from
day-of-year $J$ and latitude $\varphi$:

$$\delta = 0.409\sin\!\Big(\tfrac{2\pi J}{365}-1.39\Big),\quad
d_r = 1 + 0.033\cos\!\Big(\tfrac{2\pi J}{365}\Big),\quad
\omega_s = \arccos(-\tan\varphi\tan\delta)$$

$$R_a = \frac{24\cdot 60}{\pi}\,G_{sc}\,d_r\big[\omega_s\sin\varphi\sin\delta + \cos\varphi\cos\delta\sin\omega_s\big]\ \text{[MJ m}^{-2}\text{d}^{-1}]$$

with $G_{sc}=0.0820$. Clear-sky shortwave $R_s^{24}=0.75\,R_a$, then daily net
radiation (the $/0.0864$ converts MJ m⁻² d⁻¹ → W m⁻²; the 82.5 W m⁻² is a
representative net-longwave loss):

$$R_n^{24} = \frac{(1-\alpha)R_s^{24}}{0.0864} - 110\times0.75\ \text{[W m}^{-2}]$$

### Daily ET
Apply the conserved evaporative fraction to the daily net radiation and convert
latent-heat energy to a depth of water ($\lambda = 2.45\times10^6$ J kg⁻¹,
$\rho_w = 1000$ kg m⁻³, 86 400 s day⁻¹):

$$\boxed{\ \text{ETa} = \frac{\Lambda \, R_n^{24}\times 86400}{\lambda}\ \text{[mm day}^{-1}]\ }\quad\text{(clipped 0–15)}$$

This is the final SEBAL output, written to `output/<date>/sebal_et.tif`.

---

## FAO-56 reference ET₀ (validation only)

For an independent magnitude check we also compute the FAO-56 Penman–Monteith
reference ET₀ from ERA5-Land **daily** met ([`model.fao56_et0`](../src/sebal/model.py)):

$$ET_0 = \frac{0.408\,\Delta(R_n-G) + \gamma\frac{900}{T+273}u_2(e_s-e_a)}{\Delta + \gamma(1+0.34\,u_2)}$$

The implied crop coefficient $K_c = \text{ETa}/ET_0$ should stay below ~1.3 and
approach ~1.0 over well-watered vegetation — a physical sanity bound on the SEBAL
magnitude. See [README → Validation](../README.md#validation).

---

## Symbols & constants

| Symbol | Meaning | Value / units |
|--------|---------|---------------|
| $\sigma$ | Stefan–Boltzmann | $5.67\times10^{-8}$ W m⁻² K⁻⁴ |
| $c_p$ | specific heat of air | 1004 J kg⁻¹ K⁻¹ |
| $\lambda$ | latent heat of vaporisation | $2.45\times10^6$ J kg⁻¹ |
| $k$ | von Kármán constant | 0.41 |
| $g$ | gravity | 9.81 m s⁻² |
| $G_{sc}$ | solar constant | 0.0820 MJ m⁻² min⁻¹ |
| $\alpha$ | surface albedo | – |
| $\varepsilon$ | surface emissivity | – |
| $T_s$ | land surface temperature | K |
| $r_{ah}$ | aerodynamic resistance to heat | s m⁻¹ |
| $u_*$ | friction velocity | m s⁻¹ |
| $L$ | Obukhov length | m |
| $\Lambda$ | evaporative fraction | – |

Defaults (AOI, cloud threshold, overpass hour, anchor thresholds) live in
[`src/sebal/config.py`](../src/sebal/config.py).

---

## Assumptions & limitations

1. **Anchor pixels must exist in view** — the AOI needs both a dry-bare extreme
   and a wet-vegetated extreme. If not, widen `--buffer-deg`.
2. **Evaporative fraction is constant during the day** — true for clear-sky
   conditions; introduces ~10–20 % error on individual days.
3. **Daily $R_n$ is a clear-sky approximation** (`0.75·Ra`, fixed net longwave) —
   reasonable on the clear scenes SEBAL requires, but the largest simplification.
4. **Fixed roughness $z_{0m}=0.1$ m everywhere** — does not vary with canopy
   height; biases the aerodynamic resistance over tall vegetation.
5. **ERA5 forcing is applied uniformly over the AOI** (single point) — negligible
   over a ~16 km box.

---

## References

- Bastiaanssen, W.G.M. et al. (1998). *The Surface Energy Balance Algorithm for
  Land (SEBAL): Part 1 Formulation; Part 2 Validation.* J. Hydrology 212–213.
- Bastiaanssen, W.G.M. (2000). *SEBAL-based sensible and latent heat fluxes in
  the irrigated Gediz Basin, Turkey.* J. Hydrology 229.
- Allen, R.G. et al. (2011). *Satellite-based ET (SEBAL & METRIC).* Hydrol. Proc. 25.
- Liang, S. (2001). *Narrowband to broadband conversions of land surface albedo.*
  Remote Sens. Environ. 76.
- Paulson, C.A. (1970). *The mathematical representation of wind speed and
  temperature profiles in the unstable atmospheric surface layer.* J. Appl. Meteor. 9.
- Allen, R.G. et al. (1998). *Crop evapotranspiration — FAO Irrigation & Drainage
  Paper 56.* FAO, Rome.

See also the original methodology brief and GEE notebook in
[`reference/`](../reference/).
