"""Physical constants and default run configuration for SEBAL."""

from __future__ import annotations

# --- Physical constants (identical to the reference GEE notebook) -----------
SIGMA = 5.67e-8        # Stefan-Boltzmann                [W m-2 K-4]
CP = 1004.0            # specific heat of air            [J kg-1 K-1]
LAMBDA_VAP = 2.45e6    # latent heat of vaporisation     [J kg-1]
K_VON = 0.41           # von Karman constant             [-]
G_GRAV = 9.81          # gravity                         [m s-2]

# --- FAO-56 reference-ET constants ------------------------------------------
GSC = 0.0820           # solar constant                  [MJ m-2 min-1]
SIGMA_DAY = 4.903e-9   # Stefan-Boltzmann (daily)        [MJ K-4 m-2 day-1]

# --- Landsat Collection-2 Level-2 scaling (USGS) ----------------------------
SR_SCALE, SR_OFFSET = 0.0000275, -0.2      # surface reflectance
ST_SCALE, ST_OFFSET = 0.00341802, 149.0    # surface temperature [K]

# --- Endpoints --------------------------------------------------------------
PC_STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"

# --- Default AOI / run settings (Madhya Pradesh, India) ---------------------
DEFAULT_LON = 77.32549
DEFAULT_LAT = 24.65517
DEFAULT_BUFFER_DEG = 0.15      # AOI half-width (~16 km)
DEFAULT_MAX_CLOUD = 5.0        # %
DEFAULT_OVERPASS_HOUR_UTC = 5  # Landsat overpass (India ~05 UTC)
DEFAULT_ELEV_M = 400.0         # AOI elevation for FAO-56 Rso

# --- Anchor-pixel selection thresholds --------------------------------------
COLD_NDVI, COLD_ALB = 0.60, 0.10
HOT_NDVI = 0.20
HOT_ALB_LO, HOT_ALB_HI = 0.10, 0.35

# --- Display ----------------------------------------------------------------
ET_PALETTE = ["#8B0000", "#FF4500", "#FFFF00", "#00FF00", "#000080"]
