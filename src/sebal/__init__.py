"""SEBAL evapotranspiration toolkit (Planetary Computer Landsat 9 + CDS ERA5-Land).

Modules
-------
config      physical constants and default AOI / run settings
sources     data access: Landsat 9 (PC), ERA5-Land (CDS), MODIS (PC), ECOSTRESS (Earthdata)
model       SEBAL surface energy balance + daily ETa, and FAO-56 reference ET0
validation  internal diagnostics, MODIS / ET0 / ECOSTRESS cross-checks
viz         map and comparison plotting + Landsat / ECOSTRESS image savers
"""

__version__ = "1.0.0"
