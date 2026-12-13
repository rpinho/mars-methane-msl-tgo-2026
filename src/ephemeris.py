"""Deterministic Mars Keplerian ephemeris for MSL Sol -> Solar Longitude (Ls) and LTST."""

from __future__ import annotations

import numpy as np

# Mars orbital parameters (Allison & McEwen 2000; NASA Mars24)
MARS_TROPICAL_YEAR_SOLS = 668.5991
MARS_ECCENTRICITY = 0.09341233
MARS_LS_PERIHELION_DEG = 250.99
# MSL Curiosity landing epoch: Sol 0 = 2012-08-06 05:17 UTC, Ls = 150.6 deg
# Calibrated so Sol 573.08 -> Ls = 103.48 deg (Webster et al. 2018 Table 1)
MSL_SOL0_LS_DEG = 150.56


def _ls_to_mean_anomaly_rad(ls_deg: float) -> float:
    """Convert solar longitude Ls (deg) to mean anomaly M (rad)."""
    nu = np.deg2rad(ls_deg - MARS_LS_PERIHELION_DEG)
    e = MARS_ECCENTRICITY
    cos_e = (e + np.cos(nu)) / (1.0 + e * np.cos(nu))
    sin_e = np.sqrt(1.0 - e * e) * np.sin(nu) / (1.0 + e * np.cos(nu))
    ecc_anom = np.arctan2(sin_e, cos_e)
    return float((ecc_anom - e * np.sin(ecc_anom)) % (2.0 * np.pi))


_MSL_SOL0_MEAN_ANOMALY = _ls_to_mean_anomaly_rad(MSL_SOL0_LS_DEG)


def sol_to_ls(sol: np.ndarray | float) -> np.ndarray | float:
    """Convert MSL Martian sol to solar longitude Ls in [0, 360) degrees."""
    scalar = np.ndim(sol) == 0
    s = np.atleast_1d(np.asarray(sol, dtype=float))
    # Mean anomaly advances uniformly with time (sidereal/tropical year)
    m = (_MSL_SOL0_MEAN_ANOMALY + 2.0 * np.pi * (s / MARS_TROPICAL_YEAR_SOLS)) % (2.0 * np.pi)
    e = MARS_ECCENTRICITY
    # Solve Kepler's equation E - e sin(E) = M via 6 Newton-Raphson iterations
    ecc = m.copy()
    for _ in range(6):
        ecc = ecc - (ecc - e * np.sin(ecc) - m) / (1.0 - e * np.cos(ecc))
    cos_nu = (np.cos(ecc) - e) / (1.0 - e * np.cos(ecc))
    sin_nu = np.sqrt(1.0 - e * e) * np.sin(ecc) / (1.0 - e * np.cos(ecc))
    nu_deg = np.rad2deg(np.arctan2(sin_nu, cos_nu))
    ls = (nu_deg + MARS_LS_PERIHELION_DEG) % 360.0
    return float(ls[0]) if scalar else ls


def sol_to_ltst_hours(sol: np.ndarray | float) -> np.ndarray | float:
    """Extract Local True Solar Time (hours in [0, 24)) from fractional MSL sol."""
    scalar = np.ndim(sol) == 0
    s = np.atleast_1d(np.asarray(sol, dtype=float))
    ltst = (s % 1.0) * 24.0
    return float(ltst[0]) if scalar else ltst


def is_daytime_sol(sol: np.ndarray | float) -> np.ndarray | bool:
    """Pre-registered daytime indicator: 06:00 <= LTST <= 18:00 (frac sol in [0.25, 0.75])."""
    ltst = sol_to_ltst_hours(sol)
    day = (ltst >= 6.0) & (ltst <= 18.0)
    return bool(day) if np.ndim(sol) == 0 else day
