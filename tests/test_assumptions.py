"""Executable proofs and counterexamples for every assumption in ASSUMPTIONS.md."""

from __future__ import annotations

import numpy as np

from src.models import (
    MARS_SURFACE_AREA_M2,
    SOL_SECONDS,
    model_a_global_ch4_ppbv,
    model_a_microseepage_flux,
    model_a_tgo_compatibility_bounds,
    model_b_eddy_diffusion_check,
)


def test_assumption_a1_pbl_height_10x_flux_sensitivity():
    """Counterexample A1: 10x nocturnal PBL height change scales inferred microseepage flux by exactly 10x."""
    f50 = model_a_microseepage_flux(0.41, h_night_m=50.0, tau_night_hr=10.0)
    f500 = model_a_microseepage_flux(0.41, h_night_m=500.0, tau_night_hr=10.0)
    assert np.isclose(f50["flux_mol_m2_s"], 1.5748e11, rtol=0.02)
    assert np.isclose(f50["flux_kg_m2_sol"], 3.724e-10, rtol=0.02)
    assert np.isclose(f500["flux_mol_m2_s"] / f50["flux_mol_m2_s"], 10.0, rtol=1e-12)


def test_assumption_a2_fast_sink_horizontal_attenuation_counterexample():
    """Counterexample A2: tau_chem=1 sol with K_h=1e6 m^2/s gives L_decay ~ 298 km, attenuating 2000 km by ~1e-3."""
    k_h = 1e6
    l_decay_km = np.sqrt(k_h * SOL_SECONDS) / 1e3
    atten = np.exp(-2000.0 / l_decay_km)
    assert np.isclose(l_decay_km, 297.95, rtol=0.02)
    assert np.isclose(atten, 1.216e-3, rtol=0.02)


def test_assumption_a3_photolytic_lifetime_incompatibility_proof():
    """Proof A3: Continuous seepage at MSL C0=0.41 ppbv under tau_photo=160 MY violates TGO < 0.020 ppbv."""
    bounds = model_a_tgo_compatibility_bounds(0.41, u_tgo_ppbv=0.020, h_night_m=50.0, tau_night_hr=10.0, tau_photo_my=160.0)
    assert np.isclose(bounds["c_glob_ppbv_if_global_photolytic"], 623.4, rtol=0.02)
    assert np.isclose(bounds["c_glob_ppbv_if_gale_only_photolytic"], 0.1162, rtol=0.02)
    assert np.isclose(bounds["max_f_emit_at_photolytic_300yr"], 3.208e-5, rtol=0.02)
    assert np.isclose(bounds["max_tau_chem_my_if_gale_only"], 27.53, rtol=0.02)
    # Exact 154 km circular crater area sensitivity (pi * 77^2 = 1.8627e4 km^2)
    bounds_circ = model_a_tgo_compatibility_bounds(
        0.41, u_tgo_ppbv=0.020, h_night_m=50.0, tau_night_hr=10.0, tau_photo_my=160.0, gale_area_km2=float(np.pi * 77.0**2)
    )
    assert np.isclose(bounds_circ["c_glob_ppbv_if_gale_only_photolytic"], 0.0802, rtol=0.02)
    assert np.isclose(bounds_circ["max_tau_chem_my_if_gale_only"], 39.91, rtol=0.02)


def test_assumption_a5_correlated_lines_quadrature_sem_counterexample():
    """Counterexample A5: Positive line correlation rho=0.5 makes Excel quadrature SEM underestimate true SEM by 29%."""
    sigma = 20.0
    rho = 0.5
    n = 26
    true_sem = np.sqrt((3.0 * sigma**2 + 6.0 * rho * sigma**2) / (16.0 * n))
    quad_sem = np.sqrt((3.0 * sigma**2) / (16.0 * n))
    ratio = quad_sem / true_sem
    assert np.isclose(ratio, 1.0 / np.sqrt(2.0), rtol=1e-12)


def test_assumption_a6_ef_variation_bounded_seasonal_amplitude():
    """Proof A6: +-10% multiplicative EF/pressure variation induces <= 0.10 apparent seasonal amplitude."""
    ls = np.linspace(0.0, 2.0 * np.pi, 360, endpoint=False)
    y = 0.41 * (1.0 + 0.10 * np.cos(ls))
    a_apparent = (np.max(y) - np.min(y)) / (np.max(y) + np.min(y))
    assert np.isclose(a_apparent, 0.10, atol=1e-12)


def test_model_b_eddy_diffusion_post_2019_spike_consistency():
    """Verify 2D eddy-diffusion formula for a small Gale plume (~10 tonnes) 4 days later at 2000 km."""
    c_ppbv = model_b_eddy_diffusion_check(plume_mass_tonnes=10.0, distance_km=2000.0, dt_days=4.0, k_h_m2_s=1e6)
    assert c_ppbv < 0.013  # Consistent with Montmessin 2021 orbit 7067 13 pptv upper limit
