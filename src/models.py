"""Three genuinely independent physical/statistical models + Null baselines for Mars CH4."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.special import erfcx, gammaln, log_ndtr, logsumexp
from scipy.stats import qmc

# Physical constants for Mars atmosphere (Gale Crater & global)
MARS_SURFACE_AREA_M2 = 1.448e14  # 144.8 million km^2
MARS_ATM_MASS_KG = 2.5e16
MARS_MEAN_MOLAR_MASS = 43.34  # g/mol (CO2-dominated)
CH4_MOLAR_MASS = 16.04  # g/mol
N_AVOGADRO = 6.02214076e23
K_BOLTZMANN = 1.380649e-23
SOL_SECONDS = 88775.244
MARS_YEAR_SOLS = 668.5991
MARS_YEAR_SECONDS = MARS_YEAR_SOLS * SOL_SECONDS
EARTH_YEAR_SECONDS = 365.25 * 86400.0
# Global mean atmospheric column density (molecules / m^2)
MARS_GLOBAL_COL_DENSITY = (MARS_ATM_MASS_KG / MARS_SURFACE_AREA_M2) / (MARS_MEAN_MOLAR_MASS * 1e-3) * N_AVOGADRO
# Surface number density at Gale Crater (P=8.4 mbar = 840 Pa, T=220 K)
GALE_SURFACE_NUM_DENSITY = 840.0 / (K_BOLTZMANN * 220.0)


def log_tgo_upper_limit(c_glob_ppbv: np.ndarray | float, u_tgo_ppbv: float) -> np.ndarray | float:
    """One-sided Gaussian upper-limit log-likelihood for TGO non-detection at 1-sigma U_TGO."""
    c_pos = np.maximum(0.0, c_glob_ppbv)
    return -0.5 * (c_pos / u_tgo_ppbv) ** 2


def emg_logpdf(y: np.ndarray, mu: np.ndarray, sigma: np.ndarray, scale: np.ndarray) -> np.ndarray:
    """Numerically exact log-PDF of Exponentially-Modified Gaussian (mu + Exp(scale) + N(0, sigma^2))."""
    dx = y - mu
    inv_scale = 1.0 / scale
    u = (sigma * inv_scale - dx / sigma) / np.sqrt(2.0)
    log_norm = -np.log(2.0 * scale)

    out = np.empty_like(u, dtype=float)
    pos = u >= 0.0
    if np.any(pos):
        # Exact identity: sigma^2/(2*scale^2) - dx/scale - u^2 = -dx^2/(2*sigma^2)
        out[pos] = log_norm[pos] - 0.5 * (dx[pos] / sigma[pos]) ** 2 + np.log(np.maximum(erfcx(u[pos]), 1e-300))
    if np.any(~pos):
        u_neg = u[~pos]
        # erfc(u_neg) = 2 - exp(-u_neg^2) * erfcx(-u_neg)
        erfc_val = 2.0 - np.exp(-u_neg * u_neg) * erfcx(-u_neg)
        out[~pos] = (
            log_norm[~pos]
            + 0.5 * (sigma[~pos] * inv_scale[~pos]) ** 2
            - dx[~pos] * inv_scale[~pos]
            + np.log(np.maximum(erfc_val, 1e-300))
        )
    return out


def _sobol_unit_cube(dim: int, n_pow2: int = 16384, seed: int = 20261213) -> np.ndarray:
    """Deterministic Sobol quasi-Monte Carlo samples in (0, 1)^dim."""
    m = int(round(np.log2(n_pow2)))
    if 2**m != n_pow2:
        raise ValueError("n_pow2 must be a power of 2")
    sampler = qmc.Sobol(d=dim, scramble=True, seed=seed)
    u = sampler.random_base2(m=m)
    return np.clip(u, 1e-12, 1.0 - 1e-12)


# ==============================================================================
# Null Baselines (M0_zero, M0_const)
# ==============================================================================


def evidence_null_zero(y: np.ndarray, sigma: np.ndarray, u_tgo_ppbv: float | None = None) -> dict[str, float]:
    """M0_zero: mu_i = 0 (no Martian CH4; C_glob = 0)."""
    y = np.asarray(y, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    ll = float(np.sum(-0.5 * np.log(2.0 * np.pi * sigma**2) - 0.5 * (y / sigma) ** 2))
    # C_glob = 0 gives log_tgo = 0
    return {"logZ": ll, "chi2": float(np.sum((y / sigma) ** 2)), "n": len(y)}


def evidence_null_const(
    y: np.ndarray,
    sigma: np.ndarray,
    c0_max: float = 3.0,
    u_tgo_ppbv: float | None = None,
    n_grid: int = 4096,
) -> dict[str, float]:
    """M0_const: mu_i = c0 ~ Uniform(0, c0_max); if u_tgo_ppbv set, C_glob = c0."""
    y = np.asarray(y, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    c0 = np.linspace(0.0, c0_max, n_grid)
    dc = c0[1] - c0[0]
    ll_msl = np.sum(-0.5 * np.log(2.0 * np.pi * sigma[None, :] ** 2) - 0.5 * ((y[None, :] - c0[:, None]) / sigma[None, :]) ** 2, axis=1)
    ll = ll_msl.copy()
    if u_tgo_ppbv is not None:
        ll = ll + log_tgo_upper_limit(c0, u_tgo_ppbv)
    # Trapezoidal integration over Uniform(0, c0_max)
    log_weights = np.log(np.full(n_grid, dc / c0_max))
    log_weights[0] -= np.log(2.0)
    log_weights[-1] -= np.log(2.0)
    log_z = float(logsumexp(ll + log_weights))
    post = np.exp(ll + log_weights - log_z)
    c0_mean = float(np.sum(post * c0))
    c0_sd = float(np.sqrt(np.sum(post * (c0 - c0_mean) ** 2)))
    return {"logZ": log_z, "c0_mean": c0_mean, "c0_sd": c0_sd, "c0_map": float(c0[np.argmax(ll)])}


# ==============================================================================
# Model A: Diurnal PBL Trapping + Seasonally Modulated Continuous Microseepage
# ==============================================================================


def model_a_predict(
    ls_deg: np.ndarray,
    is_day: np.ndarray,
    c0: np.ndarray | float,
    a_s: np.ndarray | float,
    phi_s: np.ndarray | float,
    r_dn: np.ndarray | float,
) -> np.ndarray:
    """Predict SAM-TLS surface CH4 (ppbv) under Model A."""
    ls_rad = np.deg2rad(ls_deg)
    seasonal = 1.0 + a_s * np.cos(ls_rad - phi_s)
    diurnal = np.where(is_day, 1.0 / r_dn, 1.0)
    return c0 * seasonal * diurnal


def _log_phi_diff(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Numerically stable log(Phi(b) - Phi(a)) for b > a using log_ndtr."""
    # For a > 0, use symmetry Phi(b) - Phi(a) = Phi(-a) - Phi(-b) so arguments stay negative (no cancellation)
    use_neg = a > 0.0
    x_hi = np.where(use_neg, -a, b)
    x_lo = np.where(use_neg, -b, a)
    l_hi = log_ndtr(x_hi)
    l_lo = log_ndtr(x_lo)
    # log(exp(l_hi) - exp(l_lo)) = l_hi + log1p(-exp(l_lo - l_hi))
    diff = np.minimum(l_lo - l_hi, -1e-15)
    return l_hi + np.log(-np.expm1(diff))


def evidence_model_a(
    y: np.ndarray,
    sigma: np.ndarray,
    ls_deg: np.ndarray,
    is_day: np.ndarray,
    c0_max: float = 3.0,
    r_dn_max: float = 50.0,
    n_qmc: int = 16384,
    seed: int = 20261213,
    seasonal_only: bool = False,
) -> dict[str, Any]:
    """Compute Bayesian evidence & posterior moments for Model A.

    Analytically integrates out linear amplitude C0 ~ Uniform(0, c0_max) for every
    Sobol QMC draw of (A_s, phi_s, ln R_dn), eliminating Monte Carlo variance in C0.
    """
    y = np.asarray(y, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    ls_rad = np.deg2rad(np.asarray(ls_deg, dtype=float))
    is_day = np.asarray(is_day, dtype=bool)
    w_diag = 1.0 / (sigma**2)

    dim = 2 if seasonal_only else 3
    u = _sobol_unit_cube(dim=dim, n_pow2=n_qmc, seed=seed)
    a_s = u[:, 0]
    phi_s = u[:, 1] * (2.0 * np.pi)
    if seasonal_only:
        log_r_dn = np.zeros(n_qmc)
        r_dn = np.ones(n_qmc)
    else:
        log_r_dn = u[:, 2] * np.log(r_dn_max)
        r_dn = np.exp(log_r_dn)

    # Basis vector g(A_s, phi_s, R_dn): shape (n_qmc, N)
    seasonal = 1.0 + a_s[:, None] * np.cos(ls_rad[None, :] - phi_s[:, None])
    diurnal = np.where(is_day[None, :], 1.0 / r_dn[:, None], 1.0)
    g = seasonal * diurnal

    s_gg = np.sum(g * g * w_diag[None, :], axis=1)
    s_gy = np.sum(g * (y * w_diag)[None, :], axis=1)
    s_yy = float(np.sum(y * y * w_diag))

    c0_hat = s_gy / s_gg
    s_c = 1.0 / np.sqrt(s_gg)

    a_lim = (0.0 - c0_hat) / s_c
    b_lim = (c0_max - c0_hat) / s_c
    log_trunc = _log_phi_diff(a_lim, b_lim)

    const_term = -0.5 * np.sum(np.log(2.0 * np.pi * sigma**2)) - np.log(c0_max)
    ll_marg = const_term - 0.5 * (s_yy - (s_gy * s_gy) / s_gg) + 0.5 * np.log(2.0 * np.pi / s_gg) + log_trunc

    log_z = float(logsumexp(ll_marg) - np.log(n_qmc))
    w = np.exp(ll_marg - logsumexp(ll_marg))

    c0_cond = np.clip(c0_hat, 0.0, c0_max)
    c0_mean = float(np.sum(w * c0_cond))
    a_s_mean = float(np.sum(w * a_s))
    a_s_sd = float(np.sqrt(np.sum(w * (a_s - a_s_mean) ** 2)))
    phi_mean = float(np.arctan2(np.sum(w * np.sin(phi_s)), np.sum(w * np.cos(phi_s))) % (2.0 * np.pi))
    log_r_mean = float(np.sum(w * log_r_dn))
    log_r_sd = float(np.sqrt(np.sum(w * (log_r_dn - log_r_mean) ** 2)))

    best_idx = int(np.argmax(ll_marg))
    return {
        "logZ": log_z,
        "c0_mean": c0_mean,
        "a_s_mean": a_s_mean,
        "a_s_sd": a_s_sd,
        "phi_s_deg_mean": float(np.rad2deg(phi_mean)),
        "r_dn_geom_mean": float(np.exp(log_r_mean)),
        "log_r_dn_sd": log_r_sd,
        "r_dn_q05": _weighted_quantile(r_dn, w, 0.05),
        "r_dn_q50": _weighted_quantile(r_dn, w, 0.50),
        "r_dn_q95": _weighted_quantile(r_dn, w, 0.95),
        "ll_max": float(ll_marg[best_idx]),
        "map_params": {
            "c0": float(c0_cond[best_idx]),
            "a_s": float(a_s[best_idx]),
            "phi_s_deg": float(np.rad2deg(phi_s[best_idx])),
            "r_dn": float(r_dn[best_idx]),
        },
    }


def _weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float) -> float:
    order = np.argsort(values)
    v = values[order]
    cdf = np.cumsum(weights[order])
    cdf /= cdf[-1]
    return float(np.interp(q, cdf, v))


def model_a_microseepage_flux(
    c0_ppbv: float,
    h_night_m: float = 50.0,
    tau_night_hr: float = 10.0,
) -> dict[str, float]:
    """Map nocturnal surface concentration C0 (ppbv) to Gale microseepage flux F0."""
    # F0 = C0 * n_atm * h_night / tau_night [molecules m^-2 s^-1]
    tau_s = tau_night_hr * 3600.0
    f_mol_m2_s = (c0_ppbv * 1e-9) * GALE_SURFACE_NUM_DENSITY * h_night_m / tau_s
    f_kg_m2_s = f_mol_m2_s * (CH4_MOLAR_MASS * 1e-3 / N_AVOGADRO)
    f_kg_m2_sol = f_kg_m2_s * SOL_SECONDS
    f_tonnes_km2_eyr = f_kg_m2_s * 1e6 * EARTH_YEAR_SECONDS / 1e3
    return {
        "flux_mol_m2_s": float(f_mol_m2_s),
        "flux_kg_m2_s": float(f_kg_m2_s),
        "flux_kg_m2_sol": float(f_kg_m2_sol),
        "flux_tonnes_km2_earth_yr": float(f_tonnes_km2_eyr),
    }


def model_a_global_ch4_ppbv(
    flux_mol_m2_s: float,
    f_emit: float,
    tau_chem_my: float,
) -> float:
    """Steady-state global column CH4 (ppbv) given active area fraction f_emit and lifetime tau_chem (MY)."""
    tau_s = tau_chem_my * MARS_YEAR_SECONDS
    col_ch4 = f_emit * flux_mol_m2_s * tau_s
    return float((col_ch4 / MARS_GLOBAL_COL_DENSITY) * 1e9)


def model_a_tgo_compatibility_bounds(
    c0_ppbv: float,
    u_tgo_ppbv: float = 0.020,
    h_night_m: float = 50.0,
    tau_night_hr: float = 10.0,
    tau_photo_my: float = 160.0,
    gale_area_km2: float = 2.7e4,
) -> dict[str, float]:
    """Compute exact (f_emit, tau_chem) compatibility limits where C_glob <= U_TGO."""
    flux = model_a_microseepage_flux(c0_ppbv, h_night_m=h_night_m, tau_night_hr=tau_night_hr)
    f_mol = flux["flux_mol_m2_s"]
    # C_glob <= U_TGO  <=>  f_emit * tau_chem_my <= (U_TGO * 1e-9 * N_col) / (f_mol * MARS_YEAR_SECONDS)
    max_product_f_tau = (u_tgo_ppbv * 1e-9 * MARS_GLOBAL_COL_DENSITY) / (max(f_mol, 1e-30) * MARS_YEAR_SECONDS)
    f_gale = gale_area_km2 / (MARS_SURFACE_AREA_M2 * 1e-6)
    return {
        "flux_mol_m2_s": f_mol,
        "flux_kg_m2_sol": flux["flux_kg_m2_sol"],
        "flux_tonnes_km2_earth_yr": flux["flux_tonnes_km2_earth_yr"],
        "max_f_emit_times_tau_my": float(max_product_f_tau),
        "max_f_emit_at_photolytic_300yr": float(max_product_f_tau / tau_photo_my),
        "max_tau_chem_my_if_gale_only": float(max_product_f_tau / f_gale),
        "max_tau_chem_my_if_global": float(max_product_f_tau),
        "gale_area_fraction": float(f_gale),
        "c_glob_ppbv_if_gale_only_photolytic": model_a_global_ch4_ppbv(f_mol, f_gale, tau_photo_my),
        "c_glob_ppbv_if_global_photolytic": model_a_global_ch4_ppbv(f_mol, 1.0, tau_photo_my),
    }


# ==============================================================================
# Model B: Episodic Poisson-Plume + Global Eddy-Diffusion Mixing Model
# ==============================================================================


def evidence_model_b(
    y: np.ndarray,
    sigma: np.ndarray,
    n_spikes: int = 2,
    monitoring_span_my: float = 6.134,
    spike_detect_eff: float = 0.5,
    u_tgo_ppbv: float | None = None,
    n_qmc: int = 16384,
    seed: int = 20261214,
    include_spike_count: bool = True,
) -> dict[str, Any]:
    """Compute Bayesian evidence & posterior moments for Model B (Episodic Poisson-Plume).

    Priors:
      sqrt(lambda [MY^-1]) ~ Uniform(sqrt(0.05), sqrt(20.0))  [exact Poisson Jeffreys prior pi(lambda) ~ lambda^(-1/2)]
      C_glob [ppbv]        ~ Uniform(0.0, 1.0)
      ln(C_tail [ppbv])    ~ Uniform(ln(0.1), ln(20.0))
      ln(tau_local [sol])  ~ Uniform(ln(1.0), ln(150.0))

    When u_tgo_ppbv is provided, importance-samples C_glob on [0, min(1.0, 8*u_tgo_ppbv)]
    with exact prior-volume correction log(c_glob_hi / 1.0) (truncation tail < 1e-14).
    """
    y = np.asarray(y, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    u = _sobol_unit_cube(dim=4, n_pow2=n_qmc, seed=seed)

    # Exact Poisson Jeffreys prior: pi(lambda) proportional to lambda^(-1/2) => sqrt(lambda) ~ Uniform
    sqrt_lam = np.sqrt(0.05) + u[:, 0] * (np.sqrt(20.0) - np.sqrt(0.05))
    lam = sqrt_lam * sqrt_lam
    c_glob_hi = 1.0 if u_tgo_ppbv is None else min(1.0, 8.0 * u_tgo_ppbv)
    log_prior_vol_corr = float(np.log(c_glob_hi))
    c_glob = u[:, 1] * c_glob_hi
    log_c_tail = np.log(0.1) + u[:, 2] * (np.log(20.0) - np.log(0.1))
    c_tail = np.exp(log_c_tail)
    log_tau = np.log(1.0) + u[:, 3] * (np.log(150.0) - np.log(1.0))
    tau_local = np.exp(log_tau)

    # Probability an enriched run hits an active plume tail
    p_hit = 1.0 - np.exp(-lam * tau_local / MARS_YEAR_SOLS)
    p_hit = np.clip(p_hit, 1e-12, 1.0 - 1e-12)

    # Component 0: Gaussian background N(c_glob, sigma_i^2)
    ll_bg = -0.5 * np.log(2.0 * np.pi * sigma[None, :] ** 2) - 0.5 * ((y[None, :] - c_glob[:, None]) / sigma[None, :]) ** 2
    # Component 1: EMG plume tail c_glob + Exp(c_tail) + N(0, sigma_i^2)
    ll_tail = emg_logpdf(
        np.broadcast_to(y[None, :], (n_qmc, len(y))),
        np.broadcast_to(c_glob[:, None], (n_qmc, len(y))),
        np.broadcast_to(sigma[None, :], (n_qmc, len(y))),
        np.broadcast_to(c_tail[:, None], (n_qmc, len(y))),
    )

    # Mixture log-likelihood per observation
    ll_obs = np.logaddexp(np.log(1.0 - p_hit)[:, None] + ll_bg, np.log(p_hit)[:, None] + ll_tail)
    ll = np.sum(ll_obs, axis=1)

    if include_spike_count:
        # Poisson likelihood for observed direct-ingest spikes
        mu_spikes = lam * monitoring_span_my * spike_detect_eff
        ll_pois = n_spikes * np.log(np.maximum(mu_spikes, 1e-30)) - mu_spikes - gammaln(n_spikes + 1.0)
        ll = ll + ll_pois

    if u_tgo_ppbv is not None:
        ll = ll + log_tgo_upper_limit(c_glob, u_tgo_ppbv)

    log_z = float(logsumexp(ll) - np.log(n_qmc) + log_prior_vol_corr)
    w = np.exp(ll - logsumexp(ll))
    ess = float(1.0 / np.sum(w * w))

    lam_mean = float(np.sum(w * lam))
    lam_med = _weighted_quantile(lam, w, 0.50)
    c_glob_mean = float(np.sum(w * c_glob))
    c_tail_mean = float(np.sum(w * c_tail))
    tau_med = _weighted_quantile(tau_local, w, 0.50)
    p_hit_mean = float(np.sum(w * p_hit))
    best_idx = int(np.argmax(ll))

    return {
        "logZ": log_z,
        "ess": ess,
        "lambda_mean_my": lam_mean,
        "lambda_med_my": lam_med,
        "lambda_q05_my": _weighted_quantile(lam, w, 0.05),
        "lambda_q95_my": _weighted_quantile(lam, w, 0.95),
        "c_glob_mean_ppbv": c_glob_mean,
        "c_tail_mean_ppbv": c_tail_mean,
        "tau_local_med_sols": tau_med,
        "p_hit_mean": p_hit_mean,
        "ll_max": float(ll[best_idx]),
    }


def model_b_eddy_diffusion_check(
    plume_mass_tonnes: float,
    distance_km: float = 2000.0,
    dt_days: float = 4.0,
    k_h_m2_s: float = 1e6,
    h_mix_m: float = 10000.0,
) -> float:
    """2D horizontal eddy-diffusion concentration (ppbv) at distance r and time dt after point release."""
    r_m = distance_km * 1e3
    dt_s = dt_days * 86400.0
    m_kg = plume_mass_tonnes * 1e3
    # Surface density of CH4 (kg / m^2)
    sigma_ch4 = (m_kg / (4.0 * np.pi * k_h_m2_s * dt_s)) * np.exp(-(r_m * r_m) / (4.0 * k_h_m2_s * dt_s))
    # Atmospheric column mass in mixing layer H_mix (approximate exponential scale height ~10.8 km)
    col_atm_kg_m2 = (MARS_ATM_MASS_KG / MARS_SURFACE_AREA_M2) * (1.0 - np.exp(-h_mix_m / 10800.0))
    mass_ratio = sigma_ch4 / col_atm_kg_m2
    vmr_ppbv = mass_ratio * (MARS_MEAN_MOLAR_MASS / CH4_MOLAR_MASS) * 1e9
    return float(vmr_ppbv)


# ==============================================================================
# Model C: Instrument Foreoptics / Enrichment-Cell Memory & Drift Nuisance Model
# ==============================================================================


def build_nuisance_design_matrix(
    sol: np.ndarray,
    delta_fop_mbar: np.ndarray,
    fop_mean_mbar: np.ndarray,
    delta_fot_c: np.ndarray,
    delta_lpt_slope_c_hr: np.ndarray,
    prev_signal: np.ndarray,
    dt_prev_sols: np.ndarray,
    tau_mem_sols: float = 50.0,
    include_intercept: bool = True,
) -> tuple[np.ndarray, list[str]]:
    """Construct standardized nuisance covariate matrix X for Model C."""
    sol = np.asarray(sol, dtype=float)
    n = len(sol)
    mem_term = np.asarray(prev_signal, dtype=float) * np.exp(-np.asarray(dt_prev_sols, dtype=float) / tau_mem_sols)

    raw_cols = [
        ("delta_fop", np.asarray(delta_fop_mbar, dtype=float)),
        ("fop_mean", np.asarray(fop_mean_mbar, dtype=float)),
        ("delta_fot", np.asarray(delta_fot_c, dtype=float)),
        ("delta_lpt_slope", np.asarray(delta_lpt_slope_c_hr, dtype=float)),
        ("sol_drift", (sol - np.mean(sol)) / 1000.0),
        ("cell_memory", mem_term),
    ]

    cols = []
    names = []
    if include_intercept:
        cols.append(np.ones(n, dtype=float))
        names.append("intercept")

    for name, vec in raw_cols:
        v = vec - np.mean(vec)
        sd = float(np.std(v))
        if sd > 1e-12:
            cols.append(v / sd)
            names.append(name)
        else:
            cols.append(np.zeros(n, dtype=float))
            names.append(name)

    return np.column_stack(cols), names


def evidence_model_c(
    y: np.ndarray,
    sigma: np.ndarray,
    X: np.ndarray,
    prior_sd_intercept: float = 1.0,
    prior_sd_slopes: float = 0.5,
    has_intercept: bool = True,
) -> dict[str, Any]:
    """Exact analytical Bayesian evidence for Linear-Gaussian Instrument Nuisance Model C."""
    y = np.asarray(y, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    X = np.asarray(X, dtype=float)
    n, p = X.shape

    prior_sds = np.full(p, prior_sd_slopes, dtype=float)
    if has_intercept:
        prior_sds[0] = prior_sd_intercept

    w_diag = 1.0 / (sigma**2)
    XtW = X.T * w_diag[None, :]
    A = np.diag(1.0 / (prior_sds**2)) + XtW @ X
    L = np.linalg.cholesky(A)
    logdet_A = 2.0 * float(np.sum(np.log(np.diag(L))))

    b = XtW @ y
    # Solve A * beta_post = b via Cholesky
    z_vec = np.linalg.solve(L, b)
    beta_post = np.linalg.solve(L.T, z_vec)
    quad_gain = float(np.dot(z_vec, z_vec))
    yWy = float(np.sum(w_diag * y * y))

    log_z = -0.5 * (
        n * np.log(2.0 * np.pi)
        + float(np.sum(np.log(sigma**2)))
        + float(np.sum(np.log(prior_sds**2)))
        + logdet_A
        + yWy
        - quad_gain
    )

    # Posterior covariance of beta
    L_inv = np.linalg.solve(L, np.eye(p))
    cov_post = L_inv.T @ L_inv
    beta_sd = np.sqrt(np.diag(cov_post))
    y_hat = X @ beta_post
    chi2 = float(np.sum(((y - y_hat) / sigma) ** 2))

    return {
        "logZ": float(log_z),
        "beta_post": beta_post.tolist(),
        "beta_sd": beta_sd.tolist(),
        "chi2": chi2,
        "dof": max(1, n - p),
        "r2_weighted": float(1.0 - chi2 / max(1e-12, float(np.sum(((y - np.average(y, weights=w_diag)) / sigma) ** 2)))),
    }


def evidence_model_ac_joint(
    y: np.ndarray,
    sigma: np.ndarray,
    ls_deg: np.ndarray,
    is_day: np.ndarray,
    X_nuisance: np.ndarray,
    c0_max: float = 3.0,
    r_dn_max: float = 50.0,
    prior_sd_slopes: float = 0.5,
    n_qmc: int = 16384,
    seed: int = 20261215,
) -> dict[str, Any]:
    """Exact semi-analytical Bayesian evidence for Joint Model A + Nuisance C.

    Analytically integrates out BOTH nuisance slopes beta ~ N(0, tau^2 I) AND linear
    amplitude C0 ~ Uniform(0, c0_max) for every Sobol draw of (A_s, phi_s, ln R_dn).
    """
    y = np.asarray(y, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    ls_rad = np.deg2rad(np.asarray(ls_deg, dtype=float))
    is_day = np.asarray(is_day, dtype=bool)
    X = np.asarray(X_nuisance, dtype=float)
    n, p = X.shape

    prior_sds = np.full(p, prior_sd_slopes, dtype=float)
    w_diag = 1.0 / (sigma**2)
    XtW = X.T * w_diag[None, :]
    A = np.diag(1.0 / (prior_sds**2)) + XtW @ X
    L = np.linalg.cholesky(A)
    logdet_A = 2.0 * float(np.sum(np.log(np.diag(L))))
    const_term = (
        -0.5
        * (
            n * np.log(2.0 * np.pi)
            + float(np.sum(np.log(sigma**2)))
            + float(np.sum(np.log(prior_sds**2)))
            + logdet_A
        )
        - np.log(c0_max)
    )

    # Effective precision matrix W_eff = W - W X A^-1 X^T W
    L_inv_XtW = np.linalg.solve(L, XtW)  # shape (p, n)
    W_eff = np.diag(w_diag) - L_inv_XtW.T @ L_inv_XtW

    u = _sobol_unit_cube(dim=3, n_pow2=n_qmc, seed=seed)
    a_s = u[:, 0]
    phi_s = u[:, 1] * (2.0 * np.pi)
    log_r_dn = u[:, 2] * np.log(r_dn_max)
    r_dn = np.exp(log_r_dn)

    seasonal = 1.0 + a_s[:, None] * np.cos(ls_rad[None, :] - phi_s[:, None])
    diurnal = np.where(is_day[None, :], 1.0 / r_dn[:, None], 1.0)
    g = seasonal * diurnal  # shape (n_qmc, n)

    Wg = g @ W_eff  # shape (n_qmc, n)
    s_gg = np.maximum(np.sum(Wg * g, axis=1), 1e-12)
    s_gy = Wg @ y
    s_yy = float(y @ (W_eff @ y))

    c0_hat = s_gy / s_gg
    s_c = 1.0 / np.sqrt(s_gg)
    log_trunc = _log_phi_diff((0.0 - c0_hat) / s_c, (c0_max - c0_hat) / s_c)

    ll_marg = const_term - 0.5 * (s_yy - (s_gy * s_gy) / s_gg) + 0.5 * np.log(2.0 * np.pi / s_gg) + log_trunc
    log_z = float(logsumexp(ll_marg) - np.log(n_qmc))
    w = np.exp(ll_marg - logsumexp(ll_marg))

    return {
        "logZ": log_z,
        "c0_mean": float(np.sum(w * np.clip(c0_hat, 0.0, c0_max))),
        "a_s_mean": float(np.sum(w * a_s)),
        "r_dn_geom_mean": float(np.exp(np.sum(w * log_r_dn))),
    }
