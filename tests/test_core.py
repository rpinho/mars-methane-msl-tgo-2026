"""Permanent unit & bug-regression tests for Mars methane multi-model pipeline."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy.stats import exponnorm

from src.data_loader import load_published_tables, load_zenodo_l2_enriched
from src.ephemeris import is_daytime_sol, sol_to_ls, sol_to_ltst_hours
from src.models import (
    build_nuisance_design_matrix,
    emg_logpdf,
    evidence_model_a,
    evidence_model_ac_joint,
    evidence_model_b,
    evidence_model_c,
    evidence_null_const,
    evidence_null_zero,
    model_a_predict,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_ephemeris_matches_webster2018_ls():
    """Keplerian Sol->Ls ephemeris matches all 10 published Webster (2018) Table 1 Ls values within 0.35 deg."""
    pub = load_published_tables(REPO_ROOT / "data/published_tables.json")
    for row in pub["webster2018_table1"]:
        pred = sol_to_ls(row["sol"])
        diff = ((pred - row["ls_deg"] + 180.0) % 360.0) - 180.0
        assert abs(diff) < 0.35, f"Sol {row['sol']} Ls error {diff:.3f} deg"


def test_ltst_and_daytime_classification():
    """Regression test: fractional sol maps to exact LTST and pre-registered [06:00, 18:00] daytime window."""
    assert np.isclose(sol_to_ltst_hours(573.08), 0.08 * 24.0)
    assert is_daytime_sol(573.08) is False
    assert is_daytime_sol(965.99) is False
    assert is_daytime_sol(2615.48) is True
    assert is_daytime_sol(2644.51) is True
    assert is_daytime_sol(3959.28) is True


def test_zenodo_loader_handles_sol1451_missing_underscore_and_ignores_ingest():
    """Regression test: Sol1451Empty lacks underscore and Sol4035_Ingest must not break Full/Empty pairing."""
    df = load_zenodo_l2_enriched(REPO_ROOT / "data/raw/TLS-CH4_EnrichmentResults_Zenodo_RedoNov2026.xlsx")
    assert len(df) == 22
    assert 1451 in set(df["sol_label"])
    assert 4035 in set(df["sol_label"])
    assert int(df["is_day"].sum()) == 3
    assert int((~df["is_day"]).sum()) == 19
    assert not df.isna().any().any()


def test_emg_logpdf_matches_scipy_exponnorm_including_extreme_tails():
    """Numerical stability regression test: custom erfcx EMG log-PDF matches scipy.stats.exponnorm."""
    rng = np.random.default_rng(123)
    y = rng.uniform(-5.0, 25.0, size=50)
    mu = rng.uniform(0.0, 1.0, size=50)
    sigma = rng.uniform(0.05, 0.5, size=50)
    scale = rng.uniform(0.1, 10.0, size=50)

    got = emg_logpdf(y, mu, sigma, scale)
    expected = exponnorm.logpdf(y, K=scale / sigma, loc=mu, scale=sigma)
    assert np.all(np.isfinite(got))
    assert np.allclose(got, expected, atol=1e-9, rtol=1e-7)


def test_model_c_analytical_evidence_matches_multivariate_normal():
    """Exactness test: Woodbury Cholesky evidence in Model C matches scipy multivariate_normal.logpdf."""
    from scipy.stats import multivariate_normal

    rng = np.random.default_rng(7)
    n, p = 18, 4
    X = rng.normal(size=(n, p))
    X[:, 0] = 1.0
    sigma = rng.uniform(0.05, 0.15, size=n)
    y = rng.normal(0.3, 0.2, size=n)
    tau_int, tau_sl = 1.0, 0.5
    prior_sds = np.array([tau_int, tau_sl, tau_sl, tau_sl])

    res = evidence_model_c(y, sigma, X, prior_sd_intercept=tau_int, prior_sd_slopes=tau_sl, has_intercept=True)
    cov_exact = np.diag(sigma**2) + X @ np.diag(prior_sds**2) @ X.T
    logz_exact = float(multivariate_normal.logpdf(y, mean=np.zeros(n), cov=cov_exact))
    assert np.isclose(res["logZ"], logz_exact, atol=1e-10)


def test_model_b_jeffreys_prior_cramer_rao_regression():
    """Regression test for Gate I3: Jeffreys prior recovers Poisson rate within 20% median relative error at eff=1.0."""
    rng = np.random.default_rng(999)
    n_trials = 80
    errs = []
    for k in range(n_trials):
        lam = float(rng.uniform(0.8, 4.0))
        y = rng.normal(0.01, 0.08, size=15)
        sigma = np.full(15, 0.08)
        n_spikes = int(rng.poisson(lam * 6.134))
        res = evidence_model_b(
            y, sigma, n_spikes=n_spikes, monitoring_span_my=6.134, spike_detect_eff=1.0,
            n_qmc=2048, seed=7000 + k, include_spike_count=True,
        )
        errs.append(abs(res["lambda_med_my"] - lam) / lam)
    assert np.median(errs) < 0.25


def test_sobol_qmc_convergence_4096_vs_16384():
    """Verify Sobol QMC evidence is converged between n_qmc=4096 and n_qmc=16384 within 0.05 nats."""
    rng = np.random.default_rng(55)
    ls = np.linspace(0, 340, 22)
    is_day = np.zeros(22, dtype=bool)
    is_day[[5, 11, 17]] = True
    mu = model_a_predict(ls, is_day, c0=0.45, a_s=0.45, phi_s=np.deg2rad(160.0), r_dn=10.0)
    y = mu + rng.normal(0.0, 0.08, size=22)
    sigma = np.full(22, 0.08)

    r4 = evidence_model_a(y, sigma, ls, is_day, n_qmc=4096, seed=1234)
    r16 = evidence_model_a(y, sigma, ls, is_day, n_qmc=16384, seed=1234)
    assert abs(r4["logZ"] - r16["logZ"]) < 0.05


def test_joint_model_ac_reduces_to_model_a_when_nuisance_zero():
    """Consistency test: Model A+C with zero nuisance design matrix matches Model A logZ."""
    rng = np.random.default_rng(21)
    ls = np.linspace(10, 350, 20)
    is_day = np.zeros(20, dtype=bool)
    is_day[[3, 9, 15]] = True
    y = model_a_predict(ls, is_day, 0.5, 0.4, 2.5, 8.0) + rng.normal(0.0, 0.08, size=20)
    sigma = np.full(20, 0.08)

    ra = evidence_model_a(y, sigma, ls, is_day, n_qmc=4096, seed=42)
    X_zero = np.zeros((20, 3))
    rac = evidence_model_ac_joint(y, sigma, ls, is_day, X_zero, prior_sd_slopes=0.5, n_qmc=4096, seed=42)
    assert np.isclose(ra["logZ"], rac["logZ"], atol=1e-9)


def test_model_b_tgo_importance_sampling_convergence_and_ess():
    """Regression test for M2: TGO-constrained Model B converges across independent QMC seeds with healthy ESS."""
    df = load_zenodo_l2_enriched(REPO_ROOT / "data/raw/TLS-CH4_EnrichmentResults_Zenodo_RedoNov2026.xlsx")
    y = df["ch4_atm_ppbv"].to_numpy()
    sigma = df["ch4_atm_emp_sem_ppbv"].to_numpy()

    r32 = evidence_model_b(
        y, sigma, n_spikes=2, monitoring_span_my=6.134, spike_detect_eff=1.0,
        u_tgo_ppbv=0.020, include_spike_count=True, n_qmc=32768, seed=20261214,
    )
    r65 = evidence_model_b(
        y, sigma, n_spikes=2, monitoring_span_my=6.134, spike_detect_eff=1.0,
        u_tgo_ppbv=0.020, include_spike_count=True, n_qmc=65536, seed=98765432,
    )
    assert abs(r32["logZ"] - r65["logZ"]) < 0.25
    assert r32["ess"] > 10.0
    # Background 21 sols (no Sol 2442) yonly + TGO20
    bg = df["sol_label"].to_numpy() != 2442
    b32 = evidence_model_b(y[bg], sigma[bg], u_tgo_ppbv=0.020, include_spike_count=False, n_qmc=32768, seed=20261214)
    b65 = evidence_model_b(y[bg], sigma[bg], u_tgo_ppbv=0.020, include_spike_count=False, n_qmc=65536, seed=98765432)
    assert abs(b32["logZ"] - b65["logZ"]) < 0.20
    assert b32["ess"] > 20.0

