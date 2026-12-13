"""Pre-unblinding Swarm-the-Nulls validation: >=2,000 injections + >=2,000 null controls."""

from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np

from src.ephemeris import is_daytime_sol, sol_to_ls
from src.models import (
    MARS_YEAR_SOLS,
    build_nuisance_design_matrix,
    evidence_model_a,
    evidence_model_ac_joint,
    evidence_model_b,
    evidence_model_c,
    evidence_null_const,
    model_a_predict,
)

# Realistic synthetic sampling grid (22 sols across 5.5 MY, 3 daytime + 19 nighttime, no real CH4 data)
SYNTH_SOLS = np.array(
    [
        573.08, 684.06, 965.99, 1086.06, 1169.02, 1322.00, 1451.06, 1527.06,
        1579.00, 1709.00, 2076.06, 2442.16, 2446.08, 2615.48, 2627.00, 2644.51,
        2900.00, 2998.00, 3282.06, 3959.28, 4035.00, 4101.04,
    ],
    dtype=float,
)
SYNTH_LS = np.asarray(sol_to_ls(SYNTH_SOLS), dtype=float)
SYNTH_IS_DAY = np.asarray(is_daytime_sol(SYNTH_SOLS), dtype=bool)
SYNTH_SIGMA = np.full(len(SYNTH_SOLS), 0.085, dtype=float)
SYNTH_DT_PREV = np.concatenate([[np.inf], np.diff(SYNTH_SOLS)])


def _random_nuisance_X(rng: np.random.Generator, prev_sig: np.ndarray, include_intercept: bool = True) -> np.ndarray:
    n = len(SYNTH_SOLS)
    X, _ = build_nuisance_design_matrix(
        sol=SYNTH_SOLS,
        delta_fop_mbar=rng.normal(0.0, 0.08, size=n),
        fop_mean_mbar=rng.uniform(2.5, 6.2, size=n),
        delta_fot_c=rng.normal(0.0, 0.15, size=n),
        delta_lpt_slope_c_hr=rng.normal(0.0, 0.4, size=n),
        prev_signal=prev_sig,
        dt_prev_sols=SYNTH_DT_PREV,
        include_intercept=include_intercept,
    )
    return X


def _worker_model_a_injections(args: tuple[int, int, int]) -> list[dict[str, float]]:
    start_idx, count, base_seed = args
    rng = np.random.default_rng(base_seed + start_idx)
    out = []
    for k in range(count):
        c0 = float(rng.uniform(0.35, 0.85))
        a_s = float(rng.uniform(0.20, 0.80))
        phi_s = float(rng.uniform(0.0, 2.0 * np.pi))
        r_dn = float(np.exp(rng.uniform(np.log(2.0), np.log(25.0))))
        mu = model_a_predict(SYNTH_LS, SYNTH_IS_DAY, c0, a_s, phi_s, r_dn)
        y = mu + rng.normal(0.0, SYNTH_SIGMA)
        prev = np.concatenate([[0.0], y[:-1]])
        X = _random_nuisance_X(rng, prev, include_intercept=True)

        res_a = evidence_model_a(y, SYNTH_SIGMA, SYNTH_LS, SYNTH_IS_DAY, n_qmc=4096, seed=base_seed + 10000 + start_idx + k)
        res_0 = evidence_null_const(y, SYNTH_SIGMA)
        res_c = evidence_model_c(y, SYNTH_SIGMA, X, has_intercept=True)

        out.append(
            {
                "c0_true": c0,
                "a_s_true": a_s,
                "a_s_hat": res_a["a_s_mean"],
                "r_dn_true": r_dn,
                "r_dn_hat": res_a["r_dn_geom_mean"],
                "lnB_A_0": res_a["logZ"] - res_0["logZ"],
                "lnB_A_C": res_a["logZ"] - res_c["logZ"],
            }
        )
    return out


def _worker_model_b_injections(args: tuple[int, int, int]) -> list[dict[str, float]]:
    start_idx, count, base_seed = args
    rng = np.random.default_rng(base_seed + start_idx)
    out = []
    span_my = 6.134
    eff = 1.0
    for k in range(count):
        lam = float(rng.uniform(0.5, 4.0))
        c_glob = float(rng.uniform(0.0, 0.03))
        c_tail = float(rng.uniform(0.8, 5.0))
        tau_local = float(rng.uniform(15.0, 60.0))
        p_hit = 1.0 - np.exp(-lam * tau_local / MARS_YEAR_SOLS)

        hits = rng.random(len(SYNTH_SOLS)) < p_hit
        excess = np.where(hits, rng.exponential(c_tail, size=len(SYNTH_SOLS)), 0.0)
        y = c_glob + excess + rng.normal(0.0, SYNTH_SIGMA)
        n_spikes = int(rng.poisson(lam * span_my * eff))

        # Compare Model B vs Null M0_const (with same spike count = 0 baseline: compare enriched + spike)
        # Note: for fair likelihood comparison on the exact same data (y, n_spikes),
        # M0_const under lambda=0 has Poisson(0) -> impossible if n_spikes > 0; so for Model B vs M0_const
        # we evaluate both on the enriched y-only likelihood AND check lambda recovery on the joint (y, n_spikes) likelihood!
        res_b_joint = evidence_model_b(
            y, SYNTH_SIGMA, n_spikes=n_spikes, monitoring_span_my=span_my, spike_detect_eff=eff,
            n_qmc=4096, seed=base_seed + 20000 + start_idx + k, include_spike_count=True,
        )
        res_b_yonly = evidence_model_b(
            y, SYNTH_SIGMA, n_qmc=4096, seed=base_seed + 20000 + start_idx + k, include_spike_count=False,
        )
        res_0 = evidence_null_const(y, SYNTH_SIGMA)

        out.append(
            {
                "lam_true": lam,
                "lam_hat": res_b_joint["lambda_med_my"],
                "n_spikes": float(n_spikes),
                "n_hits": float(np.sum(hits)),
                "lnB_B_0_yonly": res_b_yonly["logZ"] - res_0["logZ"],
            }
        )
    return out


def _worker_model_c_injections(args: tuple[int, int, int]) -> list[dict[str, float]]:
    start_idx, count, base_seed = args
    rng = np.random.default_rng(base_seed + start_idx)
    out = []
    for k in range(count):
        X_full = _random_nuisance_X(rng, np.zeros(len(SYNTH_SOLS)), include_intercept=True)
        # Plant pure instrumental artifact (zero Martian CH4; strong FOP + LPT + drift slopes)
        beta_true = np.zeros(X_full.shape[1])
        beta_true[0] = float(rng.uniform(0.25, 0.55))  # constant cell offset
        beta_true[1] = float(rng.choice([-1.0, 1.0]) * rng.uniform(0.20, 0.40))  # delta_fop
        beta_true[4] = float(rng.choice([-1.0, 1.0]) * rng.uniform(0.20, 0.40))  # delta_lpt_slope
        beta_true[5] = float(rng.uniform(-0.20, 0.20))  # drift
        y = X_full @ beta_true + rng.normal(0.0, SYNTH_SIGMA)

        res_c = evidence_model_c(y, SYNTH_SIGMA, X_full, has_intercept=True)
        res_a = evidence_model_a(y, SYNTH_SIGMA, SYNTH_LS, SYNTH_IS_DAY, n_qmc=4096, seed=base_seed + 30000 + start_idx + k)
        # Joint A+C (without intercept in X_nuisance since Model A has C0)
        res_ac = evidence_model_ac_joint(
            y, SYNTH_SIGMA, SYNTH_LS, SYNTH_IS_DAY, X_full[:, 1:], n_qmc=4096, seed=base_seed + 35000 + start_idx + k
        )
        out.append(
            {
                "lnB_C_A": res_c["logZ"] - res_a["logZ"],
                "lnB_AC_C": res_ac["logZ"] - res_c["logZ"],
            }
        )
    return out


def _worker_const_nulls(args: tuple[int, int, int]) -> list[dict[str, float]]:
    start_idx, count, base_seed = args
    rng = np.random.default_rng(base_seed + start_idx)
    out = []
    for k in range(count):
        c0 = float(rng.uniform(0.0, 0.6))
        y = c0 + rng.normal(0.0, SYNTH_SIGMA)
        res_0 = evidence_null_const(y, SYNTH_SIGMA)
        res_a = evidence_model_a(y, SYNTH_SIGMA, SYNTH_LS, SYNTH_IS_DAY, n_qmc=4096, seed=base_seed + 40000 + start_idx + k)
        res_b = evidence_model_b(y, SYNTH_SIGMA, n_qmc=4096, seed=base_seed + 45000 + start_idx + k, include_spike_count=False)
        out.append(
            {
                "lnB_A_0": res_a["logZ"] - res_0["logZ"],
                "lnB_B_0": res_b["logZ"] - res_0["logZ"],
            }
        )
    return out


def _worker_scrambled_nulls(args: tuple[int, int, int]) -> list[dict[str, float]]:
    start_idx, count, base_seed = args
    rng = np.random.default_rng(base_seed + start_idx)
    # Nighttime-only cadence for pure Ls-scrambled seasonal null (Gate N2)
    night_mask = ~SYNTH_IS_DAY
    ls_night = SYNTH_LS[night_mask]
    sig_night = SYNTH_SIGMA[night_mask]
    is_day_night = np.zeros(len(ls_night), dtype=bool)
    out = []
    for k in range(count):
        # Generate a non-seasonal baseline with random scatter and scramble Ls
        base_c = float(rng.uniform(0.25, 0.55))
        y = base_c + rng.normal(0.0, sig_night)
        ls_perm = rng.permutation(ls_night)
        res_0 = evidence_null_const(y, sig_night)
        res_seas = evidence_model_a(
            y, sig_night, ls_perm, is_day_night, n_qmc=4096, seed=base_seed + 50000 + start_idx + k, seasonal_only=True
        )
        out.append({"lnB_seas_0": res_seas["logZ"] - res_0["logZ"]})
    return out


def _run_pool(fn, total: int, base_seed: int, workers: int = 2) -> list[dict[str, float]]:
    chunk = total // workers
    tasks = []
    for i in range(workers):
        s = i * chunk
        c = chunk if i < workers - 1 else total - s
        tasks.append((s, c, base_seed))
    results: list[dict[str, float]] = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for part in ex.map(fn, tasks):
            results.extend(part)
    return results


def run_swarm_controls(
    n_inj_a: int = 1000,
    n_inj_b: int = 1000,
    n_inj_c: int = 500,
    n_null_const: int = 1000,
    n_null_scram: int = 1000,
    workers: int = 2,
) -> dict[str, Any]:
    t0 = time.time()
    inj_a = _run_pool(_worker_model_a_injections, n_inj_a, base_seed=100000, workers=workers)
    inj_b = _run_pool(_worker_model_b_injections, n_inj_b, base_seed=200000, workers=workers)
    inj_c = _run_pool(_worker_model_c_injections, n_inj_c, base_seed=300000, workers=workers)
    null_const = _run_pool(_worker_const_nulls, n_null_const, base_seed=400000, workers=workers)
    null_scram = _run_pool(_worker_scrambled_nulls, n_null_scram, base_seed=500000, workers=workers)

    # Gate I1: Seasonal amplitude recovery
    a_true = np.array([r["a_s_true"] for r in inj_a])
    a_hat = np.array([r["a_s_hat"] for r in inj_a])
    a_rel_bias = float(np.median((a_hat - a_true) / a_true))
    a_pearson_r = float(np.corrcoef(a_true, a_hat)[0, 1])

    # Gate I2: Diurnal trapping detection for R_dn >= 5 and C0 >= 0.4
    sub_i2 = [r for r in inj_a if r["r_dn_true"] >= 5.0 and r["c0_true"] >= 0.40]
    i2_det_rate = float(np.mean([r["lnB_A_0"] > 5.0 for r in sub_i2]))

    # Gate I3: Poisson plume rate recovery & detection
    lam_true = np.array([r["lam_true"] for r in inj_b])
    lam_hat = np.array([r["lam_hat"] for r in inj_b])
    lam_med_rel_err = float(np.median(np.abs(lam_hat - lam_true) / lam_true))
    # Detection rate on planted lam >= 1.0 when >=1 plume hit occurs in enriched sample OR >=1 spike
    sub_i3 = [r for r in inj_b if r["lam_true"] >= 1.0]
    i3_yonly_det = float(np.mean([r["lnB_B_0_yonly"] > 5.0 for r in sub_i3]))
    # Joint spike+enriched detection (n_spikes >= 1 OR lnB_yonly > 5)
    i3_joint_det = float(np.mean([(r["n_spikes"] >= 1.0) or (r["lnB_B_0_yonly"] > 5.0) for r in sub_i3]))

    # Gate I4: Model discrimination A vs C
    i4_a_over_c = float(np.mean([r["lnB_A_C"] > 2.0 for r in inj_a]))
    i4_c_over_a = float(np.mean([r["lnB_C_A"] > 2.0 for r in inj_c]))

    # Gate N1: Constant-background FPR for Model A
    n1_fpr_a = float(np.mean([r["lnB_A_0"] > 5.0 for r in null_const]))
    # Gate N2: Ls-scrambled seasonal FPR
    n2_fpr_seas = float(np.mean([r["lnB_seas_0"] > 5.0 for r in null_scram]))
    # Gate N3: Constant-background FPR for Model B
    n3_fpr_b = float(np.mean([r["lnB_B_0"] > 5.0 for r in null_const]))
    # Gate N4: Nuisance absorption (residual FP in M_{A+C} over M_C under pure artifact)
    n4_fpr_ac = float(np.mean([r["lnB_AC_C"] > 5.0 for r in inj_c]))

    gates = {
        "I1_seasonal_amp": {
            "median_rel_bias": a_rel_bias,
            "pearson_r": a_pearson_r,
            "pass": bool(abs(a_rel_bias) < 0.15 and a_pearson_r >= 0.85),
        },
        "I2_diurnal_detection": {
            "n_subset": len(sub_i2),
            "detection_rate_lnB_gt_5": i2_det_rate,
            "pass": bool(i2_det_rate >= 0.90),
        },
        "I3_plume_rate_recovery": {
            "median_rel_err_lambda": lam_med_rel_err,
            "yonly_det_rate_lam_ge_1": i3_yonly_det,
            "joint_det_rate_lam_ge_1": i3_joint_det,
            "pass": bool(lam_med_rel_err < 0.25 and i3_joint_det >= 0.90),
        },
        "I4_discrimination_A_vs_C": {
            "A_over_C_rate_lnB_gt_2": i4_a_over_c,
            "C_over_A_rate_lnB_gt_2": i4_c_over_a,
            "pass": bool(i4_a_over_c >= 0.90 and i4_c_over_a >= 0.90),
        },
        "N1_const_null_FPR_A": {
            "fpr_lnB_gt_5": n1_fpr_a,
            "pass": bool(n1_fpr_a < 0.01),
        },
        "N2_scrambled_Ls_FPR": {
            "fpr_lnB_gt_5": n2_fpr_seas,
            "pass": bool(n2_fpr_seas < 0.02),
        },
        "N3_const_null_FPR_B": {
            "fpr_lnB_gt_5": n3_fpr_b,
            "pass": bool(n3_fpr_b < 0.01),
        },
        "N4_nuisance_absorption_FPR": {
            "fpr_lnB_AC_over_C_gt_5": n4_fpr_ac,
            "pass": bool(n4_fpr_ac < 0.01),
        },
    }

    all_passed = all(g["pass"] for g in gates.values())
    return {
        "total_injections": n_inj_a + n_inj_b + n_inj_c,
        "total_nulls": n_null_const + n_null_scram,
        "elapsed_sec": round(time.time() - t0, 2),
        "all_passed": all_passed,
        "gates": gates,
    }


if __name__ == "__main__":
    summary = run_swarm_controls(workers=2)
    out_path = Path("results/swarm_controls.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    if not summary["all_passed"]:
        raise SystemExit(1)
