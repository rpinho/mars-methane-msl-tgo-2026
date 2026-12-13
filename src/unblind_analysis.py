"""Frozen unblinded multi-model analysis of real MSL SAM-TLS + ExoMars TGO datasets.

Guard: refuses to execute unless results/swarm_controls.json exists and all_passed is True.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from src.data_loader import load_published_tables, load_zenodo_l2_enriched
from src.models import (
    build_nuisance_design_matrix,
    evidence_model_a,
    evidence_model_ac_joint,
    evidence_model_b,
    evidence_model_c,
    evidence_null_const,
    evidence_null_zero,
    model_a_tgo_compatibility_bounds,
    model_b_eddy_diffusion_check,
)


def _run_suite_on_dataset(
    y: np.ndarray,
    sigma: np.ndarray,
    ls_deg: np.ndarray,
    is_day: np.ndarray,
    sol: np.ndarray,
    X_with_int: np.ndarray,
    X_no_int: np.ndarray,
    cov_names: list[str],
    n_qmc: int = 16384,
) -> dict[str, Any]:
    """Run all models (M0, A, B, C, A+C) on a given observation vector."""
    m0_zero = evidence_null_zero(y, sigma)
    m0_const = evidence_null_const(y, sigma)
    m0_const_tgo50 = evidence_null_const(y, sigma, u_tgo_ppbv=0.050)
    m0_const_tgo20 = evidence_null_const(y, sigma, u_tgo_ppbv=0.020)

    mod_a = evidence_model_a(y, sigma, ls_deg, is_day, n_qmc=n_qmc, seed=20261213)
    # Nighttime-only seasonal test
    night = ~is_day
    mod_a_night_seas = evidence_model_a(
        y[night], sigma[night], ls_deg[night], is_day[night], n_qmc=n_qmc, seed=20261213, seasonal_only=True
    )
    m0_const_night = evidence_null_const(y[night], sigma[night])

    # Model B: enriched-only (directly comparable on same y) + joint with spikes & TGO
    mod_b_yonly = evidence_model_b(y, sigma, include_spike_count=False, n_qmc=n_qmc, seed=20261214)
    mod_b_yonly_tgo20 = evidence_model_b(
        y, sigma, u_tgo_ppbv=0.020, include_spike_count=False, n_qmc=max(n_qmc, 32768), seed=20261214
    )
    mod_b_joint_eff1 = evidence_model_b(
        y, sigma, n_spikes=2, monitoring_span_my=6.134, spike_detect_eff=1.0,
        u_tgo_ppbv=0.020, include_spike_count=True, n_qmc=max(n_qmc, 32768), seed=20261214,
    )
    mod_b_joint_eff05 = evidence_model_b(
        y, sigma, n_spikes=2, monitoring_span_my=6.134, spike_detect_eff=0.5,
        u_tgo_ppbv=0.020, include_spike_count=True, n_qmc=max(n_qmc, 32768), seed=20261214,
    )

    # Model C: pure instrumental nuisance (with and without constant cell offset)
    mod_c_pure = evidence_model_c(y, sigma, X_with_int, prior_sd_intercept=1.0, prior_sd_slopes=0.5, has_intercept=True)
    mod_c_zero_off = evidence_model_c(y, sigma, X_no_int, prior_sd_slopes=0.5, has_intercept=False)

    # Joint Model A + C nuisance
    mod_ac = evidence_model_ac_joint(
        y, sigma, ls_deg, is_day, X_no_int, prior_sd_slopes=0.5, n_qmc=n_qmc, seed=20261215
    )

    bayes_factors = {
        "lnB_A_over_M0zero": mod_a["logZ"] - m0_zero["logZ"],
        "lnB_A_over_M0const": mod_a["logZ"] - m0_const["logZ"],
        "lnB_A_over_B_yonly": mod_a["logZ"] - mod_b_yonly["logZ"],
        "lnB_A_over_Cpure": mod_a["logZ"] - mod_c_pure["logZ"],
        "lnB_A_over_Czero": mod_a["logZ"] - mod_c_zero_off["logZ"],
        "lnB_AC_over_Cpure": mod_ac["logZ"] - mod_c_pure["logZ"],
        "lnB_AC_over_A": mod_ac["logZ"] - mod_a["logZ"],
        "lnB_B_yonly_over_M0const": mod_b_yonly["logZ"] - m0_const["logZ"],
        "lnB_Cpure_over_M0const": mod_c_pure["logZ"] - m0_const["logZ"],
        "lnB_A_night_seas_over_M0const_night": mod_a_night_seas["logZ"] - m0_const_night["logZ"],
        "lnB_M0zero_over_M0const_with_TGO20": m0_zero["logZ"] - m0_const_tgo20["logZ"],
        "lnB_M0zero_over_M0const_with_TGO50": m0_zero["logZ"] - m0_const_tgo50["logZ"],
    }

    return {
        "n_obs": int(len(y)),
        "n_day": int(np.sum(is_day)),
        "n_night": int(np.sum(~is_day)),
        "weighted_mean_night_ppbv": float(np.average(y[night], weights=1.0 / sigma[night] ** 2)),
        "weighted_mean_day_ppbv": float(np.average(y[is_day], weights=1.0 / sigma[is_day] ** 2)) if np.any(is_day) else None,
        "M0_zero": m0_zero,
        "M0_const": m0_const,
        "M0_const_TGO50": m0_const_tgo50,
        "M0_const_TGO20": m0_const_tgo20,
        "Model_A": mod_a,
        "Model_A_night_seasonal": mod_a_night_seas,
        "Model_B_yonly": mod_b_yonly,
        "Model_B_yonly_TGO20": mod_b_yonly_tgo20,
        "Model_B_joint_eff1": mod_b_joint_eff1,
        "Model_B_joint_eff05": mod_b_joint_eff05,
        "Model_C_pure": {**mod_c_pure, "covariate_names": cov_names},
        "Model_C_zero_offset": {**mod_c_zero_off, "covariate_names": cov_names[1:]},
        "Model_AC_joint": mod_ac,
        "bayes_factors": bayes_factors,
    }


def run_unblinded_analysis(repo_root: Path | str = ".") -> dict[str, Any]:
    root = Path(repo_root)
    ctrl_path = root / "results/swarm_controls.json"
    if not ctrl_path.exists():
        raise RuntimeError("Refusing to unblind: results/swarm_controls.json not found.")
    ctrl = json.loads(ctrl_path.read_text(encoding="utf-8"))
    if not ctrl.get("all_passed", False):
        raise RuntimeError("Refusing to unblind: pre-unblinding control gates did not all pass.")

    df = load_zenodo_l2_enriched(root / "data/raw/TLS-CH4_EnrichmentResults_Zenodo_RedoNov2026.xlsx")
    pub = load_published_tables(root / "data/published_tables.json")

    sol = df["sol"].to_numpy()
    ls_deg = df["ls_deg"].to_numpy()
    is_day = df["is_day"].to_numpy()
    y_all = df["ch4_atm_ppbv"].to_numpy()
    sig_emp = df["ch4_atm_emp_sem_ppbv"].to_numpy()
    sig_quad = df["ch4_atm_quad_sem_ppbv"].to_numpy()

    X_with_int, cov_names = build_nuisance_design_matrix(
        sol=sol,
        delta_fop_mbar=df["delta_fop_mbar"].to_numpy(),
        fop_mean_mbar=df["fop_mean_mbar"].to_numpy(),
        delta_fot_c=df["delta_fot_c"].to_numpy(),
        delta_lpt_slope_c_hr=df["delta_lpt_slope_c_hr"].to_numpy(),
        prev_signal=df["prev_delta_cell_ppbv"].to_numpy() / 25.0,
        dt_prev_sols=df["dt_prev_sols"].to_numpy(),
        include_intercept=True,
    )
    X_no_int = X_with_int[:, 1:]

    # 1. Primary analysis: all 22 Zenodo L2 enriched sols (empirical SEM)
    primary = _run_suite_on_dataset(y_all, sig_emp, ls_deg, is_day, sol, X_with_int, X_no_int, cov_names)

    # 2. Sensitivity check A: excluding Sol 2442.16 (June 2019 spike) to isolate pure background
    bg_mask = df["sol_label"].to_numpy() != 2442
    X_bg_with, _ = build_nuisance_design_matrix(
        sol=sol[bg_mask],
        delta_fop_mbar=df["delta_fop_mbar"].to_numpy()[bg_mask],
        fop_mean_mbar=df["fop_mean_mbar"].to_numpy()[bg_mask],
        delta_fot_c=df["delta_fot_c"].to_numpy()[bg_mask],
        delta_lpt_slope_c_hr=df["delta_lpt_slope_c_hr"].to_numpy()[bg_mask],
        prev_signal=(df["prev_delta_cell_ppbv"].to_numpy() / 25.0)[bg_mask],
        dt_prev_sols=df["dt_prev_sols"].to_numpy()[bg_mask],
        include_intercept=True,
    )
    bg_only = _run_suite_on_dataset(
        y_all[bg_mask], sig_emp[bg_mask], ls_deg[bg_mask], is_day[bg_mask], sol[bg_mask],
        X_bg_with, X_bg_with[:, 1:], cov_names,
    )

    # 3. Sensitivity check B: Excel quadrature SEM on all 22 sols
    quad_sem_suite = _run_suite_on_dataset(y_all, sig_quad, ls_deg, is_day, sol, X_with_int, X_no_int, cov_names)

    # 4. Cross-check on Webster (2018) Table 1 (10 nighttime sols, exact EF + REMS pressure norm)
    w18 = pub["webster2018_table1"]
    w18_y = np.array([r["ch4_ppbv"] for r in w18], dtype=float)
    w18_s = np.array([r["sem_ppbv"] for r in w18], dtype=float)
    w18_ls = np.array([r["ls_deg"] for r in w18], dtype=float)
    w18_day = np.zeros(len(w18), dtype=bool)
    w18_m0_zero = evidence_null_zero(w18_y, w18_s)
    w18_m0_const = evidence_null_const(w18_y, w18_s)
    w18_mod_a = evidence_model_a(w18_y, w18_s, w18_ls, w18_day, seasonal_only=True, n_qmc=16384, seed=20261213)
    webster2018_check = {
        "n_obs": len(w18),
        "M0_zero": w18_m0_zero,
        "M0_const": w18_m0_const,
        "Model_A_seasonal": w18_mod_a,
        "lnB_A_over_M0const": w18_mod_a["logZ"] - w18_m0_const["logZ"],
        "lnB_A_over_M0zero": w18_mod_a["logZ"] - w18_m0_zero["logZ"],
    }

    # 5. Joint MSL+TGO Compatibility Bounds (using background-only C0 posterior mean)
    # Report both Moores (2019)/Montmessin (2021) Gale area (2.7e4 km^2) and exact 154 km circle (pi*77^2 = 1.8627e4 km^2)
    c0_bg = bg_only["Model_A"]["c0_mean"]
    gale_circle_km2 = float(np.pi * 77.0**2)
    tgo_compat_grid = {}
    tgo_compat_grid_circle = {}
    for u_tgo in (0.020, 0.050, 0.100):
        key = f"U_TGO_{int(round(u_tgo*1000))}pptv"
        tgo_compat_grid[key] = {
            f"h_night_{h}m": model_a_tgo_compatibility_bounds(
                c0_bg, u_tgo_ppbv=u_tgo, h_night_m=float(h), gale_area_km2=2.7e4
            )
            for h in (20, 50, 200, 500)
        }
        tgo_compat_grid_circle[key] = {
            f"h_night_{h}m": model_a_tgo_compatibility_bounds(
                c0_bg, u_tgo_ppbv=u_tgo, h_night_m=float(h), gale_area_km2=gale_circle_km2
            )
            for h in (20, 50, 200, 500)
        }

    # 6. Model B 2D eddy-diffusion post-2019-spike dispersion check (orbit 7067: 13 pptv at 2000 km, 4 days)
    eddy_check = {
        f"mass_{m}t": model_b_eddy_diffusion_check(float(m), distance_km=2000.0, dt_days=4.0, k_h_m2_s=1e6)
        for m in (1, 10, 50, 200)
    }

    # 7. Spectral line consistency audit (e, f, 2g individually on background sols)
    line_audit = {}
    for col in ("delta_e_ppbv", "delta_f_ppbv", "delta_2g_ppbv"):
        vals_night = df.loc[bg_mask & (~is_day), col].to_numpy() / 25.0
        vals_day = df.loc[bg_mask & is_day, col].to_numpy() / 25.0
        line_audit[col] = {
            "night_mean_atm_ppbv": float(np.mean(vals_night)),
            "night_sem_atm_ppbv": float(np.std(vals_night, ddof=1) / np.sqrt(len(vals_night))),
            "day_mean_atm_ppbv": float(np.mean(vals_day)),
            "day_sem_atm_ppbv": float(np.std(vals_day, ddof=1) / np.sqrt(len(vals_day))),
        }

    # Compact per-sol table for transparency
    sol_table = df[
        [
            "sol", "ls_deg", "ltst_hr", "is_day", "ch4_atm_ppbv",
            "ch4_atm_emp_sem_ppbv", "ch4_atm_quad_sem_ppbv",
            "delta_fop_mbar", "fop_mean_mbar", "delta_fot_c", "delta_lpt_slope_c_hr",
        ]
    ].to_dict(orient="records")

    return {
        "primary_22sols_emp_sem": primary,
        "background_21sols_no_sol2442": bg_only,
        "sensitivity_22sols_quad_sem": quad_sem_suite,
        "webster2018_table1_check": webster2018_check,
        "tgo_compatibility_bounds": tgo_compat_grid,
        "tgo_compatibility_bounds_gale_circle_18627km2": tgo_compat_grid_circle,
        "eddy_diffusion_post_2019_spike_ppbv": eddy_check,
        "spectral_line_audit_bg": line_audit,
        "sol_table": sol_table,
    }


if __name__ == "__main__":
    res = run_unblinded_analysis(".")
    out_path = Path("results/unblinded_results.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    # Print concise summary
    for label in ("primary_22sols_emp_sem", "background_21sols_no_sol2442"):
        blk = res[label]
        print(f"=== {label} ===")
        print("  night_mean:", round(blk["weighted_mean_night_ppbv"], 4), "day_mean:", round(blk["weighted_mean_day_ppbv"], 4))
        print("  Model A:", {k: round(v, 4) if isinstance(v, float) else v for k, v in blk["Model_A"].items() if k != "map_params"})
        print("  Bayes factors:", {k: round(v, 3) for k, v in blk["bayes_factors"].items()})
    print("=== webster2018_table1_check ===")
    w = res["webster2018_table1_check"]
    print("  lnB_A_over_M0const:", round(w["lnB_A_over_M0const"], 3), "A_s:", round(w["Model_A_seasonal"]["a_s_mean"], 3), "phi_s:", round(w["Model_A_seasonal"]["phi_s_deg_mean"], 1))
