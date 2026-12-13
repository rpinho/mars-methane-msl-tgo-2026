# REFEREE_R2.md — Scoped R2 Verification Pass

**Target Workspace:** `rpinho/mars-methane-msl-tgo-2026`  
**Audited Commit:** `1cd84a2` (`Address REFEREE_R1 minor items M1-M4`)  
**Audit Date (UTC):** 2026-12-13  

---

## VERDICT: ACCEPT

All four MINOR items (`M1–M4`) from `REFEREE_R1.md` have been cleanly resolved, verified programmatically, and locked in with permanent regression tests. Bare `.venv/bin/pytest -v` passes **15/15** tests (`3.03 s`), and re-executing `run_unblinded_analysis(".")` reproduces `results/unblinded_results.json` byte-for-byte (`UNBLINDED_EXACT_MATCH: True`).

---

## R2 Verification Receipts (M1–M4)

| Item | Status | Independent Verification Receipt |
| :--- | :--- | :--- |
| **M1** (`ASSUMPTIONS.md` exact `n_atm` + test tightening) | **RESOLVED** | `ASSUMPTIONS.md` A1 & A3 synced to exact ideal-gas `n_atm = 2.7655e23 m^-3` (`F_0 = 1.575e11 mol m^-2 s^-1 = 3.724e-10 kg m^-2 sol^-1`, `C_glob(global) = 623.4 ppbv`, `C_glob(Gale) = 0.1162 ppbv` / `0.0802 ppbv` circle) without retrofitting `FREEZE.md`. `tests/test_assumptions.py` tightened to `np.isclose(..., rtol=0.02)`. |
| **M2** (`Model B` TGO importance sampling + `GRIEF.md:41`) | **RESOLVED** | `src/models.py:330-367` importance-samples `C_glob ∈ [0, min(1.0, 8*u_tgo_ppbv)]` with exact prior-volume correction `+log(c_glob_hi)` (tail `< 1.3e-14`) and returns `ess`. Independent `32k` vs `131k` (new seed) check: `21bg B_yonly_TGO20` `ΔlogZ = -0.0114` (`ESS = 56.6`, `lam_med = 16.56` vs `16.28`); `22sols B_joint_eff1` `ΔlogZ = +0.1327` (`ESS = 17.8`, down from `-1.203`); `22sols B_joint_eff05` `ΔlogZ = +0.1660` (`ESS = 18.1`, down from `-1.452`); `21bg B_joint_eff1` `ΔlogZ = +0.0711` (`ESS = 9.5`, down from `-0.880`). `GRIEF.md:41` now accurately distinguishes the TGO-only penalty (`-7.65` / `-18.07` nats) from the joint spike+TGO fit (`-35.97` / `-58.95`). Locked in by `test_model_b_tgo_importance_sampling_convergence_and_ess`. |
| **M3** (Stale `Model B` docstring + Gate I3 proxy) | **RESOLVED** | `src/models.py:315` docstring updated to `sqrt(lambda) ~ Uniform(...) [exact Poisson Jeffreys prior]`. `STATUS.md` explicitly documents `yonly_det_rate = 0.858` and the Gate I3 joint proxy. |
| **M4** (Gale circular area sensitivity, `39.3 t` fix, `pytest.ini`) | **RESOLVED** | `src/unblind_analysis.py` reports both `tgo_compatibility_bounds` (`2.7e4 km^2`, `5.7–22.8×`) and `tgo_compatibility_bounds_gale_circle_18627km2` (`1.863e4 km^2`, `3.9–15.7×`), reflected in `GRIEF.md` and `STATUS.md`. `GRIEF.md:41` updated from `35` to `39.3 tonnes` (exact `39.33 t`). `pytest.ini` (`pythonpath = .`) added; bare `.venv/bin/pytest -v` passes 15/15. |

---

## Final Sign-Off
No remaining FATAL or MINOR issues. The Mars atmospheric methane disequilibrium analysis is scientifically rigorous, transparent about its instrumental and statistical limitations (`GRIEF.md`), and fully reproducible. **VERDICT: ACCEPT.**
