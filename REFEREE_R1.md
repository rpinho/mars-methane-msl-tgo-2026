# REFEREE_R1.md — Independent CLEAN_ROOM Referee Audit

**Target Workspace:** `rpinho/mars-methane-msl-tgo-2026`  
**Audit Date (UTC):** 2026-12-13  
**Audit Scope:** Full code, data-parser, statistical-model, control-gate, assumption, and reproducibility audit of MSL SAM-TLS vs. ExoMars TGO Mars methane disequilibrium analysis.

---

## VERDICT: MINOR REVISION

**Summary Assessment:**  
Zero **FATAL** flaws were found. The pre-unblinding freeze discipline (`2e9d99f` → `19259ea` → `0cb98f7`), raw Zenodo L2 Excel parsing, analytical/semi-analytical marginal likelihoods (`M0`, `Model A`, `Model C`, `Model A+C`), headline Sol 2442 spike Bayes factor (`ln B_{B,A} = +5921.94`), MSL-vs-TGO photolytic incompatibility, and the two key `GRIEF.md` discoveries (100% daytime `ΔFOP` collinearity and spectral line `2g` vs. line `e` discrepancy) are all independently verified from raw data with byte-for-byte reproducibility (`UNBLINDED_EXACT_MATCH: True`, 14/14 pytest passing via `python -m pytest`).

However, four concrete **MINOR** numerical, convergence, and documentation defects must be corrected before final acceptance.

---

## Verified Core Claims (Independent Receipts)

1. **Raw Zenodo L2 Workbook Parser (`src/data_loader.py`):**
   - All 44 `Sol*_Full` / `Sol*_Empty` sheets share an identical 17-column header layout.
   - Parsed `Wefg` means match the workbook's `Mean=` summary cells to `< 1e-14 ppbv` across all 44/44 sheets.
   - All 22 fractional sols and `ΔFOP` values match `MeanP&T` to 4+ decimal places; `max |(e + f + 2g)/4 - Wefg| = 1.80e-5 ppbv`.
   - `Sol2998_Empty` and `Sol4101_Full` quadrature SEMs differ from workbook `stderr=` by `~0.04 ppbv` in-cell (`0.0016 ppbv` atmospheric; negligible, and primary pipeline uses empirical SEM).
2. **Sol 2442 Spike (`ln B_{B,A} = +5921.94`):**
   - Verified: `Model_B_yonly logZ = -20.7110` vs. `Model_A logZ = -5942.6522` (`diff = +5921.9412`).
   - Converged under 8× higher QMC resolution (`n_qmc = 131,072`, new seed): `Model A` shifts by `-0.0048` nats, `Model B_yonly` shifts by `+0.0057` nats.
   - Physically explained by Sol 2442.16 (`+20.592 ± 0.181 ppbv`), a `~106σ` outlier above Model A's upper bound.
3. **MSL-vs-TGO Photolytic Incompatibility (`5.7–22.8×`):**
   - Verified from `src/models.py`: with `C_0 = 0.40126 ppbv`, `n_atm = 840 / (k_B * 220) = 2.7655e23 m^-3`, `tau_night = 10 hr`, `N_col = 2.3990e27 m^-2`, `tau_photo = 160 MY`, and `f_Gale = 2.7e4 / 1.448e8 = 1.8646e-4`:
     - `h_night = 50 m`: `F_0 = 1.541e11 mol m^-2 s^-1 = 3.644e-10 kg m^-2 sol^-1`, `C_glob(Gale) = 0.1138 ppbv` (`5.69×` TGO `0.020 ppbv`), `tau_chem <= 28.13 MY`.
     - `h_night = 200 m`: `F_0 = 6.165e11 mol m^-2 s^-1 = 1.458e-9 kg m^-2 sol^-1`, `C_glob(Gale) = 0.4551 ppbv` (`22.75×` TGO `0.020 ppbv`), `tau_chem <= 7.03 MY`.
   - *(See Minor Item M4 regarding `gale_area_km2 = 2.7e4` vs. circular area `1.86e4 km^2`.)*
4. **`GRIEF.md` Forensic Findings (Grief 1 & Grief 2):**
   - **Grief 1 (`ΔFOP` 100% collinearity):** Verified directly from `MeanP&T` and raw sheets. All 3 daytime runs have `ΔFOP ∈ [-0.1452, -0.1062] mbar` (`Sol 2615.48: -0.1292`, `Sol 2644.51: -0.1062`, `Sol 3959.28: -0.1452`), while all 19 nighttime runs have `ΔFOP ∈ [-0.0363, +0.1516] mbar`.
   - **Grief 2 (Line `2g` vs. Line `e`):** Verified directly from raw sheets on the 21 background sols:
     - Night (18 sols): `e = +0.5261 ± 0.0797`, `f = +0.2753 ± 0.0730`, `g = +0.4880 ± 0.0775` ppbv.
     - Day (3 sols): `e = -0.3813 ± 0.2406`, `f = -0.0104 ± 0.2042`, `g = +0.4059 ± 0.1652` ppbv.
     - Per-sol breakdown confirms that on both midday runs (`Sol 2615.48`: `e = -0.604, f = -0.403, g = +0.682`; `Sol 2644.51`: `e = -0.639, f = +0.283, g = +0.425`), line `g` remains at nighttime levels and only cancels against strongly negative line `e` in `Wefg`.
5. **Mathematical Exactness & Reproducibility:**
   - `evidence_model_ac_joint` verified against brute-force 4D Sobol MVN integration (`-3.8570` vs. `-3.8401`, `diff = -0.0169` nats).
   - Fresh run of `run_unblinded_analysis(".")` reproduces `results/unblinded_results.json` with 0-byte diff.

---

## FATAL Items

*None.*

---

## MINOR Items (Required Fixes Before Final Acceptance)

### M1. Stale `n_atm = 2.1e23` Arithmetic in `ASSUMPTIONS.md` (and `FREEZE.md`) Contradicts `src/models.py` by 32%
- **Receipt:**
  - `FREEZE.md:45` states `n_atm ≈ 2.1 × 10^23 molecules m^-3` at `P = 8.4 mbar, T = 220 K`.
  - `ASSUMPTIONS.md:11-12, 28-31` propagate that incorrect arithmetic (`F_0 = 1.20e11 mol m^-2 s^-1 = 2.83e-10 kg m^-2 sol^-1`, `C_glob(global) = 474 ppbv`, `C_glob(Gale) = 0.088 ppbv`, `tau_chem <= 36 MY`, `f_emit <= 4.2e-5`).
  - `src/models.py:26` computes the physically exact ideal-gas density `840.0 / (K_BOLTZMANN * 220.0) = 2.7655e23 m^-3`, which at `C_0 = 0.41 ppbv, h = 50 m, tau = 10 hr` yields `F_0 = 1.575e11 mol m^-2 s^-1 = 3.724e-10 kg m^-2 sol^-1`, `C_glob(global) = 623.4 ppbv`, `C_glob(Gale) = 0.1162 ppbv`, and `tau_chem <= 27.53 MY`.
  - `tests/test_assumptions.py:35-39` failed to catch the 32% text-vs-code mismatch because it used loose one-sided bounds (`> 400`, `> 0.08`, `< 5e-5`, `< 40`).
- **Required Fix:** Update `ASSUMPTIONS.md` A1 and A3 numbers to match `src/models.py` (do not retrofit `FREEZE.md`; add a brief note in `ASSUMPTIONS.md`), and tighten `tests/test_assumptions.py` assertions to `np.isclose(..., rtol=0.02)`.

### M2. QMC Under-Convergence in TGO-Constrained `Model B` + Inaccurate `32 nats` Attribution in `GRIEF.md`
- **Receipt:**
  - In `src/models.py:327, 357-358`, `evidence_model_b` samples `C_glob ~ Uniform(0, 1.0)` unadapted; imposing `U_TGO = 0.020 ppbv` kills `~96%` of Sobol draws, degrading effective sample size (ESS).
  - Comparing `n_qmc = 16,384` (saved) vs. `n_qmc = 131,072` (independent seed):
    - `Model_B_joint_eff1` (`22sols`): `logZ = -60.3027` vs. `-59.0995` (`Δ = -1.203 nats`).
    - `Model_B_joint_eff05` (`22sols`): `logZ = -54.2482` vs. `-52.7966` (`Δ = -1.452 nats`).
    - `Model_B_yonly_TGO20` (`21bg`): `lambda_med_my` collapses in saved output (`q50 = 19.339`, `q95 = 19.341` — single-draw dominance!) vs. `16.08` at `131k`.
  - In `GRIEF.md:41`, the text claims `"(logZ drops by 32 nats when TGO is added)"`. In `results/unblinded_results.json:269,281,293`, adding `TGO20` alone to `Model_B_yonly` (`21bg`) drops `logZ` by **7.32 nats** (`-4.82` → `-12.14`); the `-32.16` nat difference (`-4.82` → `-36.98`) is against `Model_B_joint_eff1`, which also adds the `n_spikes = 2` Poisson likelihood on a different data vector.
- **Required Fix:** When `u_tgo_ppbv` is set in `evidence_model_b`, either use importance sampling / truncated sampling over `C_glob ∈ [0, 8 * u_tgo_ppbv]` (with exact prior-volume correction `log(min(1.0, 8 * u_tgo_ppbv))`) or increase `n_qmc`, add a QMC convergence test for TGO-constrained `Model B`, and correct `GRIEF.md:41` to distinguish the TGO-only drop (`7.3 nats` on 21bg / `17.9 nats` on 22sols) from the joint spike+TGO fit.

### M3. Stale `Model B` Docstring & Gate I3 Proxy Documentation
- **Receipt:**
  - `src/models.py:315` docstring states `ln(lambda [MY^-1]) ~ Uniform(ln(0.05), ln(20.0))`, contradicting lines `324-326` which implement the Poisson Jeffreys prior `sqrt(lambda) ~ Uniform(sqrt(0.05), sqrt(20.0))`. (Committed pre-unblinding in `19259ea`, so not p-hacking, but docstring is stale.)
  - `FREEZE.md:95` specifies Gate I3 as `>= 90% of lambda >= 1.0 MY^-1 injections achieve ln B_{B,0} > 5`. In `src/swarm_controls.py:245-247`, `i3_yonly_det` was `0.8576` (`< 0.90`), and the pass gate used `i3_joint_det = mean((n_spikes >= 1) or (lnB_B_0_yonly > 5)) = 1.0`.
- **Required Fix:** Fix the stale docstring in `src/models.py:315`, and explicitly document in `STATUS.md` / `GRIEF.md` why `i3_joint_det` uses `n_spikes >= 1` (infinite Bayes factor against `lambda = 0` null) while `yonly_det_rate = 0.858`.

### M4. Gale Crater Area Assumption (`2.7e4` vs. `1.86e4 km^2`), `35` vs. `39` Tonnes Typo, and Bare `pytest` Invocation
- **Receipt:**
  - `src/models.py:274` sets `gale_area_km2 = 2.7e4`, whereas `ASSUMPTIONS.md:10` states Gale Crater diameter `154 km`, whose circular area is `π * (77 km)^2 = 1.863e4 km^2` (`1.45×` smaller). Using `1.863e4 km^2` shifts the Gale-only photolytic incompatibility from `5.7–22.8×` (`0.114–0.455 ppbv`) to `3.9–15.7×` (`0.078–0.314 ppbv`) — still strongly incompatible, but the `2.7e4 km^2` value should either be justified/cited or updated.
  - `GRIEF.md:41` states `M_p <= 35 tonnes` while `STATUS.md:33` states `M_p <= 39 tonnes`; exact value from `model_b_eddy_diffusion_check` is `0.013 / 0.0003305 = 39.33 tonnes`.
  - Running `.venv/bin/pytest` directly fails with `ModuleNotFoundError: No module named 'src'` (only `.venv/bin/python -m pytest` succeeds) due to missing `pyproject.toml` / `pytest.ini` setting `pythonpath = ["."]`.
- **Required Fix:** Fix `35` → `39` tonnes in `GRIEF.md:41`, document or update `gale_area_km2`, and add a minimal `pytest.ini` (`pythonpath = .`) so bare `pytest` passes cleanly.
