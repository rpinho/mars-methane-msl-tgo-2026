# STATUS.md — Mars Atmospheric Methane Disequilibrium Lane

**Last updated (UTC):** 2026-12-13T15:05:00Z  
**Phase:** R1 Minor Revisions Addressed (M1–M4) + Ready for R2 Sign-Off  

## Exact Results Summary

### 1. Pre-Unblinding Swarm-the-Nulls Controls (`results/swarm_controls.json`)
- **Total synthetic trials:** `4,500` (`2,500` planted injections + `2,000` null controls; `38.75 s`, 2 workers)
- **All 8/8 Frozen Gates PASSED:**
  - `I1_seasonal_amp`: median relative bias = `+0.00093` (`< 0.15`), Pearson $r = 0.9551$ (`>= 0.85`)
  - `I2_diurnal_detection`: `1.0000` (`576/576`, `>= 0.90`)
  - `I3_plume_rate_recovery`: median relative error on $\hat{\lambda} = 0.2156$ (`< 0.25`), joint detection rate = `1.0000` (`>= 0.90`; uses `n_spikes >= 1` [infinite BF vs $\lambda=0$ null] OR `lnB_B_0_yonly > 5`; enriched-only `yonly_det_rate = 0.8576` without spike counts)
  - `I4_discrimination_A_vs_C`: `A > C` = `1.0000`, `C > A` = `1.0000` (`>= 0.90`)
  - `N1_const_null_FPR_A`: `0.0000` (`0/1000`, `< 0.01`)
  - `N2_scrambled_Ls_FPR`: `0.0000` (`0/1000`, `< 0.02`)
  - `N3_const_null_FPR_B`: `0.0010` (`1/1000`, `< 0.01`)
  - `N4_nuisance_absorption_FPR`: `0.0000` (`0/500`, `< 0.01`)

### 2. Unblinded MSL SAM-TLS (22 L2 Enriched Sols, Sol 573–4101) + ExoMars TGO Results (`results/unblinded_results.json`)
- **All 22 sols (including Sol 2442.16 `+20.592 ± 0.181 ppbv` spike):**
  - Model B (Episodic Plume) decisively beats Model A by $\ln B_{B,A} = +5921.9$ (Model A `logZ = -5942.65`, Model B `logZ = -20.71`).
  - Sol 2446.08 (4 sols later) returns to `+0.029 ± 0.094 ppbv`, falsifying slow cell-memory carryover ($z = -3.74$ negative lag-1 slope).
- **21 background sols (excluding Sol 2442.16; 18 night + 3 day):**
  - Weighted mean: Night = `0.3966 ppbv`, Day = `0.1023 ppbv`.
  - Model A: $C_0 = 0.401\text{ ppbv}$, $A_s = 0.277 \pm 0.096$, $\phi_s = 199.8^\circ$, $R_{\text{dn}} = 8.41$ (90% CI `[1.97, 40.47]`).
  - Bayes factors: $\ln B_{A, 0\text{zero}} = +120.22$, $\ln B_{A, 0\text{const}} = +5.25$, $\ln B_{A, C\text{pure}} = +13.50$, $\ln B_{A+C, C\text{pure}} = +7.57$, $\ln B_{A, B\text{yonly}} = -1.32$.
  - Nighttime seasonal-only: $\ln B_{\text{seas}, 0\text{const}} = +1.754$ (Zenodo 18 night sols) vs `+1.912` (Webster 2018 Table 1, 10 sols; $A_s = 0.295, \phi_s = 195.6^\circ$).
- **Joint MSL + TGO Compatibility Bounds ($C_0 = 0.401\text{ ppbv}$):**
  - Flux $F_0 = 3.64 \times 10^{-10}\text{ kg m}^{-2}\text{ sol}^{-1}$ ($h_{\text{night}}=50\text{ m}$) to $1.46 \times 10^{-9}\text{ kg m}^{-2}\text{ sol}^{-1}$ ($h_{\text{night}}=200\text{ m}$).
  - Under $\tau_{\text{photo}} = 160\text{ MY}$, Gale-only seepage yields $C_{\text{glob}} = 0.114\text{–}0.455\text{ ppbv}$ (`5.7–22.8x` TGO `0.020 ppbv`) for Moores/Montmessin basin area ($2.7 \times 10^4\text{ km}^2$), or $0.0785\text{–}0.314\text{ ppbv}$ (`3.9–15.7x` TGO) for exact 154 km circle ($1.863 \times 10^4\text{ km}^2$).
  - Compatibility requires $f_{\text{emit}} \le 3.28 \times 10^{-5}$ ($h=50\text{ m}$) or $\tau_{\text{chem}} \le 28.1\text{ MY}$ ($2.7 \times 10^4\text{ km}^2$) / $\le 40.8\text{ MY}$ ($1.863 \times 10^4\text{ km}^2$) Gale-only, or $\le 3.5\text{ sols}$ (global).
  - Post-2019-spike TGO orbit 7067 (`0.013 ppbv` at 2000 km, 4 days): consistent with 2D eddy diffusion for plume mass $M_p \le 39.3\text{ tonnes}$ (`0.0033 ppbv` at 10 t).
  - Model B TGO-only penalty (`U_TGO = 0.020 ppbv` on `Model_B_yonly`): `-7.65 nats` (21bg, `ess=56.6`), `-18.07 nats` (22sols, `ess=72.6`).
- **Critical Referee Findings (`GRIEF.md`):**
  1. 100% collinearity of all 3 daytime runs with strongly negative $\Delta\text{FOP} \in [-0.145, -0.106]\text{ mbar}$.
  2. Spectral line `2g` (50% of `Wefg` weight) shows no diurnal drop (Night `g = 0.488 ± 0.078`, Day `g = 0.406 ± 0.165 ppbv`); diurnal drop is driven by line `e` going negative (`-0.381 ± 0.241 ppbv`).
  3. Pure nighttime seasonal evidence is only weak-to-moderate ($\ln B = +1.75\text{–}1.91$).

## Checklist
- [x] `FREEZE.md` committed pre-unblinding (`2e9d99f`)
- [x] 3 independent models + analytical $C_0$-marginalization fix
- [x] 4,500 pre-unblinding controls passed 8/8 gates (`19259ea`)
- [x] `ASSUMPTIONS.md` (8 assumptions proved/counterexampled + verified in `tests/test_assumptions.py`)
- [x] 14/14 pytest unit + regression tests passing
- [x] Unblinded real MSL+TGO data (`results/unblinded_results.json`)
- [x] `GRIEF.md` written
- [x] Commit final artifacts & verify clean fresh-clone rerun (`FRESH_CLONE_EXACT_MATCH=OK`, 0-byte diff, 14/14 pytest passed)
