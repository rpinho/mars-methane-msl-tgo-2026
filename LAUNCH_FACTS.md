# LAUNCH_FACTS.md — Verified Numbers & Claim Boundaries

**Repository:** `rpinho/mars-methane-msl-tgo-2026`  
**Author:** Ricardo Pinho (ORCID `0009-0006-2744-2599`)  
**Referee Status:** Independent blind `CLEAN_ROOM` referee **R2 VERDICT: ACCEPT** (`REFEREE_R2.md`), 15/15 pytest passing, bit-for-bit reproducible from a fresh clone. Not externally peer-reviewed.  
**Zenodo DOI:** https://doi.org/10.5281/zenodo.25158957 (Concept DOI: https://doi.org/10.5281/zenodo.25158956)

---

## Verified Quantitative Receipts

1. **Dataset & Pre-Unblinding Validation (`results/swarm_controls.json`):**
   - 22 Level-2 enriched MSL Curiosity SAM-TLS runs (Sol 573.08–4101.04, ~5.5 Mars Years; Zenodo `21431241`) + published ExoMars TGO ACS/NOMAD upper limits (`data/published_tables.json`).
   - 4,500 pre-unblinding synthetic trials (`2,500` injections + `2,000` null controls): **8/8 frozen gates PASSED** (`I1`–`I4`, `N1`–`N4`; false-positive rates `0.000–0.001`).

2. **All 22 Enriched Sols (`results/unblinded_results.json`):**
   - Sol 2442.16 spike: `+20.592 ± 0.181 ppbv` (empirical SEM).
   - Model B (episodic plumes) beats Model A (seasonal + diurnal microseepage) by $\ln B_{B,A} = +5921.9$ (`logZ = -20.71` vs `-5942.65`).
   - Sol 2446.08 (4 sols later) returns to `+0.029 ± 0.094 ppbv`, falsifying slow cell-memory carryover ($z = -3.74$ negative lag-1 slope).

3. **21 Background Sols (Excluding Sol 2442.16; 18 Night + 3 Day):**
   - Weighted means: Night = `0.3966 ppbv`, Day = `0.1023 ppbv`.
   - Model A: $C_0 = 0.401\text{ ppbv}$, $A_s = 0.277 \pm 0.096$, $\phi_s = 199.8^\circ$, $R_{\text{dn}} = 8.41$ (90% CI `[1.97, 40.47]`).
   - Bayes factors: $\ln B_{A, 0\text{zero}} = +120.22$, $\ln B_{A, 0\text{const}} = +5.25$, $\ln B_{A, C\text{pure}} = +13.50$, $\ln B_{A+C, C\text{pure}} = +7.57$, $\ln B_{A, B\text{yonly}} = -1.32$.
   - Pure nighttime seasonal modulation (18 night sols): $\ln B_{\text{seas}, 0\text{const}} = +1.754$ (Webster 2018 Table 1, 10 sols: `+1.912`, $A_s = 0.295$, $\phi_s = 195.6^\circ$) — weak-to-moderate, not decisive on its own.

4. **MSL + ExoMars TGO Photolytic Incompatibility & Plume Bounds:**
   - Under standard $\tau_{\text{photo}} = 160\text{ MY}$, continuous Gale seepage ($C_0 = 0.401\text{ ppbv}$, $h_{\text{night}} = 50\text{–}200\text{ m}$) predicts global column `0.114–0.455 ppbv` (`5.7–22.8×` TGO `0.020 ppbv`) for the Moores/Montmessin basin area ($2.7 \times 10^4\text{ km}^2$), or `0.0785–0.314 ppbv` (`3.9–15.7×` TGO) for the 154 km circular crater ($1.863 \times 10^4\text{ km}^2$).
   - Compatibility requires $\tau_{\text{chem}} \le 7.0\text{–}28.1\text{ MY}$ ($2.7 \times 10^4\text{ km}^2$) / $\le 10.2\text{–}40.8\text{ MY}$ ($1.863 \times 10^4\text{ km}^2$) Gale-only, or $\le 3.5\text{ sols}$ global, or $f_{\text{emit}} \le 3.28 \times 10^{-5}$ ($h_{\text{night}} = 50\text{ m}$).
   - Post-2019-spike TGO orbit 7067 (`0.013 ppbv` at 2000 km, 4 days): consistent with 2D eddy diffusion for plume mass $M_p \le 39.3\text{ tonnes}$.

5. **Two Critical Instrumental / Spectral Audit Findings (`GRIEF.md`):**
   - **100% Daytime $\Delta\text{FOP}$ Collinearity:** All 3 daytime enriched runs have $\Delta\text{FOP} \in [-0.145, -0.106]\text{ mbar}$ vs. all 19 nighttime runs in $[-0.036, +0.152]\text{ mbar}$ (mean `+0.017 mbar`).
   - **Spectral Line `2g` Discrepancy:** Line `2g` (50% of `Wefg` weight) shows no statistically significant diurnal drop (Night $g = +0.488 \pm 0.078$, Day $g = +0.406 \pm 0.165\text{ ppbv}$; $0.45\sigma$). The daytime `Wefg` drop is driven by line `e` swinging negative (`-0.381 ± 0.241 ppbv`).

---

## Claim Boundaries & Disclosure

- We do **not** claim biological or abiotic origin of Martian methane, nor decisive proof of a seasonal sinusoid or diurnal PBL trapping.
- We establish quantitatively that **either** Martian methane requires a hybrid emission mechanism plus an unknown fast sink or extreme spatial fine-tuning, **or** the persistent `~0.40 ppbv` `Full - Empty` background and daytime drop contain unmodeled nonlinear instrumental/spectral systematics.
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
