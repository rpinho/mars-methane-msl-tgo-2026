# GRIEF.md — Harsh Referee Self-Attack on Unblinded Mars Methane Results

This document attacks our own unblinded results (`results/unblinded_results.json`) as the harshest possible *Nature* / *Science* / *JGR-Planets* referee. Nothing is swept under the rug.

---

## Grief 1: 100% Collinearity Between Daytime Runs and Negative Foreoptics Pressure Mismatch ($\Delta\text{FOP}$)
- **Attack:** Look at `sol_table` in `results/unblinded_results.json`. Every single one of the **3 daytime enriched runs** has a strongly negative Foreoptics Pressure mismatch ($\Delta\text{FOP} = \text{FOP}_{\text{Full}} - \text{FOP}_{\text{Empty}}$):
  - Sol 2615.48 (LTST 11.5h): $\Delta\text{FOP} = -0.129\text{ mbar}$ ($-2.35\%$)
  - Sol 2644.51 (LTST 12.2h): $\Delta\text{FOP} = -0.106\text{ mbar}$ ($-1.88\%$)
  - Sol 3959.28 (LTST 6.7h): $\Delta\text{FOP} = -0.145\text{ mbar}$ ($-5.59\%$)
  Meanwhile, all 19 nighttime runs have $\Delta\text{FOP} \in [-0.036, +0.152]\text{ mbar}$ (mean $+0.017\text{ mbar}$).
- **Why this hurts Model A:** Our linear nuisance Model C tested a *linear* $\beta_{\text{dFOP}}$ across all sols ($z = +1.02$, non-significant) and concluded Model A beats Model C by $\ln B_{A, C\text{pure}} = +13.50$. **However**, because `is_day` and `delta_fop < -0.10 mbar` are **100% collinear**, a *nonlinear* or *threshold* foreoptics thermal-pressure artifact occurring during daytime SAM warming could produce the exact same daytime drop (`0.102 ppbv` vs `0.397 ppbv` at night) without any diurnal PBL trapping of Martian methane!
- **Disposition:** Disclosed transparently. With only $N_{\text{day}} = 3$ daytime enriched runs, all sharing $\Delta\text{FOP} < -0.10\text{ mbar}$, no statistical model can fully separate daytime PBL dilution from a daytime-specific foreoptics pressure transient without new daytime SAM runs held at $|\Delta\text{FOP}| < 0.02\text{ mbar}$.

---

## Grief 2: Spectral Line `2g` (50% of `Wefg` Weight) Shows NO Statistically Significant Diurnal Drop
- **Attack:** The Zenodo L2 `Wefg` observable is a weighted average of three ro-vibrational $\text{CH}_4$ lines: `Wefg = (e + f + 2g) / 4`. Auditing the three lines separately on the 21 background sols reveals a stark internal inconsistency:
  - **Line `e`:** Night $= +0.526 \pm 0.080\text{ ppbv}$, Day $= -0.381 \pm 0.241\text{ ppbv}$ (drop $= 0.91\text{ ppbv}$, with daytime going *negative*).
  - **Line `f`:** Night $= +0.275 \pm 0.073\text{ ppbv}$, Day $= -0.010 \pm 0.204\text{ ppbv}$ (drop $= 0.29\text{ ppbv}$).
  - **Line `2g` (`2 * g`):** Night $= +0.976 \pm 0.155\text{ ppbv}$ ($g = +0.488 \pm 0.078$), **Day $= +0.812 \pm 0.330\text{ ppbv}$ ($g = +0.406 \pm 0.165$)** — difference is only $0.08 \pm 0.18\text{ ppbv}$ ($0.45\sigma$, consistent with **no diurnal drop at all**!).
- **Why this hurts Model A:** True atmospheric $\text{CH}_4$ must attenuate all three absorption lines (`e`, `f`, `g`) identically! The fact that the strongest-weighted line (`g`) remains near `+0.41 ppbv` during the day while the daytime drop in `Wefg` is driven primarily by line `e` swinging to `-0.38 ppbv` is a major red flag for line-specific spectral baseline/fringe systematics (consistent with the skepticism raised in the JGR-Planets literature).
- **Disposition:** Disclosed prominently. This is a concrete, falsifiable spectral diagnostic that weakens any claim of unambiguous diurnal PBL trapping.

---

## Grief 3: Pure Seasonal Modulation Evidence Is Only Weak-to-Moderate ($\ln B < 2$), Not Decisive
- **Attack:** While full Model A (seasonal + diurnal) achieves $\ln B_{A, 0\text{const}} = +5.25$ on the 21 background sols, isolating **pure seasonal modulation** on the 18 nighttime background sols yields only:
  - Zenodo L2 (18 nighttime background sols): $\ln B_{\text{seas}, 0\text{const}} = +1.754$ ($A_s = 0.277 \pm 0.096$, $\phi_s = 199.8^\circ$).
  - Webster et al. (2018) Table 1 (10 nighttime sols): $\ln B_{\text{seas}, 0\text{const}} = +1.912$ ($A_s = 0.295$, $\phi_s = 195.6^\circ$).
- **Why this hurts:** On the Jeffreys scale, $\ln B \approx 1.75\text{–}1.91$ is merely *weak/positive* evidence (Bayes factor $\approx 5.8\text{–}6.8:1$), far below decisive ($\ln B > 5$, $150:1$). Furthermore, on the 21 background sols, phase-blind heavy-tailed **Model B (`yonly`)** actually slightly *outperforms* Model A by $\ln B_{B,A} = +1.32$ (`logZ = -4.82` vs `-6.14`), because the excess scatter across sols is accommodated just as well by a non-seasonal right-skewed plume-tail distribution as by a sinusoid!
- **Disposition:** Disclosed transparently. We do NOT claim decisive evidence for a seasonal sinusoid alone; the decisive Bayes factor ($\ln B = +5.25$) requires the 3 daytime runs (which are subject to Griefs 1 and 2).

---

## Grief 4: No Single Model Explains Both the Sol 2442 Spike and the Persistent Nighttime Background + TGO Upper Limits
- **Attack:**
  - Including Sol 2442.16 (`+20.592 ± 0.181 ppbv`), Model A collapses (`logZ = -5942.65`) and loses to Model B by $\ln B_{B,A} = +5921.9$.
  - Excluding Sol 2442.16, Model A fits the 21 background sols (`logZ = -6.14`), but under standard photolytic lifetime ($\tau_{\text{photo}} = 160\text{ MY}$), continuous seepage at Gale ($C_0 = 0.401\text{ ppbv}, h_{\text{night}} = 50\text{ m}$) predicts a global column of `0.114 ppbv` (`5.7x` Montmessin 2021's `0.020 ppbv` limit; `0.455 ppbv` / `22.8x` at $h_{\text{night}} = 200\text{ m}$) using the Moores (2019)/Montmessin (2021) Gale basin area ($2.7 \times 10^4\text{ km}^2$, $f_{\text{Gale}} = 1.865 \times 10^{-4}$), or `0.0785 ppbv` (`3.9x` TGO; `0.314 ppbv` / `15.7x` at $h_{\text{night}} = 200\text{ m}$) using the strict 154 km circular crater area ($\pi \times 77^2 = 1.863 \times 10^4\text{ km}^2$, $f_{\text{Gale,circle}} = 1.286 \times 10^{-4}$).
  - Conversely, Model B (episodic plumes) easily reconciles the Sol 2442 spike with TGO orbit 7067 (`0.013 ppbv` at 2000 km, 4 days later) for $M_p \le 39.3\text{ tonnes}$ (`0.0033 ppbv` at 10 tonnes), **but** fails to explain why 18/18 nighttime background sols sit at `+0.40 ppbv` when TGO constrains $C_{\text{glob}} < 0.020\text{ ppbv}$: imposing `U_TGO = 0.020 ppbv` alone on `Model_B_yonly` drops `logZ` by **7.65 nats** on the 21 background sols (`-4.82` → `-12.47`) and by **18.07 nats** on all 22 sols (`-20.71` → `-38.78`), while forcing `lambda_med` up to `15.5–16.6 MY^-1` (contradicting the 2 observed spikes, which drop the joint spike+TGO fit to `logZ = -35.97` on 21bg and `-58.95` on 22sols at `eff=1.0`).
- **Disposition:** This cleanly establishes the core scientific conclusion: **either** Martian methane requires a *hybrid* mechanism (continuous microseepage + episodic plumes) coupled with an **unknown fast destruction sink** ($\tau_{\text{chem}} \le 7.0\text{–}28.1\text{ MY}$ for $2.7 \times 10^4\text{ km}^2$ or $\le 10.2\text{–}40.8\text{ MY}$ for $1.863 \times 10^4\text{ km}^2$ Gale-only; or $\le 3.5\text{ sols}$ for global seepage) or extreme spatial fine-tuning ($f_{\text{emit}} < 3.28 \times 10^{-5}$), **or** the persistent `~0.40 ppbv` background offset in `Full - Empty` contains an unmodeled nonlinear instrumental systematic from the `~40 ppbv` terrestrial foreoptics methane background.

---

## Grief 5: Sensitivity to Quadrature SEM, Nominal EF = 25.0, and Gate I3 Spike-Count Proxy
- **Attack:** (a) Using Excel quadrature SEM (`sensitivity_22sols_quad_sem`) instead of empirical SEM, or fixed nominal `EF = 25.0` instead of exact per-run EF + REMS pressure normalization, could distort Bayes factors. (b) In pre-unblinding Gate I3 (`src/swarm_controls.py`), the enriched-only detection rate (`yonly_det_rate_lam_ge_1`, ignoring direct-ingest spike counts) was `0.858` (`< 0.90`), while `joint_det_rate_lam_ge_1` passed at `1.000` by counting any run with `n_spikes >= 1` OR `lnB_B_0_yonly > 5`.
- **Check:** (a) On the 21 background sols, the median ratio `quad_sem / emp_sem` is `0.94`, and our cross-check on Webster (2018) Table 1 (exact per-run EF + REMS pressure multipliers) yields $A_s = 0.295, \phi_s = 195.6^\circ, \ln B = +1.912$, in tight agreement with Zenodo L2 ($A_s = 0.277, \phi_s = 199.8^\circ, \ln B = +1.754$). (b) Under a strict $\lambda = 0$ null, observing $n_{\text{spikes}} \ge 1$ has zero likelihood ($\ln B = +\infty$), so `joint_det_rate = 1.000` is mathematically exact for the joint likelihood; however, we explicitly report `yonly_det_rate = 0.858` to disclose that sparse 22-sol enriched sampling alone misses ~14% of $\lambda \ge 1\text{ MY}^{-1}$ plume injections when no spike count is included.
