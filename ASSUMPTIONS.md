# ASSUMPTIONS.md — Explicit Audit of Implicit Assumptions (Proofs & Counterexamples)

Every implicit physical and statistical assumption in our three-model Mars methane analysis is catalogued below with either a **mathematical/numerical proof** or a **concrete counterexample** quantifying how its violation changes conclusions. All numerical claims are verified programmatically in `tests/test_assumptions.py`.

---

## A1. Diurnal PBL Height Ratio ($R_{\text{dn}} = h_{\text{day}} / h_{\text{night}}$) as a 1D Box Dilution Factor
- **Implicit Assumption:** In Model A, nocturnal trapping and daytime dilution are parameterized by a constant ratio $R_{\text{dn}} = C_{\text{night}}/C_{\text{day}}$ and mapped to a surface microseepage flux via $F_0 = C_0 n_{\text{atm}} h_{\text{night}} / \tau_{\text{night}}$ with nominal $h_{\text{night}} = 50\text{ m}, \tau_{\text{night}} = 10\text{ hr}$.
- **Verdict:** **COUNTEREXAMPLED (order-of-magnitude flux sensitivity).**
- **Concrete Counterexample:** In Gale Crater (diameter $154\text{ km}$, circular area $\pi (77\text{ km})^2 = 1.863 \times 10^4\text{ km}^2$; Moores et al. 2019 / Montmessin et al. 2021 effective basin area $2.7 \times 10^4\text{ km}^2$, Mount Sharp relief $5.5\text{ km}$), mesoscale MRAMS simulations show convergent nocturnal katabatic winds and daytime anabatic upslope venting with trade winds $v \sim 5\text{–}8\text{ m s}^{-1}$ (crater ventilation time $\tau_{\text{vent}} \sim 6\text{–}8\text{ hr}$). Using the exact ideal-gas surface number density at Gale ($P = 8.4\text{ mbar} = 840\text{ Pa}, T = 220\text{ K} \implies n_{\text{atm}} = P/(k_B T) = 2.7655 \times 10^{23}\text{ molecules m}^{-3}$; note that `FREEZE.md` carried an approximate prose figure $\sim 2.1 \times 10^{23}$ which is not retrofitted to preserve freeze integrity, while `src/models.py` computes the exact ideal-gas value), if the effective nocturnal trapping depth is $h_{\text{night}} = 500\text{ m}$ instead of $50\text{ m}$, then for the *exact same* observed $C_0 = 0.41\text{ ppbv}$:
  - $h_{\text{night}} = 50\text{ m} \implies F_0 = 1.575 \times 10^{11}\text{ mol m}^{-2}\text{ s}^{-1} = 3.724 \times 10^{-10}\text{ kg m}^{-2}\text{ sol}^{-1}$ ($1.326 \times 10^{-4}\text{ tonnes km}^{-2}\text{ Earth yr}^{-1}$).
  - $h_{\text{night}} = 500\text{ m} \implies F_0 = 1.575 \times 10^{12}\text{ mol m}^{-2}\text{ s}^{-1} = 3.724 \times 10^{-9}\text{ kg m}^{-2}\text{ sol}^{-1}$ ($1.326 \times 10^{-3}\text{ tonnes km}^{-2}\text{ Earth yr}^{-1}$), a **10x increase** that tightens the TGO $(f_{\text{emit}}, \tau_{\text{chem}})$ compatibility bound by 10x!
- **Mitigation:** We report TGO compatibility bounds explicitly as a function of $h_{\text{night}} \in [20, 500]\text{ m}$ rather than fixing a single point value.

---

## A2. Global Mixing Timescale ($\tau_{\text{mix}} \ll \tau_{\text{chem}}$) Implies Uniform Global Column $C_{\text{glob}}$
- **Implicit Assumption:** Steady-state global mass balance $C_{\text{glob}} = f_{\text{emit}} \bar{F} \tau_{\text{chem}} / N_{\text{col,Mars}}$ assumes atmospheric methane mixes globally before it is destroyed.
- **Verdict:** **PROVEN for $\tau_{\text{chem}} \gg \tau_{\text{mix}}$; COUNTEREXAMPLED for fast destruction ($\tau_{\text{chem}} \lesssim 1\text{ sol}$).**
- **Proof ($\tau_{\text{chem}} \gg \tau_{\text{mix}}$):** Global eddy/meridional mixing on Mars occurs on $\tau_{\text{mix}} \approx 60\text{–}120\text{ sols}$ ($\sim 0.15\text{ MY}$). For photolytic destruction $\tau_{\text{photo}} \approx 160\text{ MY}$, the Damköhler number $\text{Da} = \tau_{\text{mix}} / \tau_{\text{photo}} \approx 10^{-3} \ll 1$, so by Fickian conservation the global mixing ratio relaxes to $C_{\text{glob}}$ to within $\mathcal{O}(\text{Da}) \approx 0.1\%$.
- **Concrete Counterexample ($\tau_{\text{chem}} \lesssim 1\text{ sol}$):** If an unknown surface/dust/triboelectric sink destroys $\text{CH}_4$ with $\tau_{\text{chem}} = 1\text{ sol} = 88{,}775\text{ s}$ and horizontal eddy diffusivity $K_h = 10^6\text{ m}^2\text{ s}^{-1}$, the horizontal decay length is $L_{\text{decay}} = \sqrt{K_h \tau_{\text{chem}}} \approx 298\text{ km}$. At $r = 2000\text{ km}$ (e.g., TGO orbit 7067), the concentration is attenuated by $\exp(-r / L_{\text{decay}}) \approx 1.2 \times 10^{-3}$, decoupling Gale Crater from global TGO upper limits.

---

## A3. Photolytic Lifetime ($\tau_{\text{photo}} \approx 300\text{ Earth yr} \approx 160\text{ MY}$) vs. Fast Surface Destruction
- **Implicit Assumption:** Without an unknown sink, Mars $\text{CH}_4$ survives $\tau_{\text{photo}} \approx 160\text{ MY}$ against UV photolysis and $\text{O}(^1D)/\text{OH}$ oxidation.
- **Verdict:** **PROVEN INCOMPATIBLE with global or multi-site continuous seepage at MSL levels under TGO $< 0.020\text{ ppbv}$.**
- **Mathematical Proof:** Using $N_{\text{col,Mars}} = 2.399 \times 10^{27}\text{ mol m}^{-2}$ and the exact ideal-gas flux $F_0(C_0=0.41\text{ ppbv}, h_{\text{night}}=50\text{ m}, \tau_{\text{night}}=10\text{ hr}) = 1.575 \times 10^{11}\text{ mol m}^{-2}\text{ s}^{-1}$:
  - If seepage were global ($f_{\text{emit}} = 1$) for $\tau_{\text{photo}} = 160\text{ MY}$, $C_{\text{glob}} = 623.4\text{ ppbv}$ — exceeding Montmessin (2021) $0.020\text{ ppbv}$ by **$31{,}170\times$**!
  - Even if **only** Gale Crater emits ($f_{\text{Gale}} = 2.7 \times 10^4 / 1.448 \times 10^8 = 1.865 \times 10^{-4}$, Moores 2019 / Montmessin 2021 area), $C_{\text{glob}} = 0.1162\text{ ppbv}$ — exceeding $0.020\text{ ppbv}$ by **$5.8\times$** (requiring $\tau_{\text{chem}} \le 27.5\text{ MY}$). Using the strict $154\text{ km}$ circular area ($\pi \times 77^2 = 1.863 \times 10^4\text{ km}^2$, $f_{\text{Gale,circle}} = 1.286 \times 10^{-4}$), $C_{\text{glob}} = 0.0802\text{ ppbv}$ — still exceeding $0.020\text{ ppbv}$ by **$4.0\times$** (requiring $\tau_{\text{chem}} \le 39.9\text{ MY}$).
  - Thus, under $\tau_{\text{photo}} = 160\text{ MY}$, continuous seepage at Gale requires either $f_{\text{emit}} \le 3.21 \times 10^{-5}$ ($< 1$ in $31{,}000$ of Mars's surface) OR a fast sink $\tau_{\text{chem}} \ll 160\text{ MY}$ OR a young source ($< 28\text{–}40\text{ MY}$).

---

## A4. Enrichment-Cell Blank Subtraction (`Full - Empty`) Assumes Constant Foreoptics Terrestrial $\text{CH}_4$
- **Implicit Assumption:** Subtracting `Empty` cell VMR from `Full` cell VMR removes the $\sim 35\text{–}55\text{ ppbv}$ terrestrial $\text{CH}_4$ trapped in the SAM-TLS foreoptics.
- **Verdict:** **COUNTEREXAMPLED (pressure/temperature mismatches & LPT slopes bias `Full - Empty`).**
- **Concrete Counterexample:** Let the foreoptics contain $C_{\text{FO}} = 40\text{ ppbv}$ equivalent signal proportional to foreoptics pressure $\text{FOP}$. A fractional mismatch $\Delta \text{FOP} / \text{FOP} = 5\%$ between Full and Empty segments (observed up to $-5.59\%$ on Sol 3959.28 and $+4.43\%$ on Sol 2076.06 in `MeanP&T`) creates a spurious cell residual of $0.05 \times 40 = 2.0\text{ ppbv}$ ($\sim 0.080\text{ ppbv}$ atmospheric after dividing by $\text{EF}=25$ — equal to $\sim 1\sigma$ of a single enriched run!). Furthermore, Zenodo Readme R10 explicitly documents that strong Laser Plate Temperature (`LP temp`) slopes reduce retrieved VMRs.
- **Mitigation:** Model C and Joint Model A+C directly regress `Full - Empty` against $\Delta\text{FOP}$, $\overline{\text{FOP}}$, $\Delta\text{FOT}$, $\Delta\text{LPTslope}$, secular mission drift, and cell memory.

---

## A5. Independence of Spectral Lines (`e`, `f`, `2g`) in Workbook Quadrature SEM
- **Implicit Assumption:** The Zenodo L2 workbook formula `stderr(Wefg) = sqrt(se_e^2 + se_f^2 + se_{2g}^2)/4` assumes zero correlation among lines `e`, `f`, `2g` across points in a segment.
- **Verdict:** **COUNTEREXAMPLED (correlated line noise breaks quadrature formula).**
- **Concrete Counterexample:** For $N=26$ points where $e_k, f_k, (2g)_k$ each have $\sigma = 20\text{ ppbv}$ and pairwise correlation $\rho = 0.5$:
  - True $\text{SEM}(W_{\text{efg}}) = \sqrt{\frac{3\sigma^2 + 6\rho\sigma^2}{16 N}} = \sqrt{\frac{6 \times 400}{16 \times 26}} = 2.40\text{ ppbv}$.
  - Quadrature formula yields $\sqrt{\frac{3 \times 400}{16 \times 26}} = 1.70\text{ ppbv}$ — **underestimating the true SEM by 29%** (inflating $\chi^2$ by $2\times$)!
- **Mitigation:** Our primary pipeline uses the model-free empirical SEM `std(Wefg, ddof=1)/sqrt(n)` and reports a full sensitivity check against the workbook quadrature SEM.

---

## A6. Constant Nominal Enrichment Factor ($\text{EF} = 25.0$) Across All 22 Enriched Sols
- **Implicit Assumption:** Dividing $\Delta\text{VMR}_{\text{cell}}$ by constant $\text{EF} = 25.0$ ignores $\pm 8\%$ run-to-run EF variations and $\pm 10\%$ seasonal global-pressure normalization ($p_{\text{mult}} \in [0.877, 1.076]$).
- **Verdict:** **PROVEN BOUNDED ($\le 10\%$ amplitude perturbation; cannot explain $3\times$ seasonal or $>5\times$ diurnal contrast).**
- **Proof:** If true signal is constant $C_0$ and $\text{EF}(L_s)$ or $p_{\text{mult}}(L_s)$ varies sinusoidally by $\pm \delta$ ($\delta = 0.10$), the induced apparent seasonal amplitude is strictly bounded by $A_{s,\text{spurious}} \le \delta = 0.10$, whereas the MSL seasonal contrast ($0.24\text{–}0.65\text{ ppbv}$) corresponds to $A_s \approx 0.45\text{–}0.50$, and diurnal contrast ($R_{\text{dn}} \gtrsim 5\text{–}10$) cannot be produced by $\pm 10\%$ EF jitter. We cross-check all Model A metrics on Webster (2018) Table 1 (exact per-run EF & $p_{\text{mult}}$) as well as the 22-sol L2 dataset.

---

## A7. TGO Upper Limit as a Uniform Global Constraint ($0.020\text{ ppbv}$ vs. Near-Gale $0.100\text{–}0.450\text{ ppbv}$)
- **Implicit Assumption:** Applying Montmessin (2021)'s annual global mean $U_{\text{M21}} = 0.020\text{ ppbv}$ to constrain Gale Crater assumes vertical mixing to 15–35 km altitude.
- **Verdict:** **COUNTEREXAMPLED (equatorial dust blocks TGO below 11–35 km near Gale).**
- **Concrete Counterexample:** Montmessin et al. (2021, Fig. 7 & Fig. 9) show that equatorial dust forces ACS tangent altitudes above 11–35 km near Gale Crater, yielding near-Gale upper limits of $0.100\text{–}0.450\text{ ppbv}$ (5–22x weaker than the $0.020\text{ ppbv}$ mid-latitude global average). If methane were destroyed within hours before reaching mid-latitudes or $>10\text{ km}$ altitude, only the $0.100\text{ ppbv}$ near-Gale bound applies. We therefore report compatibility bounds for all three regimes: $0.020$, $0.050$, and $0.100\text{ ppbv}$.

---

## A8. Stationary Homogeneous Poisson Plumes in Model B
- **Implicit Assumption:** Model B assumes episodic plumes occur at a constant rate $\lambda$ independent of $L_s$ and LTST.
- **Verdict:** **COUNTEREXAMPLED if plumes are seasonally triggered or diurnally trapped.**
- **Concrete Counterexample:** If a plume releases at $L_s \approx 150^\circ$ every Mars year, Model B ignores the phase alignment across multiple Mars years and treats each high run as an independent draw from an exponential tail, losing $\Delta \ln Z \sim 5\text{–}15$ relative to a phase-coherent seasonal model (Model A). This makes the Bayes factor $\ln B_{A,B}$ a direct, quantitative test of phase-coherent diurnal/seasonal containment versus phase-blind episodic plumes.
