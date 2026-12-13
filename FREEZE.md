# FREEZE.md — Pre-Unblinding Analysis Plan (Mars Atmospheric Methane Disequilibrium)

**Status:** FROZEN BEFORE UNBLINDING REAL TARGET DATA  
**Created (UTC):** 2026-12-13  
**Workspace:** `rpinho/mars-methane-msl-tgo-2026`  
**Blinding Protocol:** No statistical inference, model fitting, Bayes-factor scoring, or hypothesis testing has been performed on real MSL SAM-TLS or ExoMars TGO CH4 abundances prior to committing this document and passing all pre-unblinding synthetic injection and null control gates.

---

## 1. Frozen Public Datasets

1. **MSL SAM-TLS Level-2 Enriched Dataset (Zenodo 21431241)**
   - File: `data/raw/TLS-CH4_EnrichmentResults_Zenodo_RedoNov2026.xlsx` (Webster, C. R., Zenodo record `21431241`).
   - Contents: 22 enriched SAM-TLS runs spanning Sol 573.08 to Sol 4101.04 (~5.5 Mars Years), each with point-by-point L2 Herriott cell `Full` and `Empty` segments: `Hcell P raw`, `FOP raw`, `FOP corrected`, `FO Temp`, `LP temp`, `Hcell Temp`, `e-vmr`, `f-vmr`, `2*g-vmr`, `Wefg vmr`.
   - Local True Solar Time (LTST) is determined deterministically from the fractional sol (`frac(sol) * 24 h`). Daytime runs are defined a priori as `06:00 <= LTST <= 18:00` (fractional sol in `[0.25, 0.75]`); nighttime runs as `LTST < 06:00` or `LTST > 18:00`.
   - Solar longitude $L_s(\text{sol})$ is computed deterministically via Kepler's equation for Mars (MSL landing Sol 0 = 2012-08-06, $L_{s,0} = 150.6^\circ$, tropical year = $668.5991\text{ sols}$, $e = 0.09341$, $L_{s,\text{peri}} = 250.99^\circ$), verified against published $L_s$ values in Webster et al. (2018) Table 1.
   - Cell-level signal reduction: For each sol $i$, we compute $\Delta \text{VMR}_{\text{cell}, i} = \overline{W}_{\text{Full}, i} - \overline{W}_{\text{Empty}, i}$ (in ppbv inside the Herriott cell) and its empirical SEM $\sigma_{\text{cell}, i} = \sqrt{s^2_{\text{Full}, i}/n_{\text{Full}, i} + s^2_{\text{Empty}, i}/n_{\text{Empty}, i}}$ (and separately record the Excel quadrature SEM for audit). Atmospheric mixing ratio is $y_i = \Delta \text{VMR}_{\text{cell}, i} / \text{EF}_i$ with nominal enrichment factor $\text{EF} = 25.0$ (calibrated/cross-checked against Webster et al. 2018 Table 1 overlapping sols 573–1709).
2. **MSL SAM-TLS Published Summary & Direct-Ingest Spikes (`data/published_tables.json`)**
   - Webster et al. (2018), *Science* 360, 1093, Table 1 (10 enriched nighttime sols, Sol 573.08–1709.00, global-pressure-normalized ppbv $\pm$ 1 SEM).
   - Webster et al. (2015), *Science* 347, 415 (Sol 466–526 60-sol plume, mean $7.19 \pm 1.03\text{ ppbv}$ SEM, peak $9.34 \pm 2.16\text{ ppbv}$).
   - Webster et al. (2021), *A&A* 650, A166 & Montmessin et al. (2021) (Sol 2442 June 2019 spike, $19\text{–}21 \pm 2\text{ ppbv}$, returning to background by Sol 2446).
3. **ExoMars TGO ACS & NOMAD Upper Limits (`data/published_tables.json`)**
   - Korablev et al. (2019), *Nature* 568, 517: global $1\sigma$ upper limit $U_{\text{K19}} = 0.050\text{ ppbv}$ ($L_s = 163^\circ\text{–}241^\circ$).
   - Montmessin et al. (2021), *A&A* 650, A140: global annual mean $1\sigma$ upper limit $U_{\text{M21}} = 0.020\text{ ppbv}$; 9 near-Gale occultations ($<600\text{ km}$, 11–45 km alt, best $0.100\text{ ppbv}$ at 328 km, 11 km); post-2019-spike orbit 7067 ($0.013\text{ ppbv}$ at 2000 km, 4 days later).
   - Knutsen et al. (2021), *Icarus* 357, 114266: NOMAD lowest $1\sigma$ upper limit $U_{\text{Kn21}} = 0.061\text{ ppbv}$ at 18.8 km.

---

## 2. Three Genuinely Independent Physical / Statistical Models

Let $\mathbf{y} = \{y_i, \sigma_i\}$ denote the enriched SAM-TLS atmospheric $\text{CH}_4$ observations (ppbv) at sols $t_i$, solar longitudes $L_{s,i}$, and day/night indicator $d_i \in \{0=\text{night}, 1=\text{day}\}$.

### Null Baseline ($M_0$): Constant Background / Zero Signal
- $M_{0,\text{zero}}$: $\mu_i = 0$ (no Martian methane; TGO-consistent).
- $M_{0,\text{const}}$: $\mu_i = c_0 \ge 0$ (constant, non-seasonal, non-diurnal background).
- Joint TGO likelihood for any model predicting global column mixing ratio $C_{\text{glob}}$:
  $$\ln \mathcal{L}_{\text{TGO}}(C_{\text{glob}}) = -\frac{1}{2} \left(\frac{\max(0, C_{\text{glob}})}{U_{\text{TGO}}}\right)^2$$
  evaluated at both $U_{\text{TGO}} = 0.050\text{ ppbv}$ (Korablev 2019) and $U_{\text{TGO}} = 0.020\text{ ppbv}$ (Montmessin 2021), with a one-sided Gaussian upper-limit likelihood centered at 0.

### Model A: Diurnal Planetary-Boundary-Layer (PBL) Trapping + Continuous Microseepage Box Model
- **Physics:** Subsurface microseepage inside Gale Crater emits $\text{CH}_4$ at a seasonally modulated flux:
  $$F(L_s) = F_0 \left[1 + A_s \cos(L_s - \phi_s)\right], \quad A_s \in [0, 1], \;\phi_s \in [0, 2\pi)$$
- **Diurnal PBL trapping:** During the night, a collapsed nocturnal inversion layer of effective depth $h_{\text{night}}$ (with crater ventilation timescale $\tau_{\text{vent}}$) traps seeping $\text{CH}_4$ near the surface, yielding nocturnal surface mixing ratio:
  $$C_{\text{night}}(L_s) = C_0 \left[1 + A_s \cos(L_s - \phi_s)\right]$$
  where $C_0 = \frac{F_0 \tau_{\text{night}}}{n_{\text{atm}} h_{\text{night}}}$ (with $n_{\text{atm}} \approx 2.1 \times 10^{23}\text{ molecules m}^{-3}$ at Gale surface $P=8.4\text{ mbar}, T=220\text{ K}$).
- During the day, convective PBL expansion to $h_{\text{day}} \gg h_{\text{night}}$ and upslope crater venting dilutes surface $\text{CH}_4$ by the diurnal trapping ratio $R_{\text{dn}} = C_{\text{night}} / C_{\text{day}} \ge 1$:
  $$C_{\text{day}}(L_s) = \frac{C_{\text{night}}(L_s)}{R_{\text{dn}}}$$
- **Global mass-balance link to TGO:** Continuous seepage over active fraction $f_{\text{emit}} = A_{\text{emit}} / A_{\text{Mars}}$ with atmospheric destruction lifetime $\tau_{\text{chem}}$ (in Mars years; photolytic baseline $\tau_{\text{photo}} \approx 160\text{ MY} \approx 300\text{ Earth yr}$) yields steady-state global column mixing ratio:
  $$C_{\text{glob}} = \frac{f_{\text{emit}} \, \bar{F} \, \tau_{\text{chem}}}{N_{\text{col,Mars}}}$$
  where $N_{\text{col,Mars}} \approx 2.3 \times 10^{27}\text{ molecules m}^{-2}$ (global mean column density of Mars's atmosphere).
- **Parameters (MSL-only fit):** $\theta_A = (C_0, A_s, \phi_s, \ln R_{\text{dn}})$ with weakly informative priors: $C_0 \sim \text{Uniform}(0, 3)\text{ ppbv}$, $A_s \sim \text{Uniform}(0, 1)$, $\phi_s \sim \text{Uniform}(0, 2\pi)$, $\ln R_{\text{dn}} \sim \text{Uniform}(0, \ln 50)$.
- **Joint MSL+TGO compatibility:** Maps posterior $F_0(C_0, h_{\text{night}}, \tau_{\text{night}})$ onto the $(f_{\text{emit}}, \tau_{\text{chem}})$ plane constrained by $C_{\text{glob}} < U_{\text{TGO}}$.

### Model B: Episodic Poisson-Plume + Global Eddy-Diffusion Mixing Model
- **Physics:** Methane is released in discrete episodic plumes arriving as a homogeneous Poisson process with rate $\lambda$ [events / MY] (and optional seasonal modulation tested as an extension). Each plume injects mass $M_p$ [tonnes $\text{CH}_4$] locally, producing an initial Gale concentration $C_{\text{peak}}$ that decays locally on ventilation/dispersion timescale $\tau_{\text{local}}$ [sols]:
  $$C_{\text{plume}}(t) = \sum_{k} C_{\text{peak}, k} \exp\left(-\frac{t - t_k}{\tau_{\text{local}}}\right) \mathbf{1}_{t \ge t_k}$$
  on top of an accumulated globally mixed steady-state background $C_{\text{glob}}(\lambda, M_p, \tau_{\text{chem}}) = \frac{\lambda M_p \tau_{\text{chem}}}{M_{\text{atm}} (\mu_{\text{CH4}}/\mu_{\text{CO2}})}$, where $M_{\text{atm}} = 2.5 \times 10^{16}\text{ kg}$ and $\mu_{\text{CH4}}/\mu_{\text{CO2}} = 16.04/44.01 = 0.3645$.
- **Observational likelihood:**
  1. Direct-ingest spike counts ($N_{\text{spikes}}$ observed over monitoring span $T_{\text{obs}}$ with duty-cycle detection efficiency $\epsilon(\tau_{\text{local}})$) follow a Poisson likelihood $\text{Poisson}(\lambda T_{\text{obs}} \epsilon)$.
  2. Enriched SAM-TLS measurements follow a heavy-tailed mixture likelihood: with probability $p_{\text{hit}} = 1 - \exp(-\lambda \tau_{\text{local}} / 668.6)$, a measurement samples a decaying plume tail (exponentially distributed excess with scale $C_{\text{tail}}$); otherwise it samples the globally mixed background $C_{\text{glob}}$.
  3. TGO global upper limit constrains $C_{\text{glob}} < U_{\text{TGO}}$, and TGO post-2019-spike orbit 7067 constrains radial eddy-diffusion dispersion $C(r=2000\text{ km}, \Delta t=4\text{ d}) < 0.013\text{ ppbv}$ with horizontal eddy diffusivity $K_h$.
- **Parameters:** $\theta_B = (\ln \lambda, C_{\text{glob}}, \ln C_{\text{tail}}, \ln \tau_{\text{local}})$.

### Model C: Instrument Foreoptics / Enrichment-Cell Memory & Background-Trend Nuisance Model
- **Physics / Instrument systematics:** Tests whether the apparent `Full - Empty` SAM-TLS signal is an instrumental artifact driven by terrestrial $\text{CH}_4$ ($\sim 30\text{–}60\text{ ppbv}$ equivalent) trapped in the TLS foreoptics (FO) and/or Herriott cell memory, without requiring any Martian atmospheric $\text{CH}_4$:
  $$\Delta \text{VMR}_{\text{cell}, i} = \beta_0 + \beta_{\text{FOP}} \Delta \text{FOP}_i + \beta_{\text{FOPmean}} (\overline{\text{FOP}}_i - \text{FOP}_0) + \beta_{\text{FOT}} \Delta \text{FOT}_i + \beta_{\text{LPT}} \Delta \text{LPTslope}_i + \beta_{\text{drift}} \frac{t_i - t_0}{1000} + \beta_{\text{mem}} \Delta \text{VMR}_{\text{cell}, i-1} e^{-(t_i - t_{i-1})/\tau_{\text{mem}}}$$
  where:
  - $\Delta \text{FOP}_i = \overline{\text{FOP}}_{\text{Full}, i} - \overline{\text{FOP}}_{\text{Empty}, i}$ (foreoptics pressure mismatch between Full and Empty segments, mbar),
  - $\overline{\text{FOP}}_i$ (mean foreoptics pressure, mbar — tracks terrestrial CH4 bleed/reservoir pressure),
  - $\Delta \text{FOT}_i = \overline{\text{FOT}}_{\text{Full}, i} - \overline{\text{FOT}}_{\text{Empty}, i}$ (foreoptics temperature mismatch, $^\circ$C),
  - $\Delta \text{LPTslope}_i = (d\text{LPT}/dt)_{\text{Full}, i} - (d\text{LPT}/dt)_{\text{Empty}, i}$ (laser plate temperature slope difference, $^\circ$C/hr — explicitly noted in Zenodo Readme R10 as affecting retrieved VMRs!),
  - Secular drift $\beta_{\text{drift}}$ over mission sols,
  - Cell memory carryover $\beta_{\text{mem}}$ from previous enriched run.
- **Zero-Martian-CH4 constraint:** Model C predicts $C_{\text{glob}} = 0$ (perfectly consistent with TGO `< 0.020 ppbv`!).
- **Sub-variants tested:**
  - $M_{C,\text{pure}}$: Pure instrumental nuisance ($\beta_0$ allowed for constant cell offset, plus FOP/FOT/LPT/drift covariates, NO seasonal or diurnal Martian term).
  - $M_{C,\text{zero-offset}}$: Strict physical nuisance ($\beta_0 = 0$; only measurable FOP/FOT/LPT/drift/memory terms).
  - $M_{A+C}$: Joint atmospheric (Model A) + instrumental nuisance (Model C) to test whether MSL seasonal/diurnal signal survives after controlling for FOP/FOT/LPT/drift covariates!

---

## 3. Model Comparison & Bayesian Evidence

For every model $M_k$, we compute the **log marginal likelihood (Bayesian evidence)** $\ln Z_k = \ln \int \mathcal{L}(\mathbf{y} \mid \theta_k, M_k) \pi(\theta_k \mid M_k)\, d\theta_k$ using deterministic Sobol/Halton quasi-Monte Carlo integration (with $N_{\text{QMC}} = 16,384$ draws per model, cross-checked against Laplace approximation / importance sampling). Bayes factors are reported as $\ln B_{ij} = \ln Z_i - \ln Z_j$ (Jeffreys scale: $|\ln B| > 5$ = decisive).

---

## 4. Pre-Unblinding Swarm-the-Nulls Pass Gates

BEFORE running any statistic on real MSL+TGO data, we MUST execute and pass ALL 8 gates:

### A. Synthetic Planted Injections ($N \ge 2,000$: 1,000 Model A + 1,000 Model B + 500 Model C nuisance)
- **Gate I1 (Seasonal amplitude recovery):** Across 1,000 Model A injections ($A_s \in [0.2, 0.8]$, $C_0 \in [0.3, 0.8]\text{ ppbv}$), median relative bias of $\hat{A}_s$ is $< 15\%$ and Pearson $r(A_{s,\text{true}}, \hat{A}_s) \ge 0.85$.
- **Gate I2 (Diurnal trapping detection):** Across Model A injections with $R_{\text{dn}} \ge 5$ and $C_0 \ge 0.4\text{ ppbv}$, $\ge 90\%$ achieve $\ln B_{A,0} > 5$.
- **Gate I3 (Poisson plume rate recovery):** Across 1,000 Model B injections ($\lambda \in [0.5, 4.0]\text{ MY}^{-1}$), median relative error of $\hat{\lambda}$ is $< 25\%$ and $\ge 90\%$ of $\lambda \ge 1.0\text{ MY}^{-1}$ injections achieve $\ln B_{B,0} > 5$.
- **Gate I4 (Model discrimination A vs C):** $\ge 90\%$ of Model A injections prefer Model A over Model C ($\ln B_{A,C} > 2$), AND $\ge 90\%$ of pure instrumental FOP/LPT nuisance injections prefer Model C over Model A ($\ln B_{C,A} > 2$).

### B. Null Controls ($N \ge 2,000$: 1,000 $L_s$-scrambled + 1,000 constant-background / zero-signal)
- **Gate N1 (Constant-background FPR for Model A):** Under 1,000 constant-background nulls ($A_s = 0, R_{\text{dn}} = 1$), FPR for $\ln B_{A,0\text{const}} > 5$ is $< 1.0\%$.
- **Gate N2 ($L_s$-scrambled seasonal FPR):** Under 1,000 sol/$L_s$-scrambled nulls, FPR for claiming seasonal amplitude ($\ln B_{\text{seas},\text{const}} > 5$) is $< 2.0\%$.
- **Gate N3 (Constant-background FPR for Model B):** Under 1,000 constant-background nulls ($\lambda = 0$), FPR for $\ln B_{B,0\text{const}} > 5$ is $< 1.0\%$.
- **Gate N4 (Nuisance absorption):** Under 500 zero-$\text{CH}_4$ + strong FOP/LPT artifact nulls, residual false-positive detection of Martian seasonal+diurnal $\text{CH}_4$ in $M_{A+C}$ over $M_C$ ($\ln B_{A+C, C} > 5$) is $< 1.0\%$.

---

## 5. Freeze Commitment
This file (`FREEZE.md`) will be committed to git BEFORE any code executes inference on real MSL or TGO data. Any post-unblinding deviations or discoveries will be documented in `GRIEF.md` and never retrofitted into `FREEZE.md`.
