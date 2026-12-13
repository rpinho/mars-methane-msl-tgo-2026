# Mars Atmospheric Methane Disequilibrium: Pre-Registered Bayesian Audit of MSL SAM-TLS L2 Data & ExoMars TGO Upper Limits

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25158957.svg)](https://doi.org/10.5281/zenodo.25158957)

**Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))  
**Status:** Independent blind `CLEAN_ROOM` referee **R2 VERDICT: ACCEPT** (15/15 tests passing; byte-for-byte reproducible from a fresh clone). Not externally peer-reviewed.  
**Zenodo DOI:** [10.5281/zenodo.25158957](https://doi.org/10.5281/zenodo.25158957) (Concept DOI: [10.5281/zenodo.25158956](https://doi.org/10.5281/zenodo.25158956))

---

## Executive Summary

This repository presents a pre-registered, pre-unblinding-frozen Bayesian model comparison and instrumental systematic audit of Martian atmospheric methane ($\text{CH}_4$) combining all **22 Level-2 enriched MSL Curiosity SAM-TLS runs** (Sol 573–4101, ~5.5 Mars Years; Webster, Zenodo `21431241`) with published **ExoMars Trace Gas Orbiter (TGO) ACS/NOMAD** upper limits (Korablev et al. 2019; Montmessin et al. 2021; Knutsen et al. 2021).

Before touching real target abundances, all models, priors, likelihoods, and 8 synthetic injection/null gates were frozen in [`FREEZE.md`](FREEZE.md) and validated across **4,500 synthetic trials** (`2,500` planted injections + `2,000` null controls; **8/8 gates passed**, `results/swarm_controls.json`).

### Core Findings

1. **No Single Model Explains All Observations (`results/unblinded_results.json`):**
   - **All 22 enriched sols (including Sol 2442.16 `+20.592 ± 0.181 ppbv`):** Model B (episodic plumes) decisively beats Model A (seasonal + diurnal microseepage) by $\ln B_{B,A} = +5921.9$ (`logZ = -20.71` vs `-5942.65`). Four sols later (Sol 2446.08), SAM-TLS returns to `+0.029 ± 0.094 ppbv`, falsifying slow Herriott-cell memory carryover ($z = -3.74$ negative lag-1 slope).
   - **21 background sols (excluding Sol 2442.16; 18 night + 3 day):** Weighted mean is `0.3966 ppbv` (night) vs `0.1023 ppbv` (day). Full Model A gives $C_0 = 0.401\text{ ppbv}$, $A_s = 0.277 \pm 0.096$, $\phi_s = 199.8^\circ$, $R_{\text{dn}} = 8.41$ (90% CI `[1.97, 40.47]`), with $\ln B_{A, 0\text{const}} = +5.25$ and $\ln B_{A, C\text{pure}} = +13.50$. However, **pure nighttime seasonal modulation** (18 night sols) is only weak-to-moderate ($\ln B_{\text{seas}, 0\text{const}} = +1.754$; cross-checked on Webster 2018 Table 1: `+1.912`).
   - **MSL vs. TGO Photolytic Incompatibility:** Under standard photolytic lifetime ($\tau_{\text{photo}} = 160\text{ MY}$), continuous Gale microseepage ($C_0 = 0.401\text{ ppbv}$) predicts a global column of `0.114–0.455 ppbv` (`5.7–22.8×` TGO's `0.020 ppbv` annual mean limit) for the Moores/Montmessin basin area ($2.7 \times 10^4\text{ km}^2$, $h_{\text{night}} = 50\text{–}200\text{ m}$), or `0.0785–0.314 ppbv` (`3.9–15.7×` TGO) for the strict 154 km circular crater ($1.863 \times 10^4\text{ km}^2$). Compatibility requires either an unknown fast destruction sink ($\tau_{\text{chem}} \le 7.0\text{–}28.1\text{ MY}$ for $2.7 \times 10^4\text{ km}^2$ / $\le 10.2\text{–}40.8\text{ MY}$ for $1.863 \times 10^4\text{ km}^2$ Gale-only; or $\le 3.5\text{ sols}$ global) or extreme spatial fine-tuning ($f_{\text{emit}} \le 3.28 \times 10^{-5}$ at $h_{\text{night}} = 50\text{ m}$). Conversely, post-2019-spike TGO orbit 7067 (`0.013 ppbv` at 2000 km, 4 days) is consistent with 2D eddy diffusion for plume mass $M_p \le 39.3\text{ tonnes}$.

2. **Two Concrete Instrumental & Spectral Red Flags (`GRIEF.md`):**
   - **100% Daytime $\Delta\text{FOP}$ Collinearity:** All 3 daytime enriched runs (Sols 2615.48, 2644.51, 3959.28) have strongly negative Foreoptics Pressure mismatch ($\Delta\text{FOP} \in [-0.145, -0.106]\text{ mbar}$), whereas all 19 nighttime runs have $\Delta\text{FOP} \in [-0.036, +0.152]\text{ mbar}$ (mean `+0.017 mbar`). No statistical model can fully separate daytime PBL dilution from a nonlinear daytime foreoptics pressure transient without new daytime runs held at $|\Delta\text{FOP}| < 0.02\text{ mbar}$.
   - **Line-by-Line Spectral Discrepancy (`2g` vs. `e`):** In `Wefg = (e + f + 2g) / 4`, the highest-weighted line `2g` (50% of weight) shows **no statistically significant diurnal drop** (Night $g = +0.488 \pm 0.078\text{ ppbv}$, Day $g = +0.406 \pm 0.165\text{ ppbv}$; $0.45\sigma$). The daytime `Wefg` drop is driven primarily by line `e` swinging negative (`-0.381 ± 0.241 ppbv` vs Night `+0.526 ± 0.080 ppbv`), a falsifiable diagnostic pointing toward line-specific spectral baseline/fringe systematics.

---

## Repository Structure

- [`FREEZE.md`](FREEZE.md) — Pre-unblinding frozen analysis plan, priors, models, and 8 control gates.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Explicit derivations, boundary checks, and counterexamples for 8 core physical/statistical assumptions.
- [`GRIEF.md`](GRIEF.md) — Harsh referee self-attack detailing all 5 instrumental, spectral, and statistical limitations.
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee audits (R1 minor revisions M1–M4 resolved; R2 `VERDICT: ACCEPT`).
- [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Concise verified facts and claim-boundary summary.
- [`src/`](src/) — Deterministic data loader (`data_loader.py`), Mars ephemeris (`ephemeris.py`), Bayesian models (`models.py`), pre-unblinding control suite (`swarm_controls.py`), and unblinded analysis driver (`unblind_analysis.py`).
- [`tests/`](tests/) — 15 unit, assumption, and regression tests (`test_core.py`, `test_assumptions.py`).
- [`data/`](data/) — Raw Zenodo L2 workbook (`data/raw/TLS-CH4_EnrichmentResults_Zenodo_RedoNov2026.xlsx`) and verbatim published literature tables (`data/published_tables.json`).
- [`results/`](results/) — Exact JSON outputs (`swarm_controls.json`, `unblinded_results.json`).

---

## Reproduction from a Fresh Clone

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run all 15 unit, assumption, and regression tests
pytest -v

# 2. Reproduce results/unblinded_results.json bit-for-bit
python -m src.unblind_analysis

# 3. (Optional, ~40s) Re-run all 4,500 pre-unblinding synthetic controls
python -m src.swarm_controls
```

---

## Data Provenance & Attribution

- **MSL SAM-TLS L2 Enriched Workbook:** Webster, C. R., Zenodo record `21431241` (`TLS-CH4_EnrichmentResults_Zenodo_RedoNov2026.xlsx`, 22 enriched sols, Sol 573–4101).
- **MSL SAM-TLS Literature:** Webster et al. (2015), *Science* 347, 415–417; Webster et al. (2018), *Science* 360, 1093–1096; Webster et al. (2021), *A&A* 650, A166.
- **ExoMars TGO Literature:** Korablev et al. (2019), *Nature* 568, 517–520; Montmessin et al. (2021), *A&A* 650, A140; Knutsen et al. (2021), *Icarus* 357, 114266.

---

## Citation

```bibtex
@dataset{pinho_2026_mars_methane,
  author       = {Pinho, Ricardo},
  title        = {{Mars Atmospheric Methane Disequilibrium: Pre-Registered Bayesian Audit of MSL SAM-TLS L2 Data \& ExoMars TGO Upper Limits}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25158957},
  url          = {https://doi.org/10.5281/zenodo.25158957}
}
```

---

## AI-Assistance Disclosure & License

Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

Documentation, analysis artifacts, and summary tables are licensed under **CC-BY-4.0**; source code in `src/` and `tests/` is dual-licensed under **MIT** (see [`LICENSE`](LICENSE)).
