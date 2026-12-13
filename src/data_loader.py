"""Deterministic loader for MSL SAM-TLS L2 Zenodo workbook and published tables."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd

from src.ephemeris import is_daytime_sol, sol_to_ls, sol_to_ltst_hours

NOMINAL_EF = 25.0


@dataclass
class SegmentStats:
    n_points: int
    wefg_mean_ppbv: float
    wefg_emp_sem_ppbv: float
    wefg_quad_sem_ppbv: float
    e_mean_ppbv: float
    f_mean_ppbv: float
    twog_mean_ppbv: float
    fop_mean_mbar: float
    fot_mean_c: float
    lpt_mean_c: float
    lpt_slope_c_per_hr: float
    hcell_p_processed_mbar: float
    hcell_t_mean_c: float


def _parse_segment_sheet(ws: Any) -> SegmentStats:
    """Parse a single Full or Empty L2 sheet into summary statistics."""
    times = []
    fops = []
    fots = []
    lpts = []
    hcell_ps = []
    hcell_ts = []
    e_vals = []
    f_vals = []
    twog_vals = []
    wefg_vals = []

    for r in range(2, ws.max_row + 1):
        pt = ws.cell(r, 1).value
        # Only numeric point rows; stop/skip summary rows ('Mean=', 'stderr=', None)
        if not isinstance(pt, (int, float)):
            continue
        t_sec = ws.cell(r, 2).value
        lpt = ws.cell(r, 5).value
        fot = ws.cell(r, 6).value
        hcell_p = ws.cell(r, 9).value
        fop_corr = ws.cell(r, 10).value
        hcell_t = ws.cell(r, 11).value
        e_v = ws.cell(r, 14).value
        f_v = ws.cell(r, 15).value
        twog_v = ws.cell(r, 16).value
        wefg_v = ws.cell(r, 17).value

        if wefg_v is None or not isinstance(wefg_v, (int, float)):
            continue
        if np.isnan(wefg_v):
            continue

        times.append(float(t_sec))
        fops.append(float(fop_corr))
        fots.append(float(fot))
        lpts.append(float(lpt))
        hcell_ps.append(float(hcell_p))
        hcell_ts.append(float(hcell_t))
        e_vals.append(float(e_v) * 1e9)
        f_vals.append(float(f_v) * 1e9)
        twog_vals.append(float(twog_v) * 1e9)
        wefg_vals.append(float(wefg_v) * 1e9)

    n = len(wefg_vals)
    if n < 2:
        raise ValueError(f"Sheet {ws.title} has fewer than 2 valid numeric points ({n})")

    t_hr = np.asarray(times, dtype=float) / 3600.0
    lpt_arr = np.asarray(lpts, dtype=float)
    # Linear slope of Laser Plate Temp (deg C / hour)
    if np.ptp(t_hr) > 0:
        lpt_slope = float(np.polyfit(t_hr, lpt_arr, 1)[0])
    else:
        lpt_slope = 0.0

    e_arr = np.asarray(e_vals, dtype=float)
    f_arr = np.asarray(f_vals, dtype=float)
    twog_arr = np.asarray(twog_vals, dtype=float)
    wefg_arr = np.asarray(wefg_vals, dtype=float)

    emp_sem = float(np.std(wefg_arr, ddof=1) / np.sqrt(n))
    se_e = float(np.std(e_arr, ddof=1) / np.sqrt(n))
    se_f = float(np.std(f_arr, ddof=1) / np.sqrt(n))
    se_2g = float(np.std(twog_arr, ddof=1) / np.sqrt(n))
    quad_sem = float(np.sqrt(se_e**2 + se_f**2 + se_2g**2) / 4.0)

    return SegmentStats(
        n_points=n,
        wefg_mean_ppbv=float(np.mean(wefg_arr)),
        wefg_emp_sem_ppbv=emp_sem,
        wefg_quad_sem_ppbv=quad_sem,
        e_mean_ppbv=float(np.mean(e_arr)),
        f_mean_ppbv=float(np.mean(f_arr)),
        twog_mean_ppbv=float(np.mean(twog_arr)),
        fop_mean_mbar=float(np.mean(fops)),
        fot_mean_c=float(np.mean(fots)),
        lpt_mean_c=float(np.mean(lpt_arr)),
        lpt_slope_c_per_hr=lpt_slope,
        hcell_p_processed_mbar=float(np.mean(hcell_ps)),
        hcell_t_mean_c=float(np.mean(hcell_ts)),
    )


def load_zenodo_l2_enriched(xlsx_path: Path | str, nominal_ef: float = NOMINAL_EF) -> pd.DataFrame:
    """Load all 22 enriched sols from Zenodo 21431241 L2 workbook."""
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)

    # Extract exact fractional sols from MeanP&T sheet (rows 2..23)
    ws_mean = wb["MeanP&T"]
    exact_sols: dict[int, float] = {}
    for r in range(2, 26):
        val = ws_mean.cell(r, 1).value
        if isinstance(val, (int, float)):
            sol_f = float(val)
            exact_sols[int(round(sol_f))] = sol_f

    # Match Full and Empty sheets (note: Sol1451Empty lacks underscore)
    full_sheets: dict[int, str] = {}
    empty_sheets: dict[int, str] = {}
    for name in wb.sheetnames:
        m_full = re.fullmatch(r"Sol(\d+)_?Full", name)
        m_empty = re.fullmatch(r"Sol(\d+)_?Empty", name)
        if m_full:
            full_sheets[int(m_full.group(1))] = name
        elif m_empty:
            empty_sheets[int(m_empty.group(1))] = name

    sol_keys = sorted(set(full_sheets) & set(empty_sheets))
    rows = []
    for k in sol_keys:
        full_st = _parse_segment_sheet(wb[full_sheets[k]])
        empty_st = _parse_segment_sheet(wb[empty_sheets[k]])
        sol_exact = exact_sols.get(k, float(k))

        delta_cell_ppbv = full_st.wefg_mean_ppbv - empty_st.wefg_mean_ppbv
        delta_cell_emp_sem = float(np.hypot(full_st.wefg_emp_sem_ppbv, empty_st.wefg_emp_sem_ppbv))
        delta_cell_quad_sem = float(np.hypot(full_st.wefg_quad_sem_ppbv, empty_st.wefg_quad_sem_ppbv))

        rows.append(
            {
                "sol_label": k,
                "sol": sol_exact,
                "ls_deg": sol_to_ls(sol_exact),
                "ltst_hr": sol_to_ltst_hours(sol_exact),
                "is_day": bool(is_daytime_sol(sol_exact)),
                "n_full": full_st.n_points,
                "n_empty": empty_st.n_points,
                "full_wefg_ppbv": full_st.wefg_mean_ppbv,
                "empty_wefg_ppbv": empty_st.wefg_mean_ppbv,
                "delta_cell_ppbv": delta_cell_ppbv,
                "delta_cell_emp_sem_ppbv": delta_cell_emp_sem,
                "delta_cell_quad_sem_ppbv": delta_cell_quad_sem,
                "ch4_atm_ppbv": delta_cell_ppbv / nominal_ef,
                "ch4_atm_emp_sem_ppbv": delta_cell_emp_sem / nominal_ef,
                "ch4_atm_quad_sem_ppbv": delta_cell_quad_sem / nominal_ef,
                "delta_e_ppbv": full_st.e_mean_ppbv - empty_st.e_mean_ppbv,
                "delta_f_ppbv": full_st.f_mean_ppbv - empty_st.f_mean_ppbv,
                "delta_2g_ppbv": full_st.twog_mean_ppbv - empty_st.twog_mean_ppbv,
                "fop_full_mbar": full_st.fop_mean_mbar,
                "fop_empty_mbar": empty_st.fop_mean_mbar,
                "delta_fop_mbar": full_st.fop_mean_mbar - empty_st.fop_mean_mbar,
                "fop_mean_mbar": 0.5 * (full_st.fop_mean_mbar + empty_st.fop_mean_mbar),
                "delta_fot_c": full_st.fot_mean_c - empty_st.fot_mean_c,
                "lpt_slope_full_c_hr": full_st.lpt_slope_c_per_hr,
                "lpt_slope_empty_c_hr": empty_st.lpt_slope_c_per_hr,
                "delta_lpt_slope_c_hr": full_st.lpt_slope_c_per_hr - empty_st.lpt_slope_c_per_hr,
                "hcell_p_mbar": full_st.hcell_p_processed_mbar,
            }
        )

    df = pd.DataFrame(rows).sort_values("sol").reset_index(drop=True)
    # Add lag-1 memory covariate: prior run's cell signal decayed over inter-run sol gap
    prev_delta = np.zeros(len(df), dtype=float)
    dt_sols = np.full(len(df), np.inf, dtype=float)
    if len(df) > 1:
        prev_delta[1:] = df["delta_cell_ppbv"].to_numpy()[:-1]
        dt_sols[1:] = np.diff(df["sol"].to_numpy())
    df["prev_delta_cell_ppbv"] = prev_delta
    df["dt_prev_sols"] = dt_sols
    return df


def load_published_tables(json_path: Path | str) -> dict[str, Any]:
    """Load verbatim published literature tables (Webster 2015/2018/2021, TGO)."""
    with open(json_path, "r", encoding="utf-8") as f:
        return json.load(f)
