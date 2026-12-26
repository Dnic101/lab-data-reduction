#!/usr/bin/env python3
"""
Experimental Lab Temperature  -  data reduction (Python).

Static calibration of a thermocouple, an RTD (Callendar-Van Dusen),
and a thermistor (Steinhart-Hart), plus an optional first-order time
constant from a plunge record.

THIS SCRIPT DOES NOT INVENT DATA. ITS-90 thermocouple polynomials are
type-specific and are not hard-coded; supply a two-column EMF table
(mV, degC) from NIST Monograph 175, or a single Seebeck coefficient
for a narrow-range linear estimate. IEC 60751 CVD coefficients for a
standard platinum RTD are built in.

Example:
  python3 reduce_temperature.py
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

# IEC 60751:2008 standard platinum coefficients (t in degC)
CVD_A = 3.9083e-3
CVD_B = -5.775e-7
CVD_C = -4.183e-12

# ---------- USER INPUTS ------------------------------------------------
# Static points: list of dicts. Leave unused sensors as None.
# T_ref_C is the reference (bath / ice-point) temperature.
STATIC_POINTS = [
    # {"name": "ice point", "T_ref_C": 0.0, "tc_mV": None, "rtd_ohm": None, "therm_ohm": None},
]

TC_TYPE = None                     # e.g. "K"; documentation only
TC_EMF_TABLE_CSV = "its90_table.csv"  # columns: emf_mV, T_C  (NIST table). Optional.
TC_ALPHA_MV_PER_C = None           # linear fallback, mV/degC, if no table is supplied
TC_TREF_C = 0.0                    # reference-junction temperature used in the linear fallback

RTD_R0_OHM = 100.0                 # 100 for Pt100, 1000 for Pt1000
RTD_USE_NEGATIVE_C_TERM = True

# Steinhart-Hart: 1/T = A + B ln R + C (ln R)^3, T in kelvin, R in ohm
SH_A = None
SH_B = None
SH_C = None
# Or fit A, B, C from three or more calibration points: list of (R_ohm, T_C)
SH_CAL_POINTS = []                 # e.g. [(10000, 0.0), (3000, 25.0), (1000, 50.0)]

# Optional plunge / step file: columns time_s, y_sensor  (already in degC)
TRANSIENT_FILE = "transient.csv"   # skipped if missing
TRANSIENT_SENSOR_COL = 1           # 1-based column after time
# -----------------------------------------------------------------------------


def cvd_temperature(R, R0=RTD_R0_OHM):
    """Invert Callendar-Van Dusen. Returns t in degC."""
    r = R / R0
    # First try the t >= 0 quadratic inversion.
    disc = CVD_A**2 - 4.0 * CVD_B * (1.0 - r)
    if disc < 0:
        raise ValueError(f"CVD discriminant negative for R={R}")
    t_pos = (-CVD_A + math.sqrt(disc)) / (2.0 * CVD_B)
    if t_pos >= -0.05 or not RTD_USE_NEGATIVE_C_TERM:
        return t_pos
    # t < 0: solve R0[1 + A t + B t^2 + C(t-100)t^3] - R = 0
    def f(t):
        return R0 * (1 + CVD_A*t + CVD_B*t**2 + CVD_C*(t-100.0)*t**3) - R
    lo, hi = -200.0, 0.5
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return t_pos
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) * f(lo) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def fit_steinhart_hart(points):
    """points: iterable of (R_ohm, T_C). Returns A, B, C."""
    R = np.array([p[0] for p in points], dtype=float)
    T = np.array([p[1] for p in points], dtype=float) + 273.15
    X = np.column_stack([np.ones_like(R), np.log(R), np.log(R)**3])
    coeff, *_ = np.linalg.lstsq(X, 1.0 / T, rcond=None)
    return [float(c) for c in coeff]


def steinhart_hart_T_C(R, A, B, C):
    invT = A + B * math.log(R) + C * math.log(R)**3
    if invT <= 0:
        raise ValueError(f"Steinhart-Hart 1/T is not positive for R={R}")
    return 1.0 / invT - 273.15


def tc_from_emf(mV, table, alpha, Tref):
    if table is not None:
        emf, T = table[:, 0], table[:, 1]
        return float(np.interp(mV, emf, T))
    if alpha is None:
        raise ValueError("Supply an ITS-90 EMF table or TC_ALPHA_MV_PER_C")
    return Tref + mV / alpha


def load_table(path: Path):
    if not path.is_file():
        return None
    raw = np.loadtxt(path, delimiter=",", comments="#")
    if raw.ndim != 2 or raw.shape[1] < 2:
        raise ValueError(f"{path} must have columns emf_mV, T_C")
    return raw[:, :2]


def time_constant(t, y):
    """63.2% crossing and log-fit tau. y should be settled at both ends."""
    y0 = float(np.mean(y[: max(3, len(y)//20)]))
    yinf = float(np.mean(y[-max(3, len(y)//20):]))
    step = yinf - y0
    if abs(step) < 1e-12:
        raise ValueError("transient record has no measurable step")
    target = y0 + 0.632 * step
    # first crossing of the 63.2% level
    if step > 0:
        idx = np.where(y >= target)[0]
    else:
        idx = np.where(y <= target)[0]
    tau_632 = float(t[idx[0]] - t[0]) if len(idx) else float("nan")
    frac = (y - yinf) / (y0 - yinf)
    mask = (frac > 0.05) & (frac < 0.95) & np.isfinite(frac)
    tau_fit = float("nan")
    if np.count_nonzero(mask) >= 5:
        slope, _ = np.polyfit(t[mask], np.log(frac[mask]), 1)
        if slope < 0:
            tau_fit = float(-1.0 / slope)
    return {"y0": y0, "y_inf": yinf, "tau_632_s": tau_632, "tau_logfit_s": tau_fit}


def main(argv=None):
    argparse.ArgumentParser(description="Experimental Lab temperature reduction").parse_args(argv)
    if not STATIC_POINTS and not Path(TRANSIENT_FILE).is_file() and not SH_CAL_POINTS:
        sys.stderr.write(
            "No static points, Steinhart-Hart calibration points, or transient file.\n"
            "Edit the USER INPUTS in reduce_temperature.py after the laboratory data exist.\n"
        )
        return 2
    table = load_table(Path(TC_EMF_TABLE_CSV)) if TC_EMF_TABLE_CSV else None
    sh = (SH_A, SH_B, SH_C)
    if SH_CAL_POINTS:
        sh = fit_steinhart_hart(SH_CAL_POINTS)
    results = {"static": [], "steinhart_hart_ABC": sh if all(v is not None for v in (sh if isinstance(sh, tuple) else sh)) else None}

    for pt in STATIC_POINTS:
        row = {"name": pt.get("name"), "T_ref_C": pt.get("T_ref_C")}
        if pt.get("tc_mV") is not None:
            row["T_tc_C"] = tc_from_emf(pt["tc_mV"], table, TC_ALPHA_MV_PER_C, TC_TREF_C)
            row["error_tc_C"] = row["T_tc_C"] - pt["T_ref_C"]
        if pt.get("rtd_ohm") is not None:
            row["T_rtd_C"] = cvd_temperature(pt["rtd_ohm"], RTD_R0_OHM)
            row["error_rtd_C"] = row["T_rtd_C"] - pt["T_ref_C"]
        if pt.get("therm_ohm") is not None:
            if results["steinhart_hart_ABC"] is None or any(v is None for v in results["steinhart_hart_ABC"]):
                raise ValueError("Thermistor reading given but A, B, C are not set or fitted")
            A, B, C = results["steinhart_hart_ABC"]
            row["T_therm_C"] = steinhart_hart_T_C(pt["therm_ohm"], A, B, C)
            row["error_therm_C"] = row["T_therm_C"] - pt["T_ref_C"]
        results["static"].append(row)

    if Path(TRANSIENT_FILE).is_file():
        raw = np.loadtxt(TRANSIENT_FILE, delimiter=",", comments="#")
        t = raw[:, 0]
        y = raw[:, TRANSIENT_SENSOR_COL]
        results["transient"] = time_constant(t, y)
    Path("temperature_results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
