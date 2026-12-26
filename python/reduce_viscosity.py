#!/usr/bin/env python3
"""
Experimental Lab Viscosity  -  data reduction (Python).

Falling-ball viscosity with Stokes' law and Faxen's cylindrical-wall
correction, optional Andrade mu(T) fit, and RSS uncertainty.

THIS SCRIPT DOES NOT INVENT DATA. Fill the USER INPUTS and supply a
trial file (or the TRIALS list). Until then, the script exits cleanly.

  python3 reduce_viscosity.py
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

G = 9.80665  # m/s^2, standard gravity (used for the force balance)

# ---------- USER INPUTS ------------------------------------------------
# Geometry and properties (SI). Leave as None until measured.
D_M = None            # tube inside diameter, m
L_M = None            # gauge length, m
D_BALL_M = None       # sphere diameter, m
RHO_S = None          # sphere density, kg/m^3
RHO_F = None          # fluid density, kg/m^3
T_C = None            # fluid temperature, degC (single-temperature test)

# Trials: fall times in seconds, or a CSV with a header time_s or a single column.
TRIALS_S = []         # e.g. [12.3, 12.1, 12.4]
TRIALS_FILE = "fall_times.csv"

# Optional multi-temperature file: columns T_C, t_s, and optionally rho_f
# (if rho_f is omitted, RHO_F is used at every temperature).
TEMPERATURE_FILE = "mu_vs_T.csv"

# Elemental standard uncertainties (same units as the inputs)
U_D = None            # m
U_D_TUBE = None       # m
U_L = None            # m
U_T = None            # s  (include reaction time if a hand stopwatch was used)
U_RHO_S = None        # kg/m^3
U_RHO_F = None        # kg/m^3
# -----------------------------------------------------------------------------


def faxen_factor(d_over_D: float) -> float:
    """mu / mu_Stokes = 1 - 2.104(d/D) + 2.09(d/D)^3   (Faxen, 1923)."""
    x = d_over_D
    return 1.0 - 2.104 * x + 2.09 * x**3


def mu_stokes(d, V_t, rho_s, rho_f, g=G):
    return (rho_s - rho_f) * g * d**2 / (18.0 * V_t)


def reduce_times(times, d, D, L, rho_s, rho_f):
    times = np.asarray(times, dtype=float)
    Vt = L / times
    mu_st = mu_stokes(d, Vt, rho_s, rho_f)
    k = faxen_factor(d / D)
    mu = mu_st * k
    Re = rho_f * Vt * d / mu
    return {
        "t_s": times.tolist(),
        "V_t_m_s": Vt.tolist(),
        "mu_stokes_Pa_s": mu_st.tolist(),
        "faxen_factor": k,
        "mu_Pa_s": mu.tolist(),
        "Re": Re.tolist(),
        "mu_mean_Pa_s": float(np.mean(mu)),
        "mu_std_Pa_s": float(np.std(mu, ddof=1)) if len(mu) > 1 else 0.0,
        "Re_mean": float(np.mean(Re)),
    }


def rss_u_mu(d, D, L, t, rho_s, rho_f, u_d, u_D, u_L, u_t, u_rs, u_rf):
    """RSS of mu = k(d/D) * (rho_s-rho_f)*g*d^2 / (18 L/t)."""
    if any(v is None for v in (u_d, u_L, u_t, u_rs, u_rf)):
        return None
    V = L / t
    mu_st = mu_stokes(d, V, rho_s, rho_f)
    k = faxen_factor(d / D)
    mu = mu_st * k
    # unbounded part, Eq. (fractional)
    drho = rho_s - rho_f
    u_drho = math.hypot(u_rs, u_rf)
    frac = math.sqrt((u_drho / drho) ** 2 + (2 * u_d / d) ** 2 + (u_L / L) ** 2 + (u_t / t) ** 2)
    u_st = abs(mu_st) * frac
    # numerical derivative of the Faxen factor
    if u_D is None or D is None:
        return float(math.hypot(k * u_st, 0.0))
    eps = 1e-8 * D
    dk_dd = (faxen_factor((d + eps) / D) - faxen_factor((d - eps) / D)) / (2 * eps)
    dk_dD = (faxen_factor(d / (D + eps)) - faxen_factor(d / (D - eps))) / (2 * eps)
    u_k = math.hypot(dk_dd * u_d, dk_dD * u_D)
    # mu = k * mu_st; uncertainties combined
    return float(math.sqrt((k * u_st) ** 2 + (mu_st * u_k) ** 2))


def load_times(path: Path):
    raw = np.loadtxt(path, delimiter=",", comments="#")
    if raw.ndim == 1:
        return raw.astype(float)
    # use the last column if several are present (e.g. trial, time_s)
    return raw[:, -1].astype(float)


def andrade_fit(T_C, mu):
    T = np.asarray(T_C, dtype=float) + 273.15
    mu = np.asarray(mu, dtype=float)
    # ln mu = ln A + B/T
    slope, intercept = np.polyfit(1.0 / T, np.log(mu), 1)
    B = float(slope)
    A = float(math.exp(intercept))
    return {"A_Pa_s": A, "B_K": B}


def main(argv=None):
    argparse.ArgumentParser(description="Experimental Lab viscosity reduction").parse_args(argv)
    times = list(TRIALS_S)
    if not times and Path(TRIALS_FILE).is_file():
        times = load_times(Path(TRIALS_FILE)).tolist()
    needed = [D_M, L_M, D_BALL_M, RHO_S, RHO_F]
    if any(v is None for v in needed) or not times:
        if not Path(TEMPERATURE_FILE).is_file():
            sys.stderr.write(
                "Geometry, densities, and fall times are not all set.\n"
                "Edit the USER INPUTS in reduce_viscosity.py, or provide fall_times.csv.\n"
            )
            return 2
    results = {}
    if times and all(v is not None for v in needed):
        block = reduce_times(times, D_BALL_M, D_M, L_M, RHO_S, RHO_F)
        t_mean = float(np.mean(times))
        block["u_mu_Pa_s"] = rss_u_mu(
            D_BALL_M, D_M, L_M, t_mean, RHO_S, RHO_F,
            U_D, U_D_TUBE, U_L, U_T, U_RHO_S, U_RHO_F,
        )
        block["T_C"] = T_C
        block["d_over_D"] = D_BALL_M / D_M
        results["single_temperature"] = block

    if Path(TEMPERATURE_FILE).is_file():
        raw = np.loadtxt(TEMPERATURE_FILE, delimiter=",", comments="#")
        if raw.ndim != 2 or raw.shape[1] < 2:
            raise ValueError("mu_vs_T.csv needs columns T_C, t_s [, rho_f]")
        rows = []
        for rec in raw:
            T = rec[0]; t = rec[1]
            rho_f = rec[2] if rec.shape[0] > 2 else RHO_F
            if any(v is None for v in (D_M, L_M, D_BALL_M, RHO_S, rho_f)):
                raise ValueError("geometry/densities must be set for a temperature sweep")
            one = reduce_times([t], D_BALL_M, D_M, L_M, RHO_S, rho_f)
            rows.append({"T_C": float(T), "mu_Pa_s": one["mu_mean_Pa_s"], "Re": one["Re_mean"]})
        results["temperature_sweep"] = rows
        if len(rows) >= 2:
            results["andrade"] = andrade_fit([r["T_C"] for r in rows], [r["mu_Pa_s"] for r in rows])
    Path("viscosity_results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
