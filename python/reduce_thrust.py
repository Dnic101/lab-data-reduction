#!/usr/bin/env python3
"""
Experimental Lab Rocket Thrust  -  data reduction (Python).

Reads a two-column time-force file, tares it, integrates total impulse
with the trapezoidal rule, and computes specific impulse.

THIS SCRIPT DOES NOT INVENT DATA. Fill the USER INPUTS block and point
it at a laboratory file. Until that file exists, running the script
will exit with a clear error.

Example:
  python3 reduce_thrust.py
  python3 reduce_thrust.py --data thrust_time.csv
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

G0 = 9.80665  # standard gravity, m/s^2 (Sutton & Biblarz)

# ---------- USER INPUTS (edit these once the laboratory data exist) ----------
DATA_FILE = "thrust_time.csv"          # columns: time_s, raw_output
CALIBRATION_N_PER_UNIT = None          # N per raw unit; None => raw already in N
TARE_WINDOW_S = (0.0, None)            # (t_start, t_end) of pre-fire zero; t_end=None uses all samples before THRESHOLD rise
PEAK_FRACTION = 0.05                   # burn interval: first/last crossing of this fraction of peak
M_INITIAL_KG = None                    # pre-fire motor mass, kg
M_FINAL_KG = None                      # post-fire motor mass, kg
U_F_N = None                           # standard uncertainty of force, N
U_TB_S = None                          # standard uncertainty of burn time, s
U_MASS_KG = None                       # standard uncertainty of each weighing, kg
SPEC_IT_NS = None                      # specification total impulse, N*s (optional)
SPEC_FPEAK_N = None
SPEC_TB_S = None
SPEC_ISP_S = None
# -----------------------------------------------------------------------------


def load_record(path: Path) -> tuple[np.ndarray, np.ndarray]:
    raw = np.loadtxt(path, delimiter=",", comments="#")
    if raw.ndim != 2 or raw.shape[1] < 2:
        raise ValueError(f"{path} must have at least two columns: time_s, raw_output")
    t = np.asarray(raw[:, 0], dtype=float)
    y = np.asarray(raw[:, 1], dtype=float)
    if np.any(np.diff(t) <= 0):
        raise ValueError("time column must be strictly increasing")
    return t, y


def reduce(
    t: np.ndarray,
    y_raw: np.ndarray,
    cal: float | None,
    tare_window,
    peak_fraction: float,
    m_i,
    m_f,
    u_F,
    u_tb,
    u_m,
):
    F = y_raw if cal is None else y_raw * cal
    t0, t1 = tare_window
    if t1 is None:
        # Use a short opening window if the user has not set t_end; require t0 at the start.
        mask = t >= t0
        # tentative tare from the first 5% of the record; refined after peak is known
        n0 = max(5, int(0.05 * len(t)))
        tare = float(np.mean(F[:n0]))
    else:
        mask = (t >= t0) & (t <= t1)
        if not np.any(mask):
            raise ValueError("tare window contains no samples")
        tare = float(np.mean(F[mask]))
    Ft = F - tare
    k_peak = int(np.argmax(Ft))
    F_peak = float(Ft[k_peak])
    if F_peak <= 0:
        raise ValueError("tared peak is not positive; check calibration sign and tare window")

    thresh = peak_fraction * F_peak
    above = np.where(Ft >= thresh)[0]
    if len(above) < 2:
        raise ValueError("burn interval could not be located; check the threshold or the record")
    i0, i1 = int(above[0]), int(above[-1])
    t_burn = t[i0 : i1 + 1]
    F_burn = Ft[i0 : i1 + 1]
    t_b = float(t_burn[-1] - t_burn[0])
    I_t = float(np.trapz(F_burn, t_burn))
    F_avg = I_t / t_b if t_b > 0 else float("nan")

    out = {
        "tare_N": tare,
        "F_peak_N": F_peak,
        "t_ignition_s": float(t[i0]),
        "t_burnout_s": float(t[i1]),
        "t_b_s": t_b,
        "I_t_N_s": I_t,
        "F_avg_N": F_avg,
        "peak_fraction": peak_fraction,
        "m_p_kg": None,
        "I_sp_s": None,
        "c_m_s": None,
        "u_I_t_N_s": None,
        "u_I_sp_s": None,
    }
    if m_i is not None and m_f is not None:
        m_p = m_i - m_f
        out["m_p_kg"] = m_p
        if m_p <= 0:
            raise ValueError("propellant mass m_i - m_f is not positive")
        I_sp = I_t / (m_p * G0)
        out["I_sp_s"] = I_sp
        out["c_m_s"] = I_sp * G0
        if u_F is not None and u_tb is not None:
            u_It = float(np.hypot(t_b * u_F, F_avg * u_tb))
            out["u_I_t_N_s"] = u_It
            if u_m is not None:
                u_mp = float(np.sqrt(2.0) * u_m)
                out["u_I_sp_s"] = I_sp * float(np.hypot(u_It / I_t, u_mp / m_p))
    return out, t, Ft


def pct_diff(meas, spec):
    if meas is None or spec is None:
        return None
    return (meas - spec) / spec * 100.0


def main(argv=None):
    p = argparse.ArgumentParser(description="Experimental Lab rocket-thrust reduction")
    p.add_argument("--data", default=DATA_FILE)
    p.add_argument("--out", default="thrust_results.json")
    args = p.parse_args(argv)
    path = Path(args.data)
    if not path.is_file():
        sys.stderr.write(
            f"No data file at {path}. Copy the laboratory time-force record to that\n"
            f"path (columns: time_s, raw_output) and edit the USER INPUTS in this script.\n"
            f"A commented template is in thrust_time.template.csv.\n"
        )
        return 2
    t, y = load_record(path)
    out, t_all, Ft = reduce(
        t, y, CALIBRATION_N_PER_UNIT, TARE_WINDOW_S, PEAK_FRACTION,
        M_INITIAL_KG, M_FINAL_KG, U_F_N, U_TB_S, U_MASS_KG,
    )
    out["percent_difference"] = {
        "I_t": pct_diff(out["I_t_N_s"], SPEC_IT_NS),
        "F_peak": pct_diff(out["F_peak_N"], SPEC_FPEAK_N),
        "t_b": pct_diff(out["t_b_s"], SPEC_TB_S),
        "I_sp": pct_diff(out["I_sp_s"], SPEC_ISP_S),
    }
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    try:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        ax.plot(t_all, Ft, "k", lw=1.2)
        ax.axvspan(out["t_ignition_s"], out["t_burnout_s"], color="0.85", label=r"$I_t$ interval")
        ax.set_xlabel("time, s")
        ax.set_ylabel("tared thrust $F$, N")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig("figures/thrust_time.pdf")
        plt.close()
        print("wrote figures/thrust_time.pdf")
    except Exception as exc:  # plotting is optional
        print(f"plot skipped: {exc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
