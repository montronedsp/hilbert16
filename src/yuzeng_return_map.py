# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
M06.02 — Yu–Zeng 2020 four-cycle reproduction (corrected parameters).

System S (Shi 1980 / Yu–Zeng 2020):
    x' = lam * x - y - 10 x^2 + (5 + delta) x y + y^2
    y' = x + x^2 + (-25 + 8 eps - 9 delta) x y

Section for small cycles:  x = 0,  0 < y < 1
Crossing direction:  dx/dt < 0   (x decreasing through 0)

Uses shared infrastructure from src/return_map_core.py plus system-specific
variational equation for Floquet multipliers.

Exact parameters (Yu–Zeng 2020, eq. 13, verified from primary source PDF):
    lam = -2 / 10^8    (decimal string: "-0.00000002")
    eps = -1 / 1000    (decimal string: "-0.001")
    del = -1 / 10      (decimal string: "-0.1")

Transcription audit (M06.01):
  Old (WRONG) code used: lambda = -1/108
  Error: numerator 1→2, denominator 108→10^8 (PDF text extraction dropped
  the superscript in "10^8", rendering it as "108").
  Corrected per rendered equation (13) on printed page 2050236-4.

Results: four return-map fixed points found, matching independent observations.
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)

# Shared infrastructure
from return_map_core import (
    first_return_generic, displacement_generic, scan_section_generic,
    refine_bracket_generic, tolerance_study_generic,
    cross_validate_solvers_generic, make_ivp_kwargs,
)

# ---------------------------------------------------------------------------
# Exact parameter registry (decimal strings)
# ---------------------------------------------------------------------------

PARAMS_YZ_EQ13 = {
    "lam": "-0.00000002",   # -2 / 10^8
    "eps": "-0.001",        # -1 / 1000
    "del": "-0.1",          # -1 / 10
}

PARAMS_SHI_1980 = {
    "lam": "-1e-250",
    "eps": "-1e-52",
    "del": "-1e-13",
}

PARAMS_GALIAS_TUCKER_2022 = {
    "lam": "-1e-200",       # NOT -1e-250 (per Galias & Tucker 2022)
    "eps": "-1e-52",
    "del": "-1e-13",
}


def params_from_strings(lam_str, eps_str, del_str):
    return {"lam": float(lam_str), "eps": float(eps_str), "del": float(del_str)}


# ---------------------------------------------------------------------------
# Vector field and Jacobian
# ---------------------------------------------------------------------------

def shi_rhs(t, s, lam, eps, del_):
    x, y = s
    return [
        lam * x - y - 10.0 * x * x + (5.0 + del_) * x * y + y * y,
        x + x * x + (-25.0 + 8.0 * eps - 9.0 * del_) * x * y,
    ]


def shi_jacobian(t, s, lam, eps, del_):
    x, y = s
    a00 = lam - 20.0 * x + (5.0 + del_) * y
    a01 = -1.0 + (5.0 + del_) * x + 2.0 * y
    a10 = 1.0 + 2.0 * x + (-25.0 + 8.0 * eps - 9.0 * del_) * y
    a11 = (-25.0 + 8.0 * eps - 9.0 * del_) * x
    return [[a00, a01], [a10, a11]]


# ---------------------------------------------------------------------------
# Section event: x = 0, dx/dt < 0
# ---------------------------------------------------------------------------

def section_x0_event(t, s, lam, eps, del_):
    return s[0]


section_x0_event.terminal = True
section_x0_event.direction = -1  # x: + -> - at crossing


# ---------------------------------------------------------------------------
# Variational equation for Floquet multiplier
# ---------------------------------------------------------------------------

def shi_variational(t, z, lam, eps, del_):
    """Augmented [x, y, m00, m01, m10, m11]; dM/dt = A M, M(0) = I."""
    x, y = z[0], z[1]
    m00, m01, m10, m11 = z[2], z[3], z[4], z[5]
    A = shi_jacobian(t, (x, y), lam, eps, del_)
    a00, a01 = A[0]
    a10, a11 = A[1]
    fx, fy = shi_rhs(t, (x, y), lam, eps, del_)
    return [
        fx, fy,
        a00 * m00 + a01 * m10,
        a00 * m01 + a01 * m11,
        a10 * m00 + a11 * m10,
        a10 * m01 + a11 * m11,
    ]


# ---------------------------------------------------------------------------
# First return with variational equation (Yu-Zeng specific)
# ---------------------------------------------------------------------------

def first_return_x0_yz(y0, lam, eps, del_,
                       rtol=1e-11, atol=1e-13, method="DOP853",
                       t_max=200.0, max_step=None, eps_step=1e-7):
    """
    First return on section x=0, dx/dt<0, with variational equation.

    Returns (y_return, T, dPdy0, info).
    Floquet multiplier formula (section x=0, where y'=0):
        dP/dy0 = m11   (since y'(T)=0 kills the T'(y0) term)
    """
    info = {"y0": y0, "method": method, "rtol": rtol, "atol": atol,
            "integration_failed": False, "no_event": False,
            "t_max_reached": False, "transverse": None}

    s_start = [0.0, y0]

    # Tiny step off section
    _ivp_kwargs = make_ivp_kwargs(rtol, atol, method, max_step,
                                  args=(lam, eps, del_))
    try:
        sol0 = solve_ivp(shi_rhs, (0.0, eps_step), s_start, **_ivp_kwargs)
        if not sol0.success:
            info["integration_failed"] = True
            info["initial_step_message"] = sol0.message
            return None, None, None, info
        s_off = sol0.y[:, -1]
    except Exception as e:
        info["integration_failed"] = True
        info["initial_step_exception"] = str(e)
        return None, None, None, info

    z0 = [s_off[0], s_off[1], 1.0, 0.0, 0.0, 1.0]

    try:
        sol = solve_ivp(shi_variational, (eps_step, t_max), z0,
                        events=section_x0_event, **_ivp_kwargs)
    except Exception as e:
        info["integration_failed"] = True
        info["main_step_exception"] = str(e)
        return None, None, None, info

    if not sol.success:
        info["integration_failed"] = True
        info["main_step_message"] = sol.message
        return None, None, None, info

    if len(sol.t_events[0]) == 0:
        info["no_event"] = True
        if sol.t[-1] >= t_max * 0.99:
            info["t_max_reached"] = True
        return None, None, None, info

    T_event = sol.t_events[0][0]
    s_ret = sol.y_events[0][0]
    y_ret = s_ret[1]

    # Transversality check
    xp = lam * s_ret[0] - s_ret[1] - 10.0 * s_ret[0] ** 2 \
        + (5.0 + del_) * s_ret[0] * s_ret[1] + s_ret[1] ** 2
    info["xp_at_crossing"] = xp
    info["transverse"] = abs(xp) > 1e-10

    # Floquet multiplier: y'(T) = 0 on section x=0, so dP/dy0 = m11
    m11 = sol.y_events[0][0][5]
    dPdy0 = m11

    return y_ret, T_event + eps_step, dPdy0, info


def displacement_yz(y0, lam, eps, del_, **kwargs):
    y_ret, T, dPdy0, info = first_return_x0_yz(
        y0, lam, eps, del_, **kwargs)
    if y_ret is None:
        return None, info
    return y_ret - y0, info


def refine_bracket_yz(y_lo, y_hi, lam, eps, del_, **kwargs):
    def g(y):
        d, info = displacement_yz(y, lam, eps, del_, **kwargs)
        if d is None:
            raise ValueError(f"Return map undefined at y={y}")
        return d

    glo, _ = displacement_yz(y_lo, lam, eps, del_, **kwargs)
    ghi, _ = displacement_yz(y_hi, lam, eps, del_, **kwargs)

    if glo is None or ghi is None:
        return None
    if glo * ghi > 0:
        return None

    from scipy.optimize import brentq
    y_star = brentq(g, y_lo, y_hi, xtol=1e-13, rtol=1e-13)

    y_ret, T, dPdy0, info = first_return_x0_yz(
        y_star, lam, eps, del_, **kwargs)

    info.update({"y_lo": y_lo, "y_hi": y_hi, "method": "brentq"})
    return y_star, T, dPdy0, info


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------

def _to_jsonable(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    return obj


def main():
    lam = float(PARAMS_YZ_EQ13["lam"])
    eps = float(PARAMS_YZ_EQ13["eps"])
    del_ = float(PARAMS_YZ_EQ13["del"])

    print("=" * 70)
    print("Yu–Zeng 2020 four-cycle return map (section x=0, dx/dt<0)")
    print(f"  lambda = {lam}  (={PARAMS_YZ_EQ13['lam']})")
    print(f"  epsilon = {eps}  (={PARAMS_YZ_EQ13['eps']})")
    print(f"  delta = {del_}  (={PARAMS_YZ_EQ13['del']})")
    print("=" * 70)

    brackets = [
        (0.0032, 0.0038, "LC1"),
        (0.0050, 0.0060, "LC2"),
        (0.0300, 0.0320, "LC3"),
        (0.0440, 0.0450, "LC4"),
    ]

    results = {}
    for y_lo, y_hi, label in brackets:
        print(f"\n--- {label}: bracket [{y_lo}, {y_hi}] ---")
        res = refine_bracket_yz(y_lo, y_hi, lam, eps, del_,
                                rtol=1e-12, atol=1e-14, t_max=100.0)
        if res is None:
            print(f"  NO ROOT FOUND in bracket")
            results[label] = None
            continue
        y_star, T, dPdy0, info = res
        print(f"  y* = {y_star:.12f}")
        if T is not None:
            print(f"  T  = {T:.10f}")
        else:
            print(f"  T  = None")
        if dPdy0 is not None:
            print(f"  dP/dy0 = {dPdy0:.10e}  (|multiplier| = {abs(dPdy0):.10e})")
            print(f"  stable = {abs(dPdy0) < 1}")
        else:
            print(f"  dP/dy0 = None")
        results[label] = {
            "y_star": y_star, "period": T, "multiplier": dPdy0,
            "stable": abs(dPdy0) < 1 if dPdy0 is not None else None,
            "info": info,
        }

    out = {
        "parameters": PARAMS_YZ_EQ13,
        "section": "x=0, 0<y<1, dx/dt<0",
        "results": {k: (None if v is None else {
            "y_star": v["y_star"], "period": v["period"],
            "multiplier": v["multiplier"], "stable": v["stable"]
        }) for k, v in results.items()},
    }
    out_path = os.path.join(RESULTS, "yuzeng_four_cycle.json")
    with open(out_path, "w") as f:
        json.dump(_to_jsonable(out), f, indent=2)
    print(f"\nSaved results to {out_path}")

    # Tolerance study on LC1
    print("\n--- Tolerance study (LC1 region) ---")
    from return_map_core import tolerance_study_generic
    # Use our yz-specific displacement for tolerance study
    conv = []
    for rtol, atol in [(1e-8, 1e-10), (1e-10, 1e-12),
                       (1e-11, 1e-13), (1e-12, 1e-14)]:
        y_ret, T, dPdy0, info = first_return_x0_yz(
            0.0034536346, lam, eps, del_,
            rtol=rtol, atol=atol, t_max=100.0)
        conv.append({"rtol": rtol, "atol": atol,
                     "y_return": y_ret, "period": T,
                     "multiplier": dPdy0, "found": y_ret is not None})
        if y_ret is not None:
            print(f"  rtol={rtol:g}: y={y_ret:.12f}  T={T:.10f}  "
                  f"mult={dPdy0:.6e}")
        else:
            print(f"  rtol={rtol:g}: NOT FOUND")

    # Plots
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        y_scan = np.linspace(0.001, 0.05, 200)
        D_vals = []
        for y in y_scan:
            d, _ = displacement_yz(y, lam, eps, del_,
                                   rtol=1e-11, atol=1e-13, t_max=100.0)
            D_vals.append(d if d is not None else np.nan)
        D_vals = np.array(D_vals)

        fig, axes = plt.subplots(2, 2, figsize=(12, 9))

        ax = axes[0, 0]
        ax.plot(y_scan, D_vals, "b-", lw=1.5, label="D(y) = P(y) - y")
        ax.axhline(0, color="k", lw=0.8)
        for label, res in results.items():
            if res is not None:
                ax.plot(res["y_star"], 0, "ro", ms=8,
                        label=label if label == "LC1" else "")
        ax.set_xlabel("y (section x=0)")
        ax.set_ylabel("D(y)")
        ax.set_title("Displacement function on section x=0")
        ax.legend()
        ax.grid(True, alpha=0.3)

        ax = axes[0, 1]
        for label, res in results.items():
            if res is not None:
                y_star = res["y_star"]
                y_local = np.linspace(y_star * 0.999, y_star * 1.001, 100)
                D_local = []
                for y in y_local:
                    d, _ = displacement_yz(y, lam, eps, del_,
                                           rtol=1e-11, atol=1e-13,
                                           t_max=100.0)
                    D_local.append(d if d is not None else np.nan)
                D_local = np.array(D_local)
                ax.semilogy(y_local, np.abs(D_local) + 1e-16, "o-", ms=3,
                           label=f"{label} (y*={y_star:.6f})")
        ax.set_xlabel("y")
        ax.set_ylabel("|D(y)| (log scale)")
        ax.set_title("Displacement near zeros (log scale)")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)

        ax = axes[1, 0]
        y_lc4 = results["LC4"]["y_star"]
        sol = solve_ivp(shi_rhs, (0, results["LC4"]["period"] + 1),
                        [0.0, y_lc4], args=(lam, eps, del_),
                        rtol=1e-11, atol=1e-13, method="DOP853",
                        dense_output=True, max_step=0.01)
        ts = np.linspace(0, sol.t[-1], 5000)
        xy = sol.sol(ts)
        ax.plot(xy[0], xy[1], "b-", lw=1.2, alpha=0.8, label="LC4 trajectory")
        ax.plot([0, 0], [0, 0.06], "r--", lw=1, label="section x=0")
        ax.plot(0, y_lc4, "go", ms=8, label=f"LC4 y*={y_lc4:.6f}")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"Phase portrait: LC4 (T={results['LC4']['period']:.4f})")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)

        ax = axes[1, 1]
        labels, mults, colors = [], [], []
        for label, res in results.items():
            if res is not None:
                labels.append(label)
                mults.append(abs(res["multiplier"]))
                colors.append("g" if res["stable"] else "r")
        ax.bar(labels, mults, color=colors, alpha=0.7)
        ax.axhline(1, color="k", lw=0.8, linestyle="--", label="|mult|=1")
        ax.set_ylabel("|dP/dy0|")
        ax.set_title("Floquet multiplier magnitudes")
        ax.set_yscale("log")
        ax.legend()
        ax.grid(True, alpha=0.3)

        plt.tight_layout()
        plot_path = os.path.join(RESULTS, "yuzeng_four_cycle_plots.png")
        plt.savefig(plot_path, dpi=140)
        print(f"Saved plots to {plot_path}")

    except Exception as e:
        print(f"\nPlot generation skipped: {e}")

    return results


if __name__ == "__main__":
    main()
