# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R02 Phase 3 — Multidimensional parameter continuation.

Investigates whether varying lam alone explains the negative saddle-node result
from H16-R01. Explores 2-parameter variations in (eps, delta) around the Yu–Zeng
(2020) point, guided by the symbolic normal form analysis (Phase 2):

- The discriminant of the truncated radial normal form is negative at YZ
  (no saddle-node for any real lam at fixed C4,C6,C8).
- d(disc)/d eps = d(disc)/d delta = 0 at YZ (stationary in eps/delta).
- Saddle-node requires coupled multi-parameter variation.

Method: continuation. Start at YZ point (-2e-8, -1e-3, -0.1). Move in small
steps through (lam, eps, delta) space. At each point, track LC1 and LC2 using
the previous cycle position as the continuation guess. Record y*, rho,
cond_factor, root_uncert for each cycle.

A saddle-node candidate requires: rho1 ≈ 1 AND rho2 ≈ 1 at the SAME
(lam, eps, delta), with y1 ≈ y2 (cycles coalesce).

Outputs: results/continuation_2d.json
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "H16-R01", "src"))

import mpmath as mp

import return_map_qualified as Q

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
RESULTS = os.path.join(ROOT, "research", "H16-R02", "results")
os.makedirs(RESULTS, exist_ok=True)

DPS = 30
H = mp.mpf('0.001')
T_MAX = 20.0

# Base (Yu–Zeng) parameters
LAM0 = mp.mpf('-0.00000002')
EPS0 = mp.mpf('-0.001')
DEL0 = mp.mpf('-0.1')

# Initial cycle positions (from M06.02 / H16-R01)
INITIAL = {
    "LC1": mp.mpf('0.00345363451934'),
    "LC2": mp.mpf('0.005877200559'),
}


def to_jsonable(obj):
    if isinstance(obj, mp.mpf):
        return mp.nstr(obj, 30)
    if isinstance(obj, dict):
        return {k: to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, float):
        return obj
    return obj


def track_cycle_at(y_guess, lam, eps, del_, dps=DPS, h=H, t_max=T_MAX):
    """Single first-return evaluation at given parameters. Returns (y_ret, rho, info) or None."""
    y_ret, T, info = Q.first_return(y_guess, lam=lam, eps=eps, del_=del_,
                                    dps=dps, h=h, t_max=t_max,
                                    refine_crossing=True, fd_step=None)
    if y_ret is None or info.get("integration_failed"):
        return None
    # Use divergence/Liouville multiplier as primary (more robust to
    # integration error; validated against published value in Phase 1).
    rho = mp.mpf(info["div_mult"])
    return {
        "y_ret": y_ret,
        "period": mp.mpf(info["period"]),
        "rho": rho,
        "rho_var": mp.mpf(info["m11_var"]),  # variational cross-check
        "rho_minus_1": rho - 1,
        "cond_factor": mp.mpf(info["cond_factor"]),
        "root_uncert": mp.mpf(info["root_uncert"]),
        "residual": mp.mpf(info["residual"]),
        "transverse": bool(info["transverse"]),
    }


def main():
    results = {
        "parameter": {
            "dps": DPS, "h": mp.nstr(H, 8),
            "lam0": mp.nstr(LAM0, 12), "eps0": mp.nstr(EPS0, 12), "del0": mp.nstr(DEL0, 12),
        },
        "grid": [],
    }

    # 2D grid: eps and delta variations around YZ point
    # lam fixed at -2e-8 (lam alone can't produce saddle-node per Phase 2)
    eps_steps = [mp.mpf(s) for s in
                 ['0', '-1e-3', '-2e-3']]
    delta_steps = [mp.mpf(s) for s in
                   ['0', '-0.05', '-0.1', '-0.2']]

    import sympy as sp  # for mpf construction

    eps_values = [EPS0 + de for de in eps_steps]
    delta_values = [DEL0 + dd for dd in delta_steps]

    print(f"Grid: {len(eps_values)} eps values x {len(delta_values)} delta values = "
          f"{len(eps_values) * len(delta_values)} points", flush=True)
    print(f"lam fixed at {mp.nstr(LAM0, 12)}", flush=True)

    grid_results = []
    for eps in eps_values:
        for delta in delta_values:
            point = {
                "lam": mp.nstr(LAM0, 12),
                "eps": mp.nstr(eps, 12),
                "delta": mp.nstr(delta, 12),
                "cycles": {},
            }
            print(f"\n=== (eps, delta) = ({mp.nstr(eps, 8)}, {mp.nstr(delta, 6)}) ===",
                  flush=True)

            for label in ["LC1", "LC2"]:
                y_guess = INITIAL[label]  # fixed guess for every point
                t0 = time.time()
                rec = track_cycle_at(y_guess, LAM0, eps, delta, dps=DPS, h=H, t_max=T_MAX)
                elapsed = time.time() - t0

                if rec is None:
                    print(f"  {label}: NOT FOUND ({elapsed:.1f}s)", flush=True)
                    point["cycles"][label] = {"found": False, "elapsed_s": round(elapsed, 2)}
                else:
                    point["cycles"][label] = {
                        "found": True,
                        "y_ret": mp.nstr(rec["y_ret"], 25),
                        "rho": mp.nstr(rec["rho"], 25),
                        "rho_minus_1": mp.nstr(rec["rho_minus_1"], 12),
                        "cond_factor": mp.nstr(rec["cond_factor"], 10),
                        "root_uncert": mp.nstr(rec["root_uncert"], 10),
                        "residual": mp.nstr(rec["residual"], 25),
                        "transverse": bool(rec["transverse"]),
                        "elapsed_s": round(elapsed, 2),
                    }
                    print(f"  {label}: y*={mp.nstr(rec['y_ret'], 10)} "
                          f"rho={mp.nstr(rec['rho'], 10)} "
                          f"rho-1={mp.nstr(rec['rho_minus_1'], 8)} "
                          f"({elapsed:.1f}s)", flush=True)

            grid_results.append(point)
            results["grid"] = grid_results

            # Incremental save
            out = os.path.join(RESULTS, "continuation_2d.json")
            with open(out, "w") as f:
                json.dump(to_jsonable(results), f, indent=2)

    # --- Saddle-node assessment ---
    print("\n=== Saddle-node assessment ===", flush=True)
    for point in grid_results:
        eps = mp.mpf(point["eps"])
        delta = mp.mpf(point["delta"])
        c1 = point["cycles"].get("LC1", {})
        c2 = point["cycles"].get("LC2", {})
        if c1.get("found") and c2.get("found"):
            rho1 = mp.mpf(c1["rho"])
            rho2 = mp.mpf(c2["rho"])
            y1 = mp.mpf(c1["y_ret"])
            y2 = mp.mpf(c2["y_ret"])
            dr1 = abs(rho1 - 1)
            dr2 = abs(rho2 - 1)
            dy = abs(y2 - y1)
            print(f"(eps={mp.nstr(eps, 6)}, delta={mp.nstr(delta, 6)}): "
                  f"rho1={mp.nstr(rho1, 8)} (dr1={mp.nstr(dr1, 6)}) | "
                  f"rho2={mp.nstr(rho2, 8)} (dr2={mp.nstr(dr2, 6)}) | "
                  f"dy={mp.nstr(dy, 6)}", flush=True)

            # Flag potential saddle-node candidates
            if dr1 < mp.mpf('1e-4') and dr2 < mp.mpf('1e-4') and dy < mp.mpf('1e-3'):
                print(f"  >>> SADDLE-NODE CANDIDATE at (eps, delta) = "
                      f"({mp.nstr(eps, 8)}, {mp.nstr(delta, 6)}) <<<", flush=True)

    out = os.path.join(RESULTS, "continuation_2d.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {out}", flush=True)


if __name__ == "__main__":
    main()
