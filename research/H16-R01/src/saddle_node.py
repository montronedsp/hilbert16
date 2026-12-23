# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R01 Phase 3 — Saddle-node bifurcation investigation (lean continuation).

Varies lambda (eps=-1e-3, delta=-0.1 fixed) and tracks LC1 (unstable, rho>1)
and LC2 (stable, rho<1) to test whether they approach and collide at
rho=1 (a saddle-node of limit cycles: D=0 and dD/dy=0).

Uses a single first-return evaluation per (lambda, cycle) started from the
previous lambda's position (continuation). Records y*, rho=m11_var,
cond_factor, root_uncert. Incremental JSON output.

This is numerical observation only; no bifurcation is claimed unless rho1 and
rho2 both reach 1 at the same (lambda, y).
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp

import return_map_qualified as Q

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(ROOT, "results")
os.makedirs(DATA, exist_ok=True)

EPS = mp.mpf('-0.001')
DEL = mp.mpf('-0.1')
DPS = 30
H = mp.mpf('0.002')
T_MAX = 20.0

LAM_GRID = [mp.mpf(s) for s in
            ['-2.000e-8', '-1.900e-8', '-1.800e-8']]

INITIAL = {
    "LC1": mp.mpf('0.00345363451934'),
    "LC2": mp.mpf('0.005877200559'),
}

OUT = os.path.join(DATA, "saddle_node_lambda_lean.json")


def to_jsonable(obj):
    if isinstance(obj, mp.mpf):
        return mp.nstr(obj, 25)
    if isinstance(obj, dict):
        return {k: to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, float):
        return obj
    return obj


def load_existing():
    if os.path.exists(OUT):
        with open(OUT) as f:
            return json.load(f)
    return {"parameter": {"eps": mp.nstr(EPS, 25), "del": mp.nstr(DEL, 25),
                          "dps": DPS, "h": mp.nstr(H, 8)},
            "grid": [mp.nstr(v, 12) for v in LAM_GRID],
            "cycles": {"LC1": [], "LC2": []}}


def track_cycle(label, lam_values, results):
    y_guess = INITIAL[label]
    trace = results["cycles"][label]
    start_idx = len(trace)
    for i in range(start_idx, len(lam_values)):
        lam = lam_values[i]
        print(f"=== {label} at lambda = {mp.nstr(lam, 12)} "
              f"(guess y={mp.nstr(y_guess, 10)}) ===", flush=True)
        t0 = time.time()
        y_ret, T, info = Q.first_return(y_guess, lam=lam, eps=EPS, del_=DEL,
                                        dps=DPS, h=H, t_max=T_MAX,
                                        refine_crossing=True, fd_step=None)
        elapsed = time.time() - t0
        if y_ret is None or info.get("integration_failed"):
            print(f"  NOT FOUND: {info}", flush=True)
            trace.append({"lambda": mp.nstr(lam, 12), "found": False,
                          "error": str(info), "elapsed_s": round(elapsed, 2)})
            with open(OUT, "w") as f:
                json.dump(to_jsonable(results), f, indent=2)
            break
        residual = mp.mpf(info["residual"])
        rho = mp.mpf(info["m11_var"])
        # y_ret = P(y_guess); if residual small, y_ret ~= y* (fixed point).
        # Use y_ret as the continuation guess for the next lambda.
        rec = {
            "lambda": mp.nstr(lam, 12),
            "found": True,
            "y_star": mp.nstr(y_ret, 25),       # P(y_guess) ~= y* if residual small
            "y_guess": mp.nstr(y_guess, 25),
            "period": mp.nstr(info["period"], 25),
            "rho": mp.nstr(rho, 25),
            "rho_minus_1": mp.nstr(rho - 1, 8),
            "cond_factor": mp.nstr(info["cond_factor"], 10),
            "root_uncert": mp.nstr(info["root_uncert"], 10),
            "residual": mp.nstr(residual, 25),  # displacement D(y_guess)
            "transverse": bool(info["transverse"]),
            "elapsed_s": round(elapsed, 2),
        }
        trace.append(rec)
        print(f"  P(y)={mp.nstr(y_ret,10)} D={mp.nstr(residual,6)} "
              f"rho={mp.nstr(rho,10)} rho-1={mp.nstr(rho-1,6)} "
              f"cond={float(info['cond_factor']):.3e} ({elapsed:.1f}s)",
              flush=True)
        y_guess = y_ret
        with open(OUT, "w") as f:
            json.dump(to_jsonable(results), f, indent=2)
    return results


def main():
    results = load_existing()
    print("Lambda grid:", [mp.nstr(v, 12) for v in LAM_GRID], flush=True)
    results = track_cycle("LC1", LAM_GRID, results)
    results = track_cycle("LC2", LAM_GRID, results)

    print("\n=== Saddle-node assessment ===", flush=True)
    tr1 = [r for r in results["cycles"]["LC1"] if r.get("found")]
    tr2 = [r for r in results["cycles"]["LC2"] if r.get("found")]
    for r1, r2 in zip(tr1, tr2):
        l1 = mp.mpf(r1["lambda"]); l2 = mp.mpf(r2["lambda"])
        y1 = mp.mpf(r1["y_star"]); y2 = mp.mpf(r2["y_star"])
        rho1 = mp.mpf(r1["rho"]); rho2 = mp.mpf(r2["rho"])
        print(f"lambda={mp.nstr(l1,12)}: "
              f"y1={mp.nstr(y1,10)} rho1={mp.nstr(rho1,9)} (dr1={mp.nstr(rho1-1,6)}) | "
              f"y2={mp.nstr(y2,10)} rho2={mp.nstr(rho2,9)} (dr2={mp.nstr(rho2-1,6)}) | "
              f"dy={mp.nstr(abs(y2-y1),6)}", flush=True)

    with open(OUT, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {OUT}", flush=True)


if __name__ == "__main__":
    main()
