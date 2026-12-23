# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R01 Phase 2 — Independent Floquet verification + convergence study.

For each of the four Yu–Zeng cycles (lambda=-2e-8, eps=-1e-3, delta=-0.1):
  - m11_var : Floquet multiplier from the variational equation (dP/dy0).
  - div_mult: Floquet multiplier = exp(int div f dt) (Liouville/Abel).
  - fd_mult : Floquet multiplier from finite-difference of P (LC2 only;
              3 first-return evaluations, expensive).
  - cond_factor = 1/|m11_var - 1| : root conditioning.
  - root_uncert = |P(y*)-y*| * cond_factor : estimated root uncertainty.

Independent check: m11_var should equal div_mult (Liouville's theorem) and
agree with fd_mult to the finite-difference step error.

Convergence study (LC2): h-refinement at dps=30 to separate integration error
from arithmetic error (weakness 2: higher precision without better
integration gives false confidence).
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

LAM = mp.mpf('-0.00000002')
EPS = mp.mpf('-0.001')
DEL = mp.mpf('-0.1')

CYCLES = {
    "LC1": mp.mpf('0.00345363583942'),
    "LC2": mp.mpf('0.005877200559'),
    "LC3": mp.mpf('0.030571249403'),
    "LC4": mp.mpf('0.044427142099'),
}

DPS = 30
H = mp.mpf('0.001')
T_MAX = 20.0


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


def main():
    results = {"parameter": {"lam": mp.nstr(LAM, 30),
                             "eps": mp.nstr(EPS, 30),
                             "del": mp.nstr(DEL, 30),
                             "dps": DPS, "h": mp.nstr(H, 8)},
               "cycles": {}}

    # --- (1) all four cycles: variational + divergence (one call each) ---
    for label, y0 in CYCLES.items():
        print(f"=== {label}: y0 = {mp.nstr(y0, 12)} ===", flush=True)
        t0 = time.time()
        y_ret, T, info = Q.first_return(y0, lam=LAM, eps=EPS, del_=DEL,
                                        dps=DPS, h=H, t_max=T_MAX)
        elapsed = time.time() - t0
        if y_ret is None:
            print(f"  NOT FOUND ({info})", flush=True)
            results["cycles"][label] = {"found": False, "info": info}
            continue
        rec = {
            "found": True,
            "y0": mp.nstr(y0, 30),
            "y_return": mp.nstr(y_ret, 30),
            "period": mp.nstr(info["period"], 30),
            "residual": mp.nstr(info["residual"], 30),
            "m11_var": mp.nstr(info["m11_var"], 30),
            "div_mult": mp.nstr(info["div_mult"], 30),
            "m11_minus_div": mp.nstr(mp.mpf(info["m11_var"])
                                     - mp.mpf(info["div_mult"]), 10),
            "cond_factor": mp.nstr(info["cond_factor"], 12),
            "root_uncert": mp.nstr(info["root_uncert"], 12),
            "transverse": bool(info["transverse"]),
            "elapsed_s": round(elapsed, 2),
        }
        print(f"  m11_var={info['m11_var']}  div_mult={info['div_mult']}  "
              f"diff={float(mp.mpf(info['m11_var'])-mp.mpf(info['div_mult'])):.2e}  "
              f"cond={float(info['cond_factor']):.3e}  "
              f"root_uncert={float(info['root_uncert']):.2e}  "
              f"({elapsed:.1f}s)", flush=True)
        results["cycles"][label] = rec

    # --- (2) LC2 finite-difference multiplier (expensive: 2 extra calls) ---
    print("\n=== LC2 finite-difference check ===", flush=True)
    y0 = CYCLES["LC2"]
    t0 = time.time()
    yp, _, ip = Q.first_return(y0 + mp.mpf('1e-4'), lam=LAM, eps=EPS, del_=DEL,
                               dps=DPS, h=H, t_max=T_MAX, refine_crossing=True,
                               fd_step=None)
    ym, _, im = Q.first_return(y0 - mp.mpf('1e-4'), lam=LAM, eps=EPS, del_=DEL,
                               dps=DPS, h=H, t_max=T_MAX, refine_crossing=True,
                               fd_step=None)
    elapsed = time.time() - t0
    if yp is not None and ym is not None:
        fd_mult = (yp - ym) / (2 * mp.mpf('1e-4'))
        print(f"  fd_mult = {mp.nstr(fd_mult, 12)}  "
              f"diff vs m11 = {float(fd_mult - mp.mpf(ip['m11_var'])):.2e}  "
              f"({elapsed:.1f}s)", flush=True)
        results["cycles"]["LC2"]["fd_mult"] = mp.nstr(fd_mult, 30)
        results["cycles"]["LC2"]["fd_mult_diff_vs_m11"] = \
            mp.nstr(fd_mult - ip["m11_var"], 10)
        results["cycles"]["LC2"]["fd_elapsed_s"] = round(elapsed, 2)
    else:
        print("  FD check failed", flush=True)

    # --- (3) LC2 h-convergence (integration error vs precision) ---
    print("\n=== LC2 h-convergence at dps=30 ===", flush=True)
    conv = []
    for hh in [mp.mpf('0.002'), mp.mpf('0.001'), mp.mpf('0.0005')]:
        t0 = time.time()
        y_ret, T, info = Q.first_return(y0, lam=LAM, eps=EPS, del_=DEL,
                                        dps=DPS, h=hh, t_max=T_MAX)
        elapsed = time.time() - t0
        rec = {"h": mp.nstr(hh, 8), "y_return": mp.nstr(y_ret, 30),
               "period": mp.nstr(info["period"], 30),
               "residual": mp.nstr(info["residual"], 30),
               "m11_var": mp.nstr(info["m11_var"], 30),
               "elapsed_s": round(elapsed, 2)}
        conv.append(rec)
        print(f"  h={mp.nstr(hh,6)}  y*={mp.nstr(y_ret,12)}  "
              f"resid={mp.nstr(info['residual'],6)}  m11={mp.nstr(info['m11_var'],10)}  "
              f"({elapsed:.1f}s)", flush=True)
    results["lc2_h_convergence"] = conv

    out = os.path.join(DATA, "floquet_verification.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {out}", flush=True)


if __name__ == "__main__":
    main()
