# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R01 Phase 2 (LC2 focused) — finite-difference Floquet check + h-convergence.
LC2 is the weakly hyperbolic cycle (multiplier ~ 1), most relevant to the
saddle-node investigation.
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
y0 = mp.mpf('0.005877200559')
DPS = 30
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
                             "dps": DPS,
                             "y0": mp.nstr(y0, 30)},
               "lc2": {}}

    # Base at h=0.001 (variational + divergence free in one call)
    t0 = time.time()
    y_ret, T, info = Q.first_return(y0, lam=LAM, eps=EPS, del_=DEL,
                                    dps=DPS, h=mp.mpf('0.001'), t_max=T_MAX)
    print("LC2 base h=0.001:", flush=True)
    print("  y_ret=", mp.nstr(y_ret, 12), "resid=", mp.nstr(info["residual"], 6),
          "T=", mp.nstr(info["period"], 10), flush=True)
    print("  m11_var=", mp.nstr(info["m11_var"], 12),
          "div_mult=", mp.nstr(info["div_mult"], 12),
          "cond=", mp.nstr(info["cond_factor"], 6),
          "root_uncert=", mp.nstr(info["root_uncert"], 8),
          f"({time.time()-t0:.1f}s)", flush=True)
    results["lc2"]["base_h001"] = {
        "y_return": mp.nstr(y_ret, 30), "period": mp.nstr(info["period"], 30),
        "residual": mp.nstr(info["residual"], 30),
        "m11_var": mp.nstr(info["m11_var"], 30),
        "div_mult": mp.nstr(info["div_mult"], 30),
        "cond_factor": mp.nstr(info["cond_factor"], 12),
        "root_uncert": mp.nstr(info["root_uncert"], 12),
        "transverse": bool(info["transverse"]),
    }

    # Finite-difference multiplier
    print("LC2 finite-difference (fd=1e-4):", flush=True)
    t0 = time.time()
    yp, _, ip = Q.first_return(y0 + mp.mpf('1e-4'), lam=LAM, eps=EPS, del_=DEL,
                               dps=DPS, h=mp.mpf('0.001'), t_max=T_MAX,
                               refine_crossing=True, fd_step=None)
    ym, _, im = Q.first_return(y0 - mp.mpf('1e-4'), lam=LAM, eps=EPS, del_=DEL,
                               dps=DPS, h=mp.mpf('0.001'), t_max=T_MAX,
                               refine_crossing=True, fd_step=None)
    elapsed = time.time() - t0
    if yp is not None and ym is not None:
        fd_mult = (yp - ym) / (2 * mp.mpf('1e-4'))
        print("  P(y+fd)=", mp.nstr(yp, 12), "P(y-fd)=", mp.nstr(ym, 12),
              flush=True)
        print("  fd_mult=", mp.nstr(fd_mult, 12),
              "diff vs m11=", mp.nstr(fd_mult - mp.mpf(info["m11_var"]), 6),
              f"({elapsed:.1f}s)", flush=True)
        results["lc2"]["fd_mult"] = mp.nstr(fd_mult, 30)
        results["lc2"]["fd_diff_vs_m11"] = mp.nstr(fd_mult - mp.mpf(info["m11_var"]), 8)
        results["lc2"]["fd_elapsed_s"] = round(elapsed, 2)
    else:
        print("  FD check failed", flush=True)

    # h-convergence
    print("LC2 h-convergence (dps=30):", flush=True)
    conv = []
    for hh in [mp.mpf('0.002'), mp.mpf('0.001'), mp.mpf('0.0005')]:
        t0 = time.time()
        y_ret2, T2, info2 = Q.first_return(y0, lam=LAM, eps=EPS, del_=DEL,
                                           dps=DPS, h=hh, t_max=T_MAX)
        rec = {"h": mp.nstr(hh, 8), "y_return": mp.nstr(y_ret2, 30),
               "period": mp.nstr(info2["period"], 30),
               "residual": mp.nstr(info2["residual"], 30),
               "m11_var": mp.nstr(info2["m11_var"], 30),
               "div_mult": mp.nstr(info2["div_mult"], 30),
               "elapsed_s": round(time.time() - t0, 2)}
        conv.append(rec)
        print(f"  h={mp.nstr(hh,6)} y*={mp.nstr(y_ret2,12)} resid={mp.nstr(info2['residual'],6)} "
              f"m11={mp.nstr(info2['m11_var'],10)} ({rec['elapsed_s']}s)", flush=True)
    results["lc2"]["h_convergence"] = conv

    out = os.path.join(DATA, "lc2_verification.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {out}", flush=True)


if __name__ == "__main__":
    main()
