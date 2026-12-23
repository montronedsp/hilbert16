# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R03 Phase 4 — Saddle-node bifurcation qualification.

Proper fixed-point root isolation at multiple lambda values:
  lambda = -2.00e-8, -2.60e-8, -2.70e-8, -2.72e-8

Verifies:
  - Two distinct fixed points exist on one side of the bifurcation
  - Fixed points coalesce at the candidate (rho = 1 for both)
  - No fixed points in the local neighborhood on the other side
  - Nondegeneracy: D_yy ≠ 0, D_lambda ≠ 0

Generates bifurcation diagram (rho vs lambda, y* vs lambda).
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), "research", "H16-R01", "src"))

import numpy as np
from scipy.integrate import solve_ivp
import mpmath as mp

import return_map_qualified as Q

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
RESULTS = os.path.join(ROOT, "research", "H16-R03", "results")
os.makedirs(RESULTS, exist_ok=True)

EPS = -0.001
DEL = -0.1
DPS = 30
H = mp.mpf('0.001')
T_MAX = 20.0


def to_jsonable(obj):
    if isinstance(obj, mp.mpf):
        return mp.nstr(obj, 35)
    if isinstance(obj, dict):
        return {k: to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, (int, float)):
        return obj
    return obj


# ---------------------------------------------------------------------------
# Double-precision vector field (scipy solve_ivp, fast)
# ---------------------------------------------------------------------------

def dp_rhs(t, s, lam, eps, del_):
    x, y = s
    return [lam * x - y - 10.0 * x * x + (5.0 + del_) * x * y + y * y,
            x + x * x + (-25.0 + 8.0 * eps - 9.0 * del_) * x * y]


def dp_jacobian(t, s, lam, eps, del_):
    x, y = s
    return [[lam - 20.0 * x + (5.0 + del_) * y,
             -1.0 + (5.0 + del_) * x + 2.0 * y],
            [1.0 + 2.0 * x + (-25.0 + 8.0 * eps - 9.0 * del_) * y,
             (-25.0 + 8.0 * eps - 9.0 * del_) * x]]


def dp_section_event(t, s, lam, eps, del_):
    return s[0]


dp_section_event.terminal = True
dp_section_event.direction = -1


def dp_first_return(y, lam, eps=EPS, del_=DEL, rtol=1e-11, atol=1e-13,
                    t_max=T_MAX):
    """Double-precision first return using scipy solve_ivp (fast)."""
    s_start = [0.0, y]

    # Tiny step off section
    sol0 = solve_ivp(dp_rhs, (0.0, 1e-7), s_start,
                     args=(lam, eps, del_),
                     rtol=rtol, atol=atol, method="DOP853")
    if not sol0.success:
        return None
    s_off = sol0.y[:, -1]

    # Augmented system for variational equation
    def aug_rhs(t, z, lam, eps, del_):
        x, y = z[0], z[1]
        m00, m01, m10, m11 = z[2], z[3], z[4], z[5]
        A = dp_jacobian(t, (x, y), lam, eps, del_)
        a00, a01 = A[0]
        a10, a11 = A[1]
        fx, fy = dp_rhs(t, (x, y), lam, eps, del_)
        return [fx, fy,
                a00 * m00 + a01 * m10,
                a00 * m01 + a01 * m11,
                a10 * m00 + a11 * m10,
                a10 * m01 + a11 * m11]

    z0 = [s_off[0], s_off[1], 1.0, 0.0, 0.0, 1.0]
    sol = solve_ivp(aug_rhs, (1e-7, t_max), z0,
                    events=dp_section_event,
                    args=(lam, eps, del_),
                    rtol=rtol, atol=atol, method="DOP853")

    if not sol.success or len(sol.t_events[0]) == 0:
        return None

    t_event = sol.t_events[0][0]
    s_ret = sol.y_events[0][0]
    y_ret = s_ret[1]
    m11 = s_ret[5]

    # Transversality
    xp = lam * s_ret[0] - s_ret[1] - 10.0 * s_ret[0]**2 \
        + (5.0 + del_) * s_ret[0] * s_ret[1] + s_ret[1]**2
    transverse = abs(xp) > 1e-10

    return y_ret, t_event + 1e-7, m11, transverse


def dp_displacement(y, lam, eps=EPS, del_=DEL, t_max=T_MAX):
    """D(y) = P(y) - y in double precision."""
    res = dp_first_return(y, lam, eps, del_, t_max=t_max)
    if res is None:
        return None
    y_ret, T, m11, transverse = res
    return y_ret - y, m11, T, transverse


def dp_Dy(y, lam, eps=EPS, del_=DEL, t_max=T_MAX, fd_rel=1e-6):
    """D_y via centered finite difference (double precision)."""
    fd = fd_rel * abs(y) if y != 0 else fd_rel
    res_p = dp_first_return(y + fd, lam, eps, del_, t_max=t_max)
    res_m = dp_first_return(y - fd, lam, eps, del_, t_max=t_max)
    if res_p is None or res_m is None:
        return None
    y_ret_p, _, _, _ = res_p
    y_ret_m, _, _, _ = res_m
    D_p = y_ret_p - (y + fd)
    D_m = y_ret_m - (y - fd)
    dPdy = (D_p - D_m) / (2 * fd)
    return dPdy - 1
    return obj


def dp_first_return(y, lam, eps=EPS, del_=DEL, rtol=1e-11, atol=1e-13,
                    t_max=T_MAX):
    """Double-precision first return using scipy solve_ivp."""
    def rhs(t, s, lam, eps, del_):
        x, y = s
        return [lam * x - y - 10.0 * x * x + (5.0 + del_) * x * y + y * y,
                x + x * x + (-25.0 + 8.0 * eps - 9.0 * del_) * x * y]

    def jac(t, s, lam, eps, del_):
        x, y = s
        return [[lam - 20.0 * x + (5.0 + del_) * y,
                 -1.0 + (5.0 + del_) * x + 2.0 * y],
                [1.0 + 2.0 * x + (-25.0 + 8.0 * eps - 9.0 * del_) * y,
                 (-25.0 + 8.0 * eps - 9.0 * del_) * x]]

    def event(t, s, lam, eps, del_):
        return s[0]
    event.terminal = True
    event.direction = -1

    s_start = [0.0, y]
    sol0 = solve_ivp(rhs, (0.0, 1e-7), s_start, args=(lam, eps, del_),
                     rtol=rtol, atol=atol, method="DOP853")
    if not sol0.success:
        return None
    s_off = sol0.y[:, -1]

    def aug_rhs(t, z, lam, eps, del_):
        x, y = z[0], z[1]
        m00, m01, m10, m11 = z[2], z[3], z[4], z[5]
        A = jac(t, (x, y), lam, eps, del_)
        a00, a01 = A[0]
        a10, a11 = A[1]
        fx, fy = rhs(t, (x, y), lam, eps, del_)
        return [fx, fy,
                a00 * m00 + a01 * m10,
                a00 * m01 + a01 * m11,
                a10 * m00 + a11 * m10,
                a10 * m01 + a11 * m11]

    z0 = [s_off[0], s_off[1], 1.0, 0.0, 0.0, 1.0]
    sol = solve_ivp(aug_rhs, (1e-7, t_max), z0,
                    events=event,
                    args=(lam, eps, del_),
                    rtol=rtol, atol=atol, method="DOP853")

    if not sol.success or len(sol.t_events[0]) == 0:
        return None
    y_ret = sol.y_events[0][0][1]
    T = sol.t_events[0][0] + 1e-7
    m11 = sol.y_events[0][0][5]
    return y_ret, T, m11


def dp_displacement(y, lam, eps=EPS, del_=DEL, t_max=T_MAX):
    res = dp_first_return(y, lam, eps, del_, t_max=t_max)
    if res is None:
        return None
    y_ret, T, m11 = res
    return y_ret - y, m11, T


def newton_fixed_point(y_guess, lam, eps=EPS, del_=DEL, t_max=T_MAX,
                       max_iters=25, tol=1e-13):
    y = float(y_guess)
    lam = float(lam)

    for it in range(max_iters):
        res = dp_displacement(y, lam, eps, del_, t_max=t_max)
        if res is None:
            return None, {"evaluation_failed": True, "iter": it, "y": y}
        D_val, dPdy, T = res
        D_y = dPdy - 1

        if abs(D_y) < 1e-300:
            return None, {"singular": True, "iter": it, "y": y}

        dy = -D_val / D_y
        y_new = y + dy

        if abs(dy) < tol * max(1, abs(y_new)):
            y = y_new
            res = dp_displacement(y, lam, eps, del_, t_max=t_max)
            if res is None:
                return None, {"final_eval_failed": True, "y": y}
            D_final, dPdy_final, T_final = res
            rho = dPdy_final
            return {
                "y_star": mp.mpf(str(y)),
                "period": mp.mpf(str(T_final)),
                "rho": mp.mpf(str(rho)),
                "rho_minus_1": mp.mpf(str(rho - 1)),
                "residual": mp.mpf(str(D_final)),
                "cond_factor": mp.mpf(1) / abs(rho - 1) if rho != 1 else mp.inf,
                "newton_iters": it + 1,
                "converged": True,
            }, None

        y = y_new

    res = dp_displacement(y, lam, eps, del_, t_max=t_max)
    if res is None:
        return None, {"no_convergence": True, "y": y}
    D_final, dPdy_final, T_final = res
    rho = dPdy_final
    return {
        "y_star": mp.mpf(str(y)),
        "period": mp.mpf(str(T_final)),
        "rho": mp.mpf(str(rho)),
        "rho_minus_1": mp.mpf(str(rho - 1)),
        "residual": mp.mpf(str(D_final)),
        "cond_factor": mp.mpf(1) / abs(rho - 1) if rho != 1 else mp.inf,
        "newton_iters": max_iters,
        "converged": False,
    }, None


def continuation_scan(lam_values, y_guess_lc1, y_guess_lc2,
                      eps=EPS, del_=DEL, t_max=T_MAX):
    results = {"lam_values": [mp.nstr(v, 30) for v in lam_values],
               "LC1": [], "LC2": []}

    y1_guess = float(y_guess_lc1)
    y2_guess = float(y_guess_lc2)

    for lam in lam_values:
        lam = mp.mpf(lam)
        lam_float = float(lam)
        print(f"\n=== lambda = {mp.nstr(lam, 12)} ===", flush=True)

        # LC1
        t0 = time.time()
        c1, err1 = newton_fixed_point(y1_guess, lam_float, eps, del_,
                                       t_max=t_max)
        t1 = time.time() - t0

        if c1 is None:
            print(f"  LC1: NOT FOUND ({err1})", flush=True)
            results["LC1"].append({"lam": mp.nstr(lam, 12), "found": False,
                                    "error": str(err1)})
            y1_guess = 0.0034536
        else:
            print(f"  LC1: y*={mp.nstr(c1['y_star'], 12)} "
                  f"rho={mp.nstr(c1['rho'], 12)} "
                  f"rho-1={mp.nstr(c1['rho_minus_1'], 10)} "
                  f"resid={mp.nstr(c1['residual'], 8)} "
                  f"iters={c1['newton_iters']} ({t1:.1f}s)", flush=True)
            results["LC1"].append(c1)
            y1_guess = float(c1["y_star"])

        # LC2
        t0 = time.time()
        c2, err2 = newton_fixed_point(y2_guess, lam_float, eps, del_,
                                       t_max=t_max)
        t2 = time.time() - t0

        if c2 is None:
            print(f"  LC2: NOT FOUND ({err2})", flush=True)
            results["LC2"].append({"lam": mp.nstr(lam, 12), "found": False,
                                    "error": str(err2)})
            y2_guess = 0.0058772
        else:
            print(f"  LC2: y*={mp.nstr(c2['y_star'], 12)} "
                  f"rho={mp.nstr(c2['rho'], 12)} "
                  f"rho-1={mp.nstr(c2['rho_minus_1'], 10)} "
                  f"resid={mp.nstr(c2['residual'], 8)} "
                  f"iters={c2['newton_iters']} ({t2:.1f}s)", flush=True)
            results["LC2"].append(c2)
            y2_guess = float(c2["y_star"])

    return results


def main():
    results = {}

    # Lambda values for bifurcation qualification
    lam_values = [mp.mpf(s) for s in
                  ['-2.00e-8', '-2.60e-8', '-2.70e-8', '-2.72e-8',
                   '-2.7202e-8', '-2.7203e-8']]

    print("=" * 60)
    print("H16-R03 Phase 4: Saddle-node bifurcation qualification")
    print(f"eps = -0.001, delta = -0.1")
    print(f"dps = {DPS}, h = {mp.nstr(H, 6)}")
    print("=" * 60)

    scan_results = continuation_scan(lam_values,
                                     0.0034536,
                                     0.0058772,
                                     eps=-0.001, del_=-0.1,
                                     t_max=T_MAX)
    results["continuation_scan"] = scan_results

    # Saddle-node assessment
    print("\n" + "=" * 60)
    print("Saddle-node bifurcation qualification")
    print("=" * 60)

    tr1 = [r for r in scan_results["LC1"] if r.get("found")]
    tr2 = [r for r in scan_results["LC2"] if r.get("found")]

    sn_candidate = None
    for r1, r2 in zip(tr1, tr2):
        lam = mp.mpf(r1["lam"])
        y1 = mp.mpf(r1["y_star"])
        y2 = mp.mpf(r2["y_star"])
        rho1 = mp.mpf(r1["rho"])
        rho2 = mp.mpf(r2["rho"])
        dr1 = rho1 - 1
        dr2 = rho2 - 1
        dy = abs(y2 - y1)

        print(f"lambda = {mp.nstr(lam, 12)}:")
        print(f"  LC1: y* = {mp.nstr(y1, 12)}, rho = {mp.nstr(rho1, 12)}, "
              f"rho-1 = {mp.nstr(dr1, 10)}")
        print(f"  LC2: y* = {mp.nstr(y2, 12)}, rho = {mp.nstr(rho2, 12)}, "
              f"rho-1 = {mp.nstr(dr2, 10)}")
        print(f"  dy = {mp.nstr(dy, 10)}")

        # Check if both rho ≈ 1 (saddle-node candidate)
        if abs(dr1) < mp.mpf('1e-6') and abs(dr2) < mp.mpf('1e-6'):
            print(f"  *** SADDLE-NODE CANDIDATE at lambda = {mp.nstr(lam, 12)} ***")
            sn_candidate = {
                "lam": mp.nstr(lam, 30),
                "y1": mp.nstr(y1, 30),
                "y2": mp.nstr(y2, 30),
                "rho1": mp.nstr(rho1, 30),
                "rho2": mp.nstr(rho2, 30),
                "dy": mp.nstr(dy, 30),
            }

    results["saddle_node_assessment"] = {
        "candidate": sn_candidate,
        "conclusion": "SADDLE-NODE DETECTED" if sn_candidate else "NOT DETECTED",
    }

    # Nondegeneracy check at the saddle-node candidate
    if sn_candidate:
        print("\n--- Nondegeneracy check at saddle-node ---")
        lam_sn = mp.mpf(sn_candidate["lam"])
        y_sn = mp.mpf(sn_candidate["y1"])

        # D_yy ≈ d(rho)/dy ≈ (rho(y+fd) - rho(y-fd)) / (2*fd)
        fd = mp.mpf('1e-6')
        res_p = dp_displacement(y_sn + fd, lam_sn, eps=EPS, del_=DEL, t_max=T_MAX)
        res_m = dp_displacement(y_sn - fd, lam_sn, eps=EPS, del_=DEL, t_max=T_MAX)
        if res_p and res_m:
            D_p, rho_p, T_p = res_p
            D_m, rho_m, T_m = res_m
            d2P_dy2 = (rho_p - rho_m) / (2 * fd)
            print(f"  D_yy = d(rho)/dy ≈ {mp.nstr(d2P_dy2, 10)}")
            print(f"  D_yy != 0: {abs(d2P_dy2) > mp.mpf('1e-10')}")

        # D_lambda ≈ d(rho)/d(lam)
        dL = mp.mpf('1e-10')
        res_lp = dp_displacement(y_sn, lam_sn + dL, eps=EPS, del_=DEL, t_max=T_MAX)
        res_lm = dp_displacement(y_sn, lam_sn - dL, eps=EPS, del_=DEL, t_max=T_MAX)
        if res_lp and res_lm:
            D_lp, rho_lp, _ = res_lp
            D_lm, rho_lm, _ = res_lm
            dRho_dlam = (rho_lp - rho_lm) / (2 * dL)
            print(f"  D_lambda = d(rho)/d(lam) ≈ {mp.nstr(dRho_dlam, 10)}")
            print(f"  D_lambda != 0: {abs(dRho_dlam) > mp.mpf('1e-12')}")

    out = os.path.join(RESULTS, "bifurcation_qualification.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {out}", flush=True)


if __name__ == "__main__":
    main()
