# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R03 Phase 2 — Fast continuation using scipy solve_ivp (double precision)
for root finding, mpmath for high-precision verification.

System: Yu–Zeng 2020, eq. 13. eps=-0.001, delta=-0.1 fixed.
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


# ---------------------------------------------------------------------------
# Newton fixed-point in double precision
# ---------------------------------------------------------------------------

def newton_fixed_point_dp(y_guess, lam, eps=EPS, del_=DEL,
                          t_max=T_MAX, max_iters=25, tol=1e-13):
    """Newton's method on D(y) = 0 in double precision."""
    y = float(y_guess)
    lam = float(lam)

    for it in range(max_iters):
        res = dp_displacement(y, lam, eps, del_, t_max=t_max)
        if res is None:
            return None, {"evaluation_failed": True, "iter": it, "y": y}
        D_val, dPdy, T, transverse = res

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
            D_final, dPdy_final, T_final, transverse_final = res
            rho = dPdy_final  # On section x=0, dP/dy0 = m11 = rho (y'(T)=0)
            return {
                "y_star": mp.mpf(str(y)),
                "period": mp.mpf(str(T_final)),
                "rho": mp.mpf(str(rho)),
                "rho_minus_1": mp.mpf(str(rho - 1)),
                "residual": mp.mpf(str(D_final)),
                "cond_factor": mp.mpf(1) / abs(rho - 1) if rho != 1 else mp.inf,
                "transverse": bool(transverse_final),
                "lam": mp.mpf(str(lam)),
                "newton_iters": it + 1,
                "converged": True,
            }, None

        y = y_new

    res = dp_displacement(y, lam, eps, del_, t_max=t_max)
    if res is None:
        return None, {"no_convergence": True, "y": y}
    D_final, dPdy_final, T_final, transverse_final = res
    rho = dPdy_final
    return {
        "y_star": mp.mpf(str(y)),
        "period": mp.mpf(str(T_final)),
        "rho": mp.mpf(str(rho)),
        "rho_minus_1": mp.mpf(str(rho - 1)),
        "residual": mp.mpf(str(D_final)),
        "cond_factor": mp.mpf(1) / abs(rho - 1) if rho != 1 else mp.inf,
        "transverse": bool(transverse_final),
        "lam": mp.mpf(str(lam)),
        "newton_iters": max_iters,
        "converged": False,
    }, None


# ---------------------------------------------------------------------------
# Continuation scan
# ---------------------------------------------------------------------------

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
        c1, err1 = newton_fixed_point_dp(y1_guess, lam_float, eps, del_,
                                          t_max=t_max)
        t1 = time.time() - t0

        if c1 is None:
            print(f"  LC1: NOT FOUND ({err1})", flush=True)
            results["LC1"].append({"lam": mp.nstr(lam, 12), "found": False,
                                    "error": str(err1)})
            y1_guess = 0.0034536
        else:
            # High-precision re-evaluation
            y_hp = float(c1["y_star"])
            D_hp, info_hp = displacement_hp(y_hp, float(c1["lam"]),
                                             dps=DPS, h=H, t_max=t_max)
            if D_hp is not None:
                c1["residual_hp"] = mp.mpf(str(D_hp))
                c1["y_return_hp"] = c1["y_star"] + mp.mpf(str(D_hp))
            print(f"  LC1: y*={mp.nstr(c1['y_star'], 12)} "
                  f"rho={mp.nstr(c1['rho'], 10)} "
                  f"rho-1={mp.nstr(c1['rho_minus_1'], 8)} "
                  f"resid={mp.nstr(c1['residual'], 8)} "
                  f"iters={c1['newton_iters']} ({t1:.1f}s)", flush=True)
            results["LC1"].append(c1)
            y1_guess = float(c1["y_star"])

        # LC2
        t0 = time.time()
        c2, err2 = newton_fixed_point_dp(y2_guess, lam_float, eps, del_,
                                          t_max=t_max)
        t2 = time.time() - t0

        if c2 is None:
            print(f"  LC2: NOT FOUND ({err2})", flush=True)
            results["LC2"].append({"lam": mp.nstr(lam, 12), "found": False,
                                    "error": str(err2)})
            y2_guess = 0.0058772
        else:
            y_hp = float(c2["y_star"])
            D_hp, info_hp = displacement_hp(y_hp, float(c2["lam"]),
                                             dps=DPS, h=H, t_max=t_max)
            if D_hp is not None:
                c2["residual_hp"] = mp.mpf(str(D_hp))
                c2["y_return_hp"] = c2["y_star"] + mp.mpf(str(D_hp))
            print(f"  LC2: y*={mp.nstr(c2['y_star'], 12)} "
                  f"rho={mp.nstr(c2['rho'], 10)} "
                  f"rho-1={mp.nstr(c2['rho_minus_1'], 8)} "
                  f"resid={mp.nstr(c2['residual'], 8)} "
                  f"iters={c2['newton_iters']} ({t2:.1f}s)", flush=True)
            results["LC2"].append(c2)
            y2_guess = float(c2["y_star"])

    return results


# ---------------------------------------------------------------------------
# High-precision displacement (final verification)
# ---------------------------------------------------------------------------

def displacement_hp(y_float, lam_float, eps=EPS, del_=DEL,
                    dps=DPS, h=H, t_max=T_MAX):
    y = mp.mpf(str(y_float))
    lam = mp.mpf(str(lam_float))
    y_ret, T, info = Q.first_return(y, lam=lam, eps=eps, del_=del_,
                                    dps=dps, h=h, eps_step=mp.mpf('1e-7'),
                                    t_max=t_max, refine_crossing=True,
                                    fd_step=None)
    if y_ret is None:
        return None, info
    return y_ret - mp.mpf(y), info


# ---------------------------------------------------------------------------
# Saddle-node solve
# ---------------------------------------------------------------------------

def solve_saddle_node(lam_guess, y_guess, eps=-0.001, del_=-0.1,
                      dps=DPS, h=H, t_max=T_MAX):
    lam = float(lam_guess)
    y = float(y_guess)

    Y_SCALE = 0.01
    LAM_SCALE = 1e-8

    Y = y / Y_SCALE
    L = lam / LAM_SCALE

    for newton_iter in range(40):
        y_cur = Y * Y_SCALE
        lam_cur = L * LAM_SCALE

        res = dp_displacement(y_cur, lam_cur, eps, del_, t_max=t_max)
        if res is None:
            return None, {"D_failed": True, "iter": newton_iter}
        D_val, dPdy_cur, _, _ = res
        Dy_val = dPdy_cur - 1

        G1 = D_val / Y_SCALE
        G2 = Dy_val

        dY = Y_SCALE * 1e-6
        dL = LAM_SCALE * 1e-6

        res_pp = dp_displacement(y_cur + dY, lam_cur, eps, del_, t_max=t_max)
        res_pm = dp_displacement(y_cur - dY, lam_cur, eps, del_, t_max=t_max)
        res_lp = dp_displacement(y_cur, lam_cur + dL, eps, del_, t_max=t_max)
        res_lm = dp_displacement(y_cur, lam_cur - dL, eps, del_, t_max=t_max)

        if any(r is None for r in [res_pp, res_pm, res_lp, res_lm]):
            return None, {"jac1_failed": True, "iter": newton_iter}

        D_pp, _, _, _ = res_pp
        D_pm, _, _, _ = res_pm
        D_lp, _, _, _ = res_lp
        D_lm, _, _, _ = res_lm

        dD_dy = (D_pp - D_pm) / (2 * dY)
        dD_dlam = (D_lp - D_lm) / (2 * dL)

        Dy_pp = dp_Dy(y_cur + dY, lam_cur, eps, del_, t_max=t_max)
        Dy_pm = dp_Dy(y_cur - dY, lam_cur, eps, del_, t_max=t_max)
        Dy_lp = dp_Dy(y_cur, lam_cur + dL, eps, del_, t_max=t_max)
        Dy_lm = dp_Dy(y_cur, lam_cur - dL, eps, del_, t_max=t_max)

        if any(v is None for v in [Dy_pp, Dy_pm, Dy_lp, Dy_lm]):
            return None, {"jac2_failed": True, "iter": newton_iter}

        dDy_dy = (Dy_pp - Dy_pm) / (2 * dY)
        dDy_dlam = (Dy_lp - Dy_lm) / (2 * dL)

        J11 = dD_dy
        J12 = dD_dlam * LAM_SCALE / Y_SCALE
        J21 = dDy_dy * Y_SCALE
        J22 = dDy_dlam * LAM_SCALE

        detJ = J11 * J22 - J12 * J21
        if abs(detJ) < 1e-300:
            return None, {"singular_jacobian": True, "iter": newton_iter}

        deltaY = (-G1 * J22 + G2 * J12) / detJ
        deltaL = (G1 * J21 - G2 * J11) / detJ

        Y_new = Y + deltaY
        L_new = L + deltaL

        if abs(deltaY) < mp.mpf('1e-25') and abs(deltaL) < mp.mpf('1e-25'):
            Y = Y_new
            L = L_new
            break

        Y = Y_new
        L = L_new

    y_star = Y * Y_SCALE
    lam_star = L * LAM_SCALE

    D_final, _ = displacement_hp(y_star, lam_star, dps=dps, h=h, t_max=t_max)
    cycle_info, _ = newton_fixed_point_dp(y_star, lam_star, eps, del_,
                                           t_max=t_max)

    return {
        "y_star": mp.mpf(str(y_star)),
        "lam_star": mp.mpf(str(lam_star)),
        "D_final": mp.mpf(str(D_final)) if D_final is not None else None,
        "Y_scaled": mp.mpf(str(Y)),
        "L_scaled": mp.mpf(str(L)),
        "newton_iters": newton_iter + 1,
        "cycle_info": cycle_info,
    }, None


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    results = {}

    lam_values = [mp.mpf(s) for s in
                  ['-2.00e-8', '-2.60e-8', '-2.70e-8', '-2.72e-8']]

    print("=" * 60)
    print("H16-R03 Phase 2a: Continuation scan across lambda")
    print(f"eps = -0.001, delta = -0.1")
    print(f"dps = {DPS}, h = {mp.nstr(H, 6)}")
    print("=" * 60)

    scan_results = continuation_scan(lam_values,
                                     0.0034536,
                                     0.0058772)
    results["continuation_scan"] = scan_results

    print("\n" + "=" * 60)
    print("H16-R03 Phase 2b: Saddle-node solve")
    print("External candidate: lam ≈ -2.7202386e-8, y* ≈ 0.0048522192")
    print("=" * 60)

    sn_result, sn_err = solve_saddle_node(-2.7202386e-8, 0.0048522192,
                                           eps=-0.001, del_=-0.1)

    if sn_result is None:
        print(f"Saddle-node solve FAILED: {sn_err}", flush=True)
        results["saddle_node"] = {"found": False, "error": str(sn_err)}
    else:
        print(f"  y_star = {mp.nstr(sn_result['y_star'], 16)}", flush=True)
        print(f"  lam_star = {mp.nstr(sn_result['lam_star'], 16)}", flush=True)
        print(f"  D_final = {mp.nstr(sn_result['D_final'], 10)}", flush=True)
        print(f"  Newton iters = {sn_result['newton_iters']}", flush=True)
        if sn_result["cycle_info"] is not None:
            ci = sn_result["cycle_info"]
            print(f"  Cycle rho = {mp.nstr(ci['rho'], 12)}", flush=True)
            print(f"  Cycle residual = {mp.nstr(ci['residual'], 8)}", flush=True)
        results["saddle_node"] = {
            "found": True,
            "y_star": mp.nstr(sn_result["y_star"], 35),
            "lam_star": mp.nstr(sn_result["lam_star"], 35),
            "D_final": mp.nstr(sn_result["D_final"], 35),
            "newton_iters": sn_result["newton_iters"],
            "cycle_info": {
                "y_star": mp.nstr(ci["y_star"], 35),
                "rho": mp.nstr(ci["rho"], 35),
                "rho_minus_1": mp.nstr(ci["rho_minus_1"], 35),
                "residual": mp.nstr(ci["residual"], 35),
            } if ci else None,
        }

    out = os.path.join(RESULTS, "continuation_scan.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {out}", flush=True)


if __name__ == "__main__":
    main()
