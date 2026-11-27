# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Milestone 3 verification: numeric check of the quadratic Lyapunov quantities.

For two parameter sets we:
  (1) evaluate the symbolic focal quantities sigma4, sigma6, sigma8,
  (2) predict the weak-focus order = first even degree with nonzero sigma,
  (3) integrate the system and fit the Poincare return map
      P(r) = r + c3 r^3 + c5 r^5 + c7 r^7 on the section {y=0, x>0},
  (4) check the first nonzero return coefficient occurs at the predicted order
      and that a symbolic center candidate gives an (numerically) identity map.

Integrator: scipy DOP853, rtol=1e-11, atol=1e-13, max_step=0.01.
"""
import numpy as np
from scipy.integrate import solve_ivp
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from lyapunov import PARAMS, sigma4, sigma6, sigma8, subs_num

P_expr = None  # not needed; build rhs directly from vals


def make_rhs(vals):
    def rhs(t, z):
        xv, yv = z
        Pv = (vals['a20'] * xv**2 + vals['a11'] * xv * yv + vals['a02'] * yv**2)
        Qv = (vals['b20'] * xv**2 + vals['b11'] * xv * yv + vals['b02'] * yv**2)
        return [-yv + Pv, xv + Qv]
    return rhs


def return_map(vals, r0, tmax=60):
    rhs = make_rhs(vals)

    def cross_up(t, z):
        return z[1]
    cross_up.direction = 1
    cross_up.terminal = False
    sol = solve_ivp(rhs, (0, tmax), [r0, 0.0], events=cross_up,
                    rtol=1e-11, atol=1e-13, max_step=0.01)
    for te, ye in zip(sol.t_events[0], sol.y_events[0]):
        if te > 1e-3 and ye[0] > 0:
            return ye[0]
    return None


def fit_return(vals, rs):
    cols, ys = [], []
    for r in rs:
        pr = return_map(vals, r)
        if pr is None:
            return None
        cols.append([r**3, r**5, r**7])
        ys.append(pr - r)
    c, *_ = np.linalg.lstsq(np.array(cols), np.array(ys), rcond=None)
    return c  # [c3, c5, c7]


def subs(vals):
    return {s: float(vals[str(s)]) for s in PARAMS}


CASES = [
    ("order-1 focus (a02=a11=1)", dict(a20=0, a11=1, a02=1, b20=0, b11=0, b02=0)),
    ("symbolic center candidate (a02=1 only)", dict(a20=0, a11=0, a02=1, b20=0, b11=0, b02=0)),
    ("generic order-1", dict(a20=0.3, a11=-0.2, a02=0.4, b20=0.1, b11=0.05, b02=-0.15)),
]

EXP_IDX = {4: 0, 6: 1, 8: 2}  # sigma degree -> return-map coefficient index

for name, vals in CASES:
    s = subs(vals)
    sg = {k: subs_num(f, s) for k, f in [(4, sigma4()), (6, sigma6()), (8, sigma8())]}
    order = None
    for k in [4, 6, 8]:
        if abs(sg[k]) > 1e-9:
            order = k
            break
    c = fit_return(vals, [0.02, 0.03, 0.04, 0.05])
    print(f"=== {name} ===")
    print(f"  symbolic: sigma4={sg[4]: .3e}  sigma6={sg[6]: .3e}  sigma8={sg[8]: .3e}")
    print(f"  predicted weak-focus order: {order}")
    if c is None:
        print("  numeric fit failed (no return)")
        continue
    print(f"  numeric return coeffs: c3={c[0]: .3e}  c5={c[1]: .3e}  c7={c[2]: .3e}")
    if order is None:
        ok_center = all(abs(v) < 1e-4 for v in c)
        print(f"  center candidate -> all return coeffs ~0: {ok_center}")
    else:
        ei = EXP_IDX[order]
        earlier_ok = all(abs(c[j]) < 1e-4 for j in range(ei))
        print(f"  earlier coeffs ~0: {earlier_ok}, "
              f"target c[{ei}]={c[ei]: .3e} vs sigma{order}={sg[order]: .3e}")
