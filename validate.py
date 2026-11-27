# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""Numerical validation of the Lyapunov/focus-quantity recursion.

For several parameter specialisations we:
  (1) substitute into the symbolic focal quantities sigma_4, sigma_6, sigma_8
  (2) predict the weak-focus order = first even degree with nonzero sigma
  (3) integrate the system and compute the Poincare return map P(r) on the
      positive x-axis for small r; fit P(r) = r + c3 r^3 + c5 r^5 + c7 r^7
  (4) check the first nonzero coefficient matches the predicted order.

System (linear part normalised to a centre):
    x' = -y + P(x,y),   y' = x + Q(x,y)
    P = a20 x^2 + a11 x y + a02 y^2
    Q = b20 x^2 + b11 x y + b02 y^2
"""
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

# ---- symbolic setup (same as lyapunov.py) ----
x, y = sp.symbols('x y')
a20, a11, a02, b20, b11, b02 = sp.symbols('a20 a11 a02 b20 b11 b02')
params_sym = [a20, a11, a02, b20, b11, b02]
P = a20*x**2 + a11*x*y + a02*y**2
Q = b20*x**2 + b11*x*y + b02*y**2
r2 = x**2 + y**2

def angular_mean(h, x, y):
    h = sp.expand(h)
    if h == 0:
        return sp.Integer(0)
    p = sp.Poly(h, x, y)
    deg = p.total_degree()
    if deg % 2 == 1:
        return sp.Integer(0)
    m = deg // 2
    coeff = sp.Integer(0)
    for (i, j), c in p.terms():
        if i % 2 == 0 and j % 2 == 0:
            pp, qq = i // 2, j // 2
            val = sp.Rational(sp.factorial(2*pp)*sp.factorial(2*qq),
                              4**m * sp.factorial(pp)*sp.factorial(qq)*sp.factorial(m))
            coeff += c*val
    return sp.expand(coeff * r2**m)

def build_L_matrix(k, x, y):
    monoms = [x**(k-t)*y**t for t in range(k+1)]
    idx = {mon: t for t, mon in enumerate(monoms)}
    M = sp.Matrix.zeros(k+1)
    for t, mon in enumerate(monoms):
        i = k - t; j = t
        expr = sp.Integer(0)
        if i > 0:
            expr += -i * x**(i-1) * y**(j+1)
        if j > 0:
            expr += j * x**(i+1) * y**(j-1)
        pe = sp.Poly(sp.expand(expr), x, y)
        for (ii, jj), cc in pe.terms():
            M[idx[x**ii*y**jj], t] = cc
    return M, monoms, idx

def solve_M(M, hvec):
    n = M.cols
    aug = M.row_join(hvec)
    rref, pivots = aug.rref()
    gvec = sp.Matrix.zeros(n, 1)
    for row, col in enumerate(pivots):
        if col < n:
            gvec[col] = rref[row, n]
    return gvec

def solve_L(h, x, y, k):
    h = sp.expand(h)
    M, monoms, idx = build_L_matrix(k, x, y)
    pe = sp.Poly(h, x, y)
    hvec = sp.Matrix([pe.coeff_monomial(x**(k-t)*y**t) for t in range(k+1)])
    gvec = solve_M(M, hvec)
    g = sp.Integer(0)
    for t in range(k+1):
        g += gvec[t]*monoms[t]
    return sp.expand(g - angular_mean(g, x, y))

V = {2: r2}
focals = {}
maxdeg = 8
for k in range(3, maxdeg+1):
    Vprev = V[k-1]
    N = sp.expand(P*sp.diff(Vprev, x) + Q*sp.diff(Vprev, y))
    if k % 2 == 0:
        rad = angular_mean(N, x, y)
        focals[k] = rad
        nonrad = sp.expand(N - rad)
    else:
        focals[k] = sp.Integer(0)
        nonrad = N
    V[k] = solve_L(sp.expand(-nonrad), x, y, k)

# Lambdify focal *coefficients* (strip the r2 factor): extract parameter poly.
def focal_param_poly(k):
    f = sp.expand(focals[k])
    # f = r2^(k/2) * C(params) ; divide
    m = k // 2
    C = sp.expand(f / (r2**m))
    return sp.Poly(C, *params_sym)

fpolys = {k: focal_param_poly(k) for k in [4, 6, 8]}

param_vals = {s: 0.0 for s in params_sym}
def subs_num(poly, vals):
    return float(poly.subs(vals))

# ---- numerical return map ----
def make_rhs(vals):
    def rhs(t, z):
        xv, yv = z
        Pv = (vals['a20']*xv**2 + vals['a11']*xv*yv + vals['a02']*yv**2)
        Qv = (vals['b20']*xv**2 + vals['b11']*xv*yv + vals['b02']*yv**2)
        return [-yv + Pv, xv + Qv]
    return rhs

def return_map(vals, r0, tmax=50):
    rhs = make_rhs(vals)
    # start at (r0, 0); find first return to positive x-axis with y crossing 0 upward
    events = []
    def cross_up(t, z):
        return z[1]
    cross_up.direction = 1
    cross_up.terminal = False
    sol = solve_ivp(rhs, (0, tmax), [r0, 0.0], events=cross_up,
                    rtol=1e-11, atol=1e-13, max_step=0.01)
    # first event after t=0 with x>0
    for te, ye in zip(sol.t_events[0], sol.y_events[0]):
        if te > 1e-3 and ye[0] > 0:
            return ye[0]
    return None

def fit_return(vals, rs):
    """Fit P(r)=r+c3 r^3+c5 r^5+c7 r^7 to computed returns."""
    cols = []
    ys = []
    for r in rs:
        pr = return_map(vals, r)
        if pr is None:
            return None
        cols.append([r**3, r**5, r**7])
        ys.append(pr - r)
    A = np.array(cols)
    b = np.array(ys)
    c, *_ = np.linalg.lstsq(A, b, rcond=None)
    return c  # [c3,c5,c7]

cases = [
    ("order1 (a02=a11=1)", dict(a20=0,a11=1,a02=1,b20=0,b11=0,b02=0)),
    ("order2-ish (a02=1)", dict(a20=0,a11=0,a02=1,b20=0,b11=0,b02=0)),
    ("generic", dict(a20=0.3,a11=-0.2,a02=0.4,b20=0.1,b11=0.05,b02=-0.15)),
    ("linear centre (all zero)", dict(a20=0,a11=0,a02=0,b20=0,b11=0,b02=0)),
]

for name, vals in cases:
    subs = {s: float(vals[str(s)]) for s in params_sym}
    sigmas = {k: subs_num(fpolys[k], subs) for k in [4,6,8]}
    order = None
    for k in [4,6,8]:
        if abs(sigmas[k]) > 1e-8:
            order = k; break
    print(f"=== {name} ===")
    print(f"  symbolic sigmas: sigma4={sigmas[4]:.3e}  sigma6={sigmas[6]:.3e}  sigma8={sigmas[8]:.3e}")
    print(f"  predicted first-nonzero order: {order}")
    if order is None:
        print("  (symbolic center candidate; return map should be identity)")
    rs = [0.02, 0.03, 0.04, 0.05]
    c = fit_return(vals, rs)
    if c is None:
        print("  numeric fit failed")
        continue
    print(f"  numeric return coeffs: c3={c[0]:.3e} c5={c[1]:.3e} c7={c[2]:.3e}")
    # map predicted order -> expected first-nonzero among c3,c5,c7
    exp_idx = {4:0, 6:1, 8:2}
    if order is not None:
        ei = exp_idx[order]
        earlier = [abs(c[j]) for j in range(ei)]
        print(f"  earlier coeffs all ~0: {all(v<1e-4 for v in earlier)}, "
              f"target coeff={c[ei]:.3e} (symbolic sigma={sigmas[order]:.3e})")
