# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""Search for an order-3 quadratic weak focus: sigma4=sigma6=0, sigma8!=0."""
import numpy as np
from scipy.optimize import root
import sympy as sp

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
for k in range(3, 9):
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

def focal_param_expr(k):
    f = sp.expand(focals[k])
    m = k // 2
    return sp.expand(f / (r2**m))

f4 = sp.lambdify(params_sym, focal_param_expr(4), 'numpy')
f6 = sp.lambdify(params_sym, focal_param_expr(6), 'numpy')
f8 = sp.lambdify(params_sym, focal_param_expr(8), 'numpy')

def equations(u, fixed):
    # u = (a20, a11); fixed = (a02,b20,b11,b02)
    a20v, a11v = u
    a02v, b20v, b11v, b02v = fixed
    return [f4(a20v, a11v, a02v, b20v, b11v, b02v),
            f6(a20v, a11v, a02v, b20v, b11v, b02v)]

found = []
fixed = (1.0, 0.3, 0.1, 0.2)  # a02,b20,b11,b02
rng = np.random.default_rng(0)
for trial in range(2000):
    guess = rng.uniform(-2, 2, size=2)
    sol = root(equations, guess, args=(fixed,))
    if sol.success:
        a20v, a11v = sol.x
        s4 = f4(a20v, a11v, *fixed)
        s6 = f6(a20v, a11v, *fixed)
        s8 = f8(a20v, a11v, *fixed)
        if abs(s4) < 1e-8 and abs(s6) < 1e-8 and abs(s8) > 1e-4:
            found.append((a20v, a11v, s4, s6, s8))
            print(f"ORDER-3 candidate: a20={a20v:.6f} a11={a11v:.6f} "
                  f"sigma4={s4:.2e} sigma6={s6:.2e} sigma8={s8:.3e}")
            break

if not found:
    print("No order-3 point found with this fixed set; try other fixed values.")
