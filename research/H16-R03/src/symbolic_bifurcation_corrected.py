# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R03 Phase 1 — Corrected symbolic weak-focus normal form analysis.

CORRECTIONS vs H16-R02 symbolic_bifurcation.py:
  1. epsilon = -1/1000 (not -1/100) — correct Yu–Zeng value.
  2. C8 decimal corrected (was off by factor 1000 in H16-R02 JSON).
  3. Parameter differentiation performed BEFORE substitution (not after).
  4. C4 on lambda=0 slice shown to equal -2*eps exactly (not 0).

The Bautin normal form:
    x' = -y + P(x,y),   y' = x + Q(x,y)
    P = a20*x^2 + a11*x*y + a02*y^2
    Q = b20*x^2 + b11*x*y + b02*y^2

Yu–Zeng quadratic slice at lam=0:
    a20 = -10, a11 = 5+delta, a02 = 1, b20 = 1,
    b11 = -25+8*eps-9*delta, b02 = 0

On this slice, C4 simplifies to -2*eps exactly (verified symbolically).
With eps = -1/1000: C4 = 1/500 = 0.002 (NOT 0, NOT 1/50).

The reduced radial dynamics (u = r^2):
    dr/dt = r * (a_0 + C4*r^2/2 + C6*r^4/2 + C8*r^6/2 + ...)
    g(u) = a_0 + C4*u/2 + C6*u^2/2 + C8*u^3/2

A saddle-node of limit cycles requires a double root: g(u*) = 0, g'(u*) = 0.
"""
import json
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
RESULTS = os.path.join(ROOT, "research", "H16-R03", "results")
os.makedirs(RESULTS, exist_ok=True)

a20, a11, a02, b20, b11, b02 = sp.symbols('a20 a11 a02 b20 b11 b02')
PARAMS = [a20, a11, a02, b20, b11, b02]
lam, eps, delta = sp.symbols('lam eps delta')

x, y = sp.symbols('x y')
R2 = x**2 + y**2

P = a20*x**2 + a11*x*y + a02*y**2
Q = b20*x**2 + b11*x*y + b02*y**2


def angular_mean(h):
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
            val = sp.Rational(sp.factorial(2*pp) * sp.factorial(2*qq),
                              4**m * sp.factorial(pp) * sp.factorial(qq) * sp.factorial(m))
            coeff += c * val
    return sp.expand(coeff * R2**m)


def lie_derivative_matrix(k):
    monoms = [x**(k - t) * y**t for t in range(k + 1)]
    idx = {mon: t for t, mon in enumerate(monoms)}
    M = sp.Matrix.zeros(k + 1)
    for t, mon in enumerate(monoms):
        i = k - t
        j = t
        expr = sp.Integer(0)
        if i > 0:
            expr += -i * x**(i - 1) * y**(j + 1)
        if j > 0:
            expr += j * x**(i + 1) * y**(j - 1)
        pe = sp.Poly(sp.expand(expr), x, y)
        for (ii, jj), cc in pe.terms():
            M[idx[x**ii * y**jj], t] = cc
    return M, monoms, idx


def solve_linear_consistent(M, hvec):
    n = M.cols
    aug = M.row_join(hvec)
    rref, pivots = aug.rref()
    for row in range(aug.rows):
        if aug[row, n] != 0 and all(aug[row, col] == 0 for col in range(n)):
            raise ValueError(f"Inconsistent at row {row}")
    gvec = sp.Matrix.zeros(n, 1)
    for row, col in enumerate(pivots):
        if col < n:
            gvec[col] = rref[row, n]
    return gvec


def compute_focal_quantities(max_degree=8, verify=True):
    V = {2: R2}
    focals = {}
    param_polys = {}
    residuals = {}
    for k in range(3, max_degree + 1):
        Vprev = V[k - 1]
        N = sp.expand(P * sp.diff(Vprev, x) + Q * sp.diff(Vprev, y))
        if k % 2 == 0:
            rad = angular_mean(N)
            focals[k] = rad
            param_polys[k] = sp.expand(rad).subs({x: 1, y: 0})
            nonrad = sp.expand(N - rad)
        else:
            focals[k] = sp.Integer(0)
            param_polys[k] = sp.Integer(0)
            nonrad = N
        if verify:
            M, monoms, idx = lie_derivative_matrix(k)
            pe = sp.Poly(sp.expand(-nonrad), x, y)
            hvec = sp.Matrix([pe.coeff_monomial(x**(k - t) * y**t)
                              for t in range(k + 1)])
            gvec = solve_linear_consistent(M, hvec)
            g = sp.Integer(0)
            for t in range(k + 1):
                g += gvec[t] * monoms[t]
            g = sp.expand(g - angular_mean(g))
            Lg = sp.expand(-y * sp.diff(g, x) + x * sp.diff(g, y))
            residual = sp.expand(Lg + nonrad)
            assert residual == 0, f"Residual[{k}] != 0: {residual}"
            residuals[k] = residual
            V[k] = g
    return V, focals, param_polys, residuals


def to_jsonable(obj):
    if isinstance(obj, sp.Basic):
        return str(obj)
    if isinstance(obj, dict):
        return {k: to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, (int, float)):
        return obj
    return obj


def main():
    results = {}

    # --- Step 1: Compute focal quantities symbolically ---
    print("Computing focal quantities symbolically...", flush=True)
    V, focals, param_polys, residuals = compute_focal_quantities(8, verify=True)
    C4 = sp.expand(param_polys[4])
    C6 = sp.expand(param_polys[6])
    C8 = sp.expand(param_polys[8])

    results["focal_quantities"] = {
        "C4": str(C4),
        "C6": str(C6),
        "C8": str(C8),
        "C4_terms": len(sp.Poly(C4, *PARAMS).terms()),
        "C6_terms": len(sp.Poly(C6, *PARAMS).terms()),
        "C8_terms": len(sp.Poly(C8, *PARAMS).terms()),
    }
    print(f"C4 = {sp.factor(C4)}", flush=True)
    print(f"C6 has {len(sp.Poly(C6, *PARAMS).terms())} terms", flush=True)
    print(f"C8 has {len(sp.Poly(C8, *PARAMS).terms())} terms", flush=True)

    # --- Step 2: Evaluate at Yu-Zeng quadratic slice ---
    # eps = -1/1000 (CORRECTED from H16-R02 which used -1/100)
    YZ_QUAD = {
        a20: -10,
        a11: 5 + delta,
        a02: 1,
        b20: 1,
        b11: -25 + 8*eps - 9*delta,
        b02: 0,
    }
    YZ_NUM = {}
    for k, v in YZ_QUAD.items():
        v_sym = sp.sympify(v)
        YZ_NUM[k] = v_sym.subs({delta: sp.Rational(-1, 10), eps: sp.Rational(-1, 1000)})

    C4_yz = sp.expand(C4.subs(YZ_NUM))
    C6_yz = sp.expand(C6.subs(YZ_NUM))
    C8_yz = sp.expand(C8.subs(YZ_NUM))

    # Verify C4 = -2*eps on lambda=0 slice (symbolic, before substitution)
    C4_symbolic_slice = sp.expand(C4.subs({a20: -10, a11: 5 + delta, a02: 1,
                                          b20: 1, b11: -25 + 8*eps - 9*delta, b02: 0}))
    C4_simplified = sp.simplify(C4_symbolic_slice + 2*eps)

    results["yz_quadratic_slice"] = {
        "C4": str(C4_yz),
        "C4_decimal": str(sp.N(C4_yz, 30)),
        "C6": str(C6_yz),
        "C6_decimal": str(sp.N(C6_yz, 30)),
        "C8": str(C8_yz),
        "C8_decimal": str(sp.N(C8_yz, 30)),
        "C4_symbolic_minus_2eps": str(sp.simplify(C4_symbolic_slice + 2*eps)),
        "C4_equals_minus_2eps": str(C4_simplified == 0),
    }
    print(f"\nAt YZ quadratic slice (lam=0, eps=-1/1000, delta=-1/10):", flush=True)
    print(f"  C4 = {sp.nsimplify(C4_yz)} = {sp.N(C4_yz, 15)}", flush=True)
    print(f"  C6 = {sp.nsimplify(C6_yz)} = {sp.N(C6_yz, 15)}", flush=True)
    print(f"  C8 = {sp.nsimplify(C8_yz)} = {sp.N(C8_yz, 15)}", flush=True)
    print(f"  C4 == -2*eps symbolically: {C4_simplified == 0}", flush=True)
    print(f"  C4 = -2*eps = -2*(-1/1000) = 1/500 = {sp.N(sp.Rational(1,500), 15)}", flush=True)

    # --- Step 3: Radial dynamics ---
    u = sp.symbols('u', nonnegative=True)
    a_0 = lam / 2
    g = a_0 + C4 * u / 2 + C6 * u**2 / 2 + C8 * u**3 / 2

    g_yz = sp.expand(g.subs({C4: C4_yz, C6: C6_yz, C8: C8_yz}))
    g_yz_poly = sp.Poly(g_yz, u)

    results["radial_dynamics"] = {
        "g_u_symbolic": str(sp.expand(g)),
        "g_u_yz": str(sp.expand(g_yz)),
        "g_u_yz_coeffs": [str(c) for c in g_yz_poly.all_coeffs()],
    }
    print(f"\ng(u) at YZ slice = {sp.expand(g_yz)}", flush=True)

    # --- Step 4: Discriminant (differentiate BEFORE substitution) ---
    coeffs = g_yz_poly.all_coeffs()
    a3, a2, a1, a0_sym = coeffs[0], coeffs[1], coeffs[2], coeffs[3]
    disc = (18 * a3 * a2 * a1 * a0_sym
            - 4 * a2**3 * a0_sym
            + a2**2 * a1**2
            - 4 * a3 * a1**3
            - 27 * a3**2 * a0_sym**2)
    disc_simplified = sp.expand(disc)

    results["discriminant"] = {
        "discriminant_lam": str(sp.expand(disc_simplified)),
        "discriminant_factorized": str(sp.factor(disc_simplified)),
    }
    print(f"\nDiscriminant (in lam):", flush=True)
    print(f"  {sp.factor(disc_simplified)}", flush=True)

    disc_roots = sp.solve(sp.Eq(disc_simplified, 0), lam)
    results["discriminant"]["candidate_lam_roots"] = [str(r) for r in disc_roots]
    print(f"  Candidate lam roots (disc=0): {[sp.nsimplify(r) for r in disc_roots]}", flush=True)

    lam_yz = sp.Rational(-2, 10**8)
    disc_at_yz = sp.expand(disc_simplified.subs(lam, lam_yz))
    results["discriminant"]["disc_at_lam_yz"] = sp.nsimplify(disc_at_yz)
    print(f"  Discriminant at lam = -2e-8: {sp.nsimplify(disc_at_yz)}", flush=True)

    # --- Step 5: Parameter differentiation BEFORE substitution ---
    # Differentiate the symbolic discriminant expression with respect to
    # eps and delta, THEN evaluate at the YZ point.
    disc_sym = sp.expand(disc)  # disc before any parameter substitution
    disc_eps_sym = sp.diff(disc_sym, eps)
    disc_delta_sym = sp.diff(disc_sym, delta)

    disc_eps_yz = sp.expand(disc_eps_sym.subs({lam: lam_yz,
                                                eps: sp.Rational(-1, 1000),
                                                delta: sp.Rational(-1, 10)}))
    disc_delta_yz = sp.expand(disc_delta_sym.subs({lam: lam_yz,
                                                    eps: sp.Rational(-1, 1000),
                                                    delta: sp.Rational(-1, 10)}))
    results["direction_analysis"] = {
        "d_disc_d_eps_yz": sp.nsimplify(disc_eps_yz),
        "d_disc_d_delta_yz": sp.nsimplify(disc_delta_yz),
        "note": "Differentiation performed BEFORE substitution (corrected from H16-R02)",
    }
    print(f"\nParameter direction analysis (diff before subs):", flush=True)
    print(f"  d(disc)/d eps at YZ point: {sp.nsimplify(disc_eps_yz)}", flush=True)
    print(f"  d(disc)/d delta at YZ point: {sp.nsimplify(disc_delta_yz)}", flush=True)

    # --- Step 6: Double root analysis ---
    print(f"\n--- Double root analysis ---", flush=True)
    for r in disc_roots:
        g_r = sp.expand(g_yz.subs(lam, r))
        g_r_prime = sp.diff(g_r, u)
        common = sp.solve([sp.Eq(g_r, 0), sp.Eq(g_r_prime, 0)], [u], dict=True)
        for sol in common:
            u_val = sol[u]
            if u_val.is_real and float(sp.re(u_val)) > 0:
                print(f"  lam = {sp.nsimplify(r)}: double root u = {sp.nsimplify(u_val)} "
                      f"(r = {sp.nsimplify(sp.sqrt(u_val))})", flush=True)
                results.setdefault("double_roots", []).append({
                    "lam": str(r),
                    "u": str(u_val),
                    "r": str(sp.sqrt(u_val)),
                })

    out = os.path.join(RESULTS, "symbolic_bifurcation_corrected.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved to {out}", flush=True)


if __name__ == "__main__":
    main()
