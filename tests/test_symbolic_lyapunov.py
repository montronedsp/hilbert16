# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Tests for M06.04 — Symbolic mathematics qualification: Lyapunov (focus)
quantities for the quadratic weak focus, with residual checks, homological
equation verification, and an independent numerical check of the
return-map leading coefficient c3 = pi*C4.

Cross-implementation audit: results from symbolic/lyapunov_qualified.py are
checked against src/lyapunov.py (independently written M3 implementation).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "symbolic"))

import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

import lyapunov as ly_old                      # src/lyapunov.py (M3)
import lyapunov_qualified as ly_new            # symbolic/lyapunov_qualified.py

from lyapunov_qualified import (
    PARAMS, focal_parameter_polynomial, compute_focal_quantities,
    focal_quantities_at, solve_linear_consistent, return_map_leading_coefficient,
    exact_examples, verify_example,
)


# ---------------------------------------------------------------------------
# Residual / homological-equation checks
# ---------------------------------------------------------------------------

def test_residuals_zero_through_degree_6():
    """The homological-equation residual L(V_k) + N^nonrad_k must be 0."""
    _, _, _, residuals = compute_focal_quantities(6, verify=True)
    assert all(sp.expand(v) == 0 for v in residuals.values())


def test_consistency_check_raises_on_inconsistent_system():
    """solve_linear_consistent must reject inconsistent systems."""
    from sympy import Matrix
    try:
        solve_linear_consistent(Matrix([[1, 1], [1, 1]]), Matrix([1, 0]))
    except ValueError:
        return
    raise AssertionError("inconsistent system not detected")


def test_solve_verifies_Mg_equals_hvec():
    """The returned solution must satisfy M g = hvec exactly."""
    from sympy import Matrix
    g = solve_linear_consistent(Matrix([[2, 0], [0, 4]]), Matrix([6, 8]))
    M = sp.Matrix([[2, 0], [0, 4]]); h = sp.Matrix([6, 8])
    assert M * g == h


# ---------------------------------------------------------------------------
# Cross-implementation audit vs src/lyapunov.py
# ---------------------------------------------------------------------------

def test_symbolic_sigma4_sigma6_match_milestone3():
    """sigma4 and sigma6 must agree exactly between the two implementations."""
    s4_new = focal_parameter_polynomial(4)
    s6_new = focal_parameter_polynomial(6)
    assert sp.expand(s4_new - ly_old.sigma4()) == 0
    assert sp.expand(s6_new - ly_old.sigma6()) == 0


def test_focal_quantities_at_matches_symbolic_subs():
    """The fast instance recursion must agree with symbolic substitution."""
    subs = {p: sp.Rational(str(v)) for p, v in
            zip(PARAMS, [sp.Rational(1, 3), 0, sp.Rational(-2, 5), 1, 0, sp.Rational(7, 8)])}
    vals = [subs[p] for p in PARAMS]
    inst = focal_quantities_at(vals, max_degree=8, verify=True)
    for k in [4, 6, 8]:
        expected = sp.expand(focal_parameter_polynomial(k).subs(subs))
        assert inst[k] == expected, f"sigma{k} mismatch at test instance"


# ---------------------------------------------------------------------------
# Return-map leading coefficient: c3 = pi * C4
# ---------------------------------------------------------------------------

def test_c3_equals_pi_C4_symbolic():
    """Derived relationship: P(r) - r = pi*C4*r^3 + O(r^4)."""
    rel = return_map_leading_coefficient()
    C4 = focal_parameter_polynomial(4)
    assert sp.expand(rel["c3"] - sp.pi * C4) == 0
    assert "pi * C4" in rel["relationship"]


def test_c3_numeric_first_order_focus():
    """
    Independent numerical check on the order-1 weak focus a02 = a11 = 1:
    C4 = 1/4, so the return map satisfies P(r) - r = pi/4 * r^3 + O(r^4).

    Integrator: scipy DOP853, rtol=1e-12, atol=1e-14, max_step=0.01.
    Section: {y=0, x>0}, first upward crossing after the start.
    """
    def rhs(t, z):
        x, y = z
        return [-y + x * y + y * y, x]   # P = xy + y^2, Q = 0

    def first_return(r0):
        def hit_y0(t, z):
            return z[1]
        hit_y0.direction = 1
        hit_y0.terminal = False
        sol = solve_ivp(rhs, (0, 40), [r0, 0.0], events=hit_y0,
                        rtol=1e-12, atol=1e-14, max_step=0.01)
        for te, ye in zip(sol.t_events[0], sol.y_events[0]):
            if te > 1e-3 and ye[0] > 0:
                return ye[0]
        return None

    rs = [sp.Rational(n, 1000) for n in (15, 20, 25, 30, 35, 40)]
    cols, ys = [], []
    for r in rs:
        pr = first_return(float(r))
        assert pr is not None, f"no return for r={r}"
        rf = float(r)
        cols.append([rf**3, rf**4, rf**5])
        ys.append(pr - rf)
    c, *_ = np.linalg.lstsq(np.array(cols), np.array(ys), rcond=None)
    c3 = c[0]
    expected = float(sp.pi) / 4  # C4 = 1/4  =>  c3 = pi/4
    rel_err = abs(c3 - expected) / expected
    assert rel_err < 0.01, f"c3={c3} expected~{expected} rel_err={rel_err}"


# ---------------------------------------------------------------------------
# Example orders
# ---------------------------------------------------------------------------

def test_example_orders():
    """Every exact example must have the expected weak-focus order."""
    for name, (param_dict, expected_order, _desc) in exact_examples().items():
        result = verify_example(name, param_dict, expected_order)
        assert result["order_matches"] is True, \
            f"{name}: expected {expected_order}, got {result['actual_order']} " \
            f"({[(k, result[f'sigma{k}'], result[f'sigma{k}_zero']) for k in [4,6,8] if f'sigma{k}' in result]})"


def test_hamiltonian_center_is_structural():
    """The Hamiltonian example has an exact first integral -> centre."""
    # H = -(x^2+y^2)/2 + x^3/3 + x y^2  gives  x' = H_y = -y + 2xy,
    #                                                               y' = -H_x = x - x^2 - y^2
    subs = {p: sp.Rational(str(v)) for p, v in
            zip(PARAMS, [0, 2, 0, -1, 0, -1])}
    s4 = focal_parameter_polynomial(4).subs(subs)
    s6 = focal_parameter_polynomial(6).subs(subs)
    assert sp.expand(s4) == 0
    assert sp.expand(s6) == 0
