# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Tests for Milestone 3: Lyapunov (focus) quantities for the quadratic weak focus.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from lyapunov import PARAMS, sigma4, sigma6, sigma8, subs_num


def test_sigma4_is_param_polynomial():
    f = sigma4()
    assert f.free_symbols == set(PARAMS), f.free_symbols


def test_sigma4_known_specialisation():
    # a02 = a11 = 1, others 0  -> sigma4 = 1/4 (validated numerically earlier)
    vals = {s: 0.0 for s in PARAMS}
    vals[PARAMS[1]] = 1.0  # a11
    vals[PARAMS[2]] = 1.0  # a02
    assert abs(subs_num(sigma4(), vals) - 0.25) < 1e-12


def test_center_candidate_all_sigma_zero():
    # a02 = 1 only -> a center: sigma4=sigma6=sigma8=0
    vals = {s: 0.0 for s in PARAMS}
    vals[PARAMS[2]] = 1.0  # a02
    assert abs(subs_num(sigma4(), vals)) < 1e-12
    assert abs(subs_num(sigma6(), vals)) < 1e-12
    assert abs(subs_num(sigma8(), vals)) < 1e-12


def test_sigma4_structure():
    # sigma4 numerator is the quadratic form
    # a02*a11 + 2*a02*b02 + a11*a20 - 2*a20*b20 - b02*b11 - b11*b20 (over 4)
    a20, a11, a02, b20, b11, b02 = PARAMS
    expected = (a02*a11 + 2*a02*b02 + a11*a20 - 2*a20*b20
                - b02*b11 - b11*b20) / 4
    assert sp_expand_eq(sigma4(), expected)


def sp_expand_eq(a, b):
    import sympy as sp
    return sp.expand(a - b) == 0
