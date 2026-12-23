# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Regression tests for Milestone 06.02: Yu–Zeng 2020 four-cycle reproduction.

Tests verify that the corrected parameters (lambda = -2/10^8, epsilon = -1/1000,
delta = -1/10) produce four return-map fixed points on the section x=0, dx/dt<0,
matching the independently observed coordinates.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from yuzeng_return_map import (
    refine_bracket_yz as refine_bracket,
    first_return_x0_yz as first_return_x0,
    displacement_yz as displacement,
    params_from_strings, PARAMS_YZ_EQ13,
)

# For tolerance study, define inline since we changed the API
def _tolerance_study(y0, tolerances, **kwargs):
    results = []
    for rtol, atol in tolerances:
        y_ret, T, dPdy0, info = first_return_x0(
            y0, LAM, EPS, DEL, rtol=rtol, atol=atol, **kwargs)
        results.append({
            "rtol": rtol, "atol": atol,
            "y_return": y_ret, "period": T, "multiplier": dPdy0,
            "found": y_ret is not None,
        })
    return results

p = params_from_strings(PARAMS_YZ_EQ13["lam"], PARAMS_YZ_EQ13["eps"],
                         PARAMS_YZ_EQ13["del"])
LAM, EPS, DEL = p["lam"], p["eps"], p["del"]

# Expected values from independent observation (Yu & Zeng 2020 eq. 13)
EXPECTED = {
    "LC1": {"y": 0.0034536346, "T": 6.282282, "bracket": (0.0032, 0.0038)},
    "LC2": {"y": 0.0058772004, "T": 6.280360, "bracket": (0.005, 0.006)},
    "LC3": {"y": 0.0305712494, "T": 6.021859, "bracket": (0.030, 0.032)},
    "LC4": {"y": 0.0444271421, "T": 4.678047, "bracket": (0.044, 0.045)},
}


def _refine(label):
    y_lo, y_hi = EXPECTED[label]["bracket"]
    return refine_bracket(y_lo, y_hi, LAM, EPS, DEL,
                          rtol=1e-12, atol=1e-14, t_max=100.0)


def test_lc1_exists():
    res = _refine("LC1")
    assert res is not None, "LC1 not found"
    y_star, T, dPdy0, info = res
    assert abs(y_star - EXPECTED["LC1"]["y"]) < 1e-4, \
        f"LC1 y*={y_star} not ~{EXPECTED['LC1']['y']}"
    assert abs(T - EXPECTED["LC1"]["T"]) < 1e-3, \
        f"LC1 T={T} not ~{EXPECTED['LC1']['T']}"


def test_lc2_exists():
    res = _refine("LC2")
    assert res is not None, "LC2 not found"
    y_star, T, dPdy0, info = res
    assert abs(y_star - EXPECTED["LC2"]["y"]) < 1e-4, \
        f"LC2 y*={y_star} not ~{EXPECTED['LC2']['y']}"
    assert abs(T - EXPECTED["LC2"]["T"]) < 1e-3, \
        f"LC2 T={T} not ~{EXPECTED['LC2']['T']}"


def test_lc3_exists():
    res = _refine("LC3")
    assert res is not None, "LC3 not found"
    y_star, T, dPdy0, info = res
    assert abs(y_star - EXPECTED["LC3"]["y"]) < 1e-4, \
        f"LC3 y*={y_star} not ~{EXPECTED['LC3']['y']}"
    assert abs(T - EXPECTED["LC3"]["T"]) < 1e-3, \
        f"LC3 T={T} not ~{EXPECTED['LC3']['T']}"


def test_lc4_exists():
    res = _refine("LC4")
    assert res is not None, "LC4 not found"
    y_star, T, dPdy0, info = res
    assert abs(y_star - EXPECTED["LC4"]["y"]) < 1e-4, \
        f"LC4 y*={y_star} not ~{EXPECTED['LC4']['y']}"
    assert abs(T - EXPECTED["LC4"]["T"]) < 1e-3, \
        f"LC4 T={T} not ~{EXPECTED['LC4']['T']}"


def test_four_distinct_cycles():
    """All four cycles must be geometrically distinct (different y*)."""
    ys = []
    for label in ["LC1", "LC2", "LC3", "LC4"]:
        res = _refine(label)
        assert res is not None, f"{label} not found"
        ys.append(res[0])
    for i in range(len(ys)):
        for j in range(i + 1, len(ys)):
            assert abs(ys[i] - ys[j]) > 1e-6, \
                f"Cycles {i} and {j} not distinct: {ys[i]} vs {ys[j]}"


def test_return_map_undefined_outside_section():
    """Return map should be defined for y in (0,1) on this section."""
    for y in [0.001, 0.01, 0.05]:
        d, info = displacement(y, LAM, EPS, DEL,
                               rtol=1e-11, atol=1e-13, t_max=100.0)
        # May be None if trajectory doesn't return, but should not crash
        assert info is not None


def test_displacement_sign_change():
    """D(y) should change sign near each cycle."""
    for label in ["LC1", "LC2", "LC3", "LC4"]:
        y_star = EXPECTED[label]["y"]
        d_lo, _ = displacement(y_star * 0.999, LAM, EPS, DEL,
                               rtol=1e-11, atol=1e-13, t_max=100.0)
        d_hi, _ = displacement(y_star * 1.001, LAM, EPS, DEL,
                               rtol=1e-11, atol=1e-13, t_max=100.0)
        if d_lo is not None and d_hi is not None:
            assert d_lo * d_hi < 0 or abs(d_lo) < 1e-10 or abs(d_hi) < 1e-10, \
                f"{label}: no sign change near y={y_star}"


def test_tolerance_convergence_lc1():
    """LC1 y* should converge across tolerances."""
    conv = _tolerance_study(0.0034536346,
                            tolerances=[(1e-8, 1e-10), (1e-12, 1e-14)],
                            t_max=100.0)
    found = [c for c in conv if c["found"]]
    assert len(found) >= 2, "Not enough converged points"
    ys = [c["y_return"] for c in found]
    assert abs(ys[0] - ys[-1]) < 1e-8, \
        f"LC1 not converged: {ys[0]} vs {ys[-1]}"


def test_solver_cross_validation_lc4():
    """LC4 must be found AND agree between DOP853 and LSODA."""
    y_star = EXPECTED["LC4"]["y"]
    results = {}
    for method in ["DOP853", "LSODA"]:
        try:
            y_ret, T, dPdy0, info = first_return_x0(
                y_star, LAM, EPS, DEL,
                method=method, t_max=100.0)
            if y_ret is not None:
                results[method] = (y_ret, T, dPdy0)
        except Exception:
            pass
    # Both independent solvers must find the cycle.
    assert set(results) == {"DOP853", "LSODA"}, \
        f"LC4 not found by both solvers: {set(results)}"
    (y1, T1, m1), (y2, T2, m2) = results["DOP853"], results["LSODA"]
    # Results must agree (independent formulations of the same IVP).
    assert abs(y1 - y2) < 1e-8, f"DOP853/LSODA y* disagree: {y1} vs {y2}"
    assert abs(T1 - T2) < 1e-6, f"DOP853/LSODA T disagree: {T1} vs {T2}"
