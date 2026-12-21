# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Tests for M06.05 — Arbitrary-precision backend (mpmath).

Verifies that the mpmath arbitrary-precision reproduction of the Yu–Zeng
four-cycle return map reproduces the double-precision fixed points (from
src/yuzeng_return_map.py) at higher precision, i.e. the double-precision
values are not floating-point artifacts.

With the fixed-step RK4 integrator (h = 0.001) the integration-error floor is
~1e-9..1e-8, so residuals at the double-precision fixed points are small but
not zero; the test threshold reflects that.
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import mpmath as mp

import return_map_arb as A

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _double_values():
    with open(os.path.join(ROOT, "results", "yuzeng_four_cycle.json")) as f:
        data = json.load(f)
    return {k: mp.mpf(str(v["y_star"])) for k, v in data["results"].items()
            if v is not None}


def test_arb_reproduces_double_fixed_points_at_dps30():
    """At dps=30, P(y*_double) - y*_double is small (~1e-8) for every cycle."""
    ys = _double_values()
    assert len(ys) == 4, ys
    for label, ystar in ys.items():
        d = A.displacement_arb(ystar, dps=30)
        assert d is not None, f"return map undefined at {label}"
        assert abs(d) < mp.mpf('1e-6'), \
            f"{label}: residual {mp.nstr(d, 6)} too large at dps=30"


def test_arb_precision_stable_dps30_vs_dps35():
    """Residuals at dps=30 and dps=35 agree (both at the integration floor)."""
    ys = _double_values()
    for label in ["LC1", "LC2"]:
        ystar = ys[label]
        d30 = A.displacement_arb(ystar, dps=30)
        d35 = A.displacement_arb(ystar, dps=35)
        assert d30 is not None and d35 is not None
        # Both residuals sit at the integration floor (~1e-9..1e-8) and agree
        # with each other; neither is an O(1) floating-point artifact.
        assert abs(d30) < mp.mpf('1e-6'), label
        assert abs(d35) < mp.mpf('1e-6'), label
        assert abs(d30 - d35) < mp.mpf('1e-6'), label
