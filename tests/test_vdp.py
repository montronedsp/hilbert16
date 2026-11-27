# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Tests for Milestone 1: Van der Pol limit cycle via Poincare return map.

Asserts:
  - the mu = 1 period matches the literature value T ~ 6.6632868593,
  - the fixed point is orbitally stable (|P'(r*)| < 1) via the variational
    equation multiplier.
"""
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from van_der_pol_return_map import (
    find_fixed_point,
    first_return,
    multiplier_variational,
)


def test_mu1_period_matches_literature():
    r_star, T = find_fixed_point(1.0)
    assert abs(T - 6.6632868593) < 1e-9, f"period {T} not ~6.6632868593"
    assert abs(r_star - 2.0086198609) < 1e-9, f"r* {r_star} not ~2.0086198609"


def test_mu1_cycle_is_stable():
    r_star, _ = find_fixed_point(1.0)
    lam = multiplier_variational(r_star, 1.0)
    assert abs(lam) < 1.0, f"multiplier {lam} not < 1 (unstable)"


def test_return_map_fixed_point_consistency():
    """P(r*) == r* to within tolerance (integrator accuracy)."""
    r_star, _ = find_fixed_point(1.0)
    p, _ = first_return(r_star, 1.0)
    assert abs(p - r_star) < 1e-9, f"P(r*)={p} != r*={r_star}"


def test_sweep_all_stable():
    for mu in [0.05, 0.1, 0.5, 1.0, 2.0]:
        r_star, _ = find_fixed_point(mu)
        lam = multiplier_variational(r_star, mu)
        assert abs(lam) < 1.0, f"mu={mu}: multiplier {lam} not < 1"
