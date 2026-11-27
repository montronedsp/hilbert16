# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Tests for Milestone 2: Lienard Hopf bifurcation.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from lienard_hopf import find_cycle, amplitude_vs_mu, fit_amplitude_scaling


def test_no_cycle_for_mu_negative():
    """For mu < 0 the origin is stable and no limit cycle exists."""
    for mu in [-0.5, -0.2, -0.1]:
        res = find_cycle(mu)
        assert res is None, f"unexpected cycle at mu={mu}: {res}"


def test_cycle_exists_for_mu_positive():
    """For mu > 0 a stable limit cycle exists (supercritical Hopf)."""
    for mu in [0.05, 0.1, 0.2, 0.5, 1.0]:
        res = find_cycle(mu)
        assert res is not None, f"no cycle found at mu={mu}"
        r_star, T, dPdr = res
        assert abs(dPdr) < 1.0, f"cycle unstable at mu={mu}: mult={dPdr}"
        assert r_star > 0


def test_amplitude_scaling_slope_near_half():
    """Amplitude vs mu should scale as sqrt(mu): log-log slope ~ 0.5."""
    rows = amplitude_vs_mu([0.02, 0.05, 0.1, 0.2, 0.5])
    fit = fit_amplitude_scaling(rows)
    assert fit is not None
    assert abs(fit["slope"] - 0.5) < 0.08, f"slope {fit['slope']} not ~0.5"


def test_tolerance_convergence_mu02():
    """Amplitude at mu=0.2 should be stable across tolerances."""
    res_loose = find_cycle(0.2, rtol=1e-8, atol=1e-10)
    res_tight = find_cycle(0.2, rtol=1e-12, atol=1e-14)
    assert res_loose is not None and res_tight is not None
    assert abs(res_loose[0] - res_tight[0]) < 1e-6
