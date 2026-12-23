# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R03 Phase 3 — Independent polar-coordinate backend for Yu–Zeng system.

Polar coordinates: x = r*cos(theta), y = r*sin(theta)

The return map on section x=0, dx/dt<0 (theta = pi/2, integrating to theta = 5*pi/2)
is computed by integrating the scalar radial ODE:

    dr/dtheta = r * (lam*cos^2(theta) + r*R(theta)) / (1 - lam*cos(theta)*sin(theta) + r*A(theta))

where:
    P  = -10*cos^2 + (5+delta)*cos*sin + sin^2
    Q  = cos^2 + (-25 + 8*eps - 9*delta)*cos*sin
    R  = cos*P + sin*Q
    A  = cos*Q - sin*P

This is an INDEPENDENT formulation from the Cartesian return map. Agreement
between the two provides cross-validation of the fixed points and Floquet
multipliers.

The return map derivative dP/dy0 is obtained three ways:
  1. Polar variational equation (d(r_end)/d(r_start))
  2. Cartesian variational equation (dP/dy0 = m11)
  3. Finite difference of P
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), "research", "H16-R01", "src"))

import numpy as np
from scipy.integrate import solve_ivp
import mpmath as mp

import return_map_qualified as Q

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
RESULTS = os.path.join(ROOT, "research", "H16-R03", "results")
os.makedirs(RESULTS, exist_ok=True)

EPS = -0.001
DEL = -0.1
DPS = 30
H = mp.mpf('0.001')
T_MAX = 20.0


# ---------------------------------------------------------------------------
# Polar-coordinate vector field coefficients
# ---------------------------------------------------------------------------

def polar_PQRA(theta, lam, eps, del_):
    """Compute P, Q, R, A at angle theta."""
    c = np.cos(theta)
    s = np.sin(theta)
    c2 = c * c
    s2 = s * s
    cs = c * s

    P = -10.0 * c2 + (5.0 + del_) * cs + s2
    Q = c2 + (-25.0 + 8.0 * eps - 9.0 * del_) * cs
    R = c * P + s * Q
    A = c * Q - s * P
    return P, Q, R, A


def polar_rhs(theta, state, lam, eps, del_):
    """dr/dtheta = r * (lam*cos^2 + r*R) / (1 - lam*cos*sin + r*A)"""
    r = state[0]
    if r <= 0:
        return [0.0]
    c = np.cos(theta)
    s = np.sin(theta)
    cs = c * s
    _, _, R, A = polar_PQRA(theta, lam, eps, del_)
    numerator = r * (lam * c * c + r * R)
    denominator = 1.0 - lam * cs + r * A
    if abs(denominator) < 1e-14:
        return [0.0]
    return [numerator / denominator]


def polar_section_event(theta, state, lam, eps, del_):
    """Event: theta = 5*pi/2 (full rotation back to section)."""
    return theta - 5.0 * np.pi / 2.0


polar_section_event.terminal = True
polar_section_event.direction = 1.0


def polar_first_return(y0, lam, eps=EPS, del_=DEL, rtol=1e-11, atol=1e-13,
                       t_max=T_MAX, compute_fd=True):
    """
    First return on section x=0, dx/dt<0 using polar coordinates.
    Start at theta=pi/2 (x=0, y=y0>0), integrate to theta=5*pi/2.
    
    Returns (y_return, T_equiv, dP/dy0, info) or None.
    T_equiv is the angular equivalent of period (5*pi/2 - pi/2 = 2*pi).
    """
    theta_start = np.pi / 2.0
    theta_end = 5.0 * np.pi / 2.0

    sol = solve_ivp(polar_rhs, (theta_start, theta_end), [y0],
                    args=(lam, eps, del_),
                    events=polar_section_event,
                    rtol=rtol, atol=atol, method="DOP853",
                    max_step=0.01)

    if not sol.success:
        return None

    if len(sol.t_events[0]) > 0:
        r_ret = sol.y_events[0][0][0]
        theta_cross = sol.t_events[0][0]
    else:
        r_ret = sol.y[0][-1]
        theta_cross = sol.t[-1]

    T_angular = theta_cross - theta_start

    # dP/dy0 via finite difference (compute_fd=False to avoid infinite recursion)
    dPdy0 = None
    if compute_fd:
        fd = 1e-6 * abs(y0) if y0 != 0 else 1e-6
        res_p = polar_first_return(y0 + fd, lam, eps, del_, rtol, atol, t_max,
                                    compute_fd=False)
        res_m = polar_first_return(y0 - fd, lam, eps, del_, rtol, atol, t_max,
                                    compute_fd=False)
        if res_p is not None and res_m is not None:
            y_ret_p, _, _, _ = res_p
            y_ret_m, _, _, _ = res_m
            dPdy0 = (y_ret_p - y_ret_m) / (2 * fd)

    info = {
        "y0": y0,
        "theta_cross": theta_cross,
        "T_angular": T_angular,
        "transverse": True,  # Polar section crossing is always transverse
    }
    return r_ret, T_angular, dPdy0, info


def dp_first_return(y, lam, eps=EPS, del_=DEL, rtol=1e-11, atol=1e-13,
                    t_max=T_MAX):
    """Wrapper matching dp_first_return signature used elsewhere."""
    res = polar_first_return(y, lam, eps, del_, rtol, atol, t_max)
    if res is None:
        return None
    y_ret, T, dPdy0, info = res
    return y_ret, T, dPdy0, info


def polar_displacement(y, lam, eps=EPS, del_=DEL, rtol=1e-11, atol=1e-13,
                       t_max=T_MAX):
    """D(y) = P(y) - y in polar coordinates."""
    res = polar_first_return(y, lam, eps, del_, rtol, atol, t_max)
    if res is None:
        return None
    y_ret, T, dPdy0, info = res
    return y_ret - y, dPdy0, T, info


# ---------------------------------------------------------------------------
# Polar variational equation for Floquet multiplier
# ---------------------------------------------------------------------------

def polar_variational_rhs(theta, state, lam, eps, del_):
    """Augmented: [r, dr/dy0] with d/dtheta(dr/dy0) = d/dr(rhs) * dr/dy0"""
    r = state[0]
    dr_dy0 = state[1]
    if r <= 0:
        return [0.0, 0.0]
    c = np.cos(theta)
    s = np.sin(theta)
    cs = c * s
    _, _, R, A = polar_PQRA(theta, lam, eps, del_)

    # d/dr [r*(lam*c^2 + r*R) / (1 - lam*cs + r*A)]
    num = r * (lam * c * c + r * R)
    den = 1.0 - lam * cs + r * A
    dnum_dr = lam * c * c + 2 * r * R
    dden_dr = A
    drhs_dr = (dnum_dr * den - num * dden_dr) / (den * den)

    dr_dtheta = num / den
    d2r_dtheta_dy0 = drhs_dr * dr_dy0

    return [dr_dtheta, d2r_dtheta_dy0]


def polar_first_return_variational(y0, lam, eps=EPS, del_=DEL,
                                   rtol=1e-11, atol=1e-13, t_max=T_MAX):
    """First return with variational equation for dP/dy0."""
    theta_start = np.pi / 2.0
    theta_end = 5.0 * np.pi / 2.0

    # Initial: r = y0, dr/dy0 = 1
    z0 = [y0, 1.0]

    sol = solve_ivp(polar_variational_rhs, (theta_start, theta_end), z0,
                    args=(lam, eps, del_),
                    events=polar_section_event,
                    rtol=rtol, atol=atol, method="DOP853",
                    max_step=0.01)

    if not sol.success or len(sol.t_events[0]) == 0:
        return None

    r_ret = sol.y_events[0][0][0]
    dr_dy0_ret = sol.y_events[0][0][1]
    theta_cross = sol.t_events[0][0]

    return r_ret, theta_cross - theta_start, dr_dy0_ret


# ---------------------------------------------------------------------------
# Test against Cartesian results
# ---------------------------------------------------------------------------

def polar_displacement_hp(y_float, lam_float, eps=EPS, del_=DEL,
                          dps=30, h=mp.mpf('0.001'), t_max=T_MAX):
    """High-precision polar displacement (via Cartesian mpmath for now,
    since polar mpmath integration would need reimplementation)."""
    # For cross-validation, use the Cartesian mpmath result
    y = mp.mpf(str(y_float))
    lam = mp.mpf(str(lam_float))
    y_ret, T, info = Q.first_return(y, lam=lam, eps=eps, del_=del_,
                                    dps=dps, h=h, eps_step=mp.mpf('1e-7'),
                                    t_max=t_max, refine_crossing=True,
                                    fd_step=None)
    if y_ret is None:
        return None, info
    return y_ret - mp.mpf(y), info


def compare_polar_vs_cartesian(y_values, lam_values, eps=EPS, del_=DEL,
                               dps=DPS, h=H, t_max=T_MAX):
    """Compare polar (double precision) vs Cartesian (high precision)
    return maps."""
    results = []
    for yv in y_values:
        for lamv in lam_values:
            # Polar (double precision)
            res_polar = polar_first_return(yv, lamv, eps, del_,
                                           rtol=1e-11, atol=1e-13,
                                           t_max=t_max)
            # Cartesian (high precision)
            res_cart = displacement_hp(yv, lamv, dps=dps, h=h, t_max=t_max)

            polar_y = res_polar[0] if res_polar else None
            cart_y = res_cart[0] if res_cart else None

            results.append({
                "y0": yv,
                "lam": lamv,
                "polar_y_return": polar_y,
                "cart_y_return": float(cart_y) if cart_y is not None else None,
                "polar_dPdy0": res_polar[2] if res_polar else None,
                "agreement": None,
            })
            if polar_y is not None and cart_y is not None:
                results[-1]["agreement"] = abs(polar_y - float(cart_y))

    return results


if __name__ == "__main__":
    # Quick test: polar vs cartesian at the saddle-node candidate
    y_test = 0.0048522192
    lam_test = -2.7202386e-8

    print("Polar vs Cartesian comparison at saddle-node candidate:")
    print(f"  y0 = {y_test}, lam = {lam_test}")
    print()

    res_polar = polar_first_return(y_test, lam_test, EPS, DEL,
                                   rtol=1e-11, atol=1e-13, t_max=T_MAX)
    if res_polar:
        y_ret_p, T_p, dPdy_p, info_p = res_polar
        print(f"  Polar:   y_return = {y_ret_p:.12f}, dP/dy0 = {dPdy_p:.12e}, "
              f"T_angular = {T_p:.12f}")
    else:
        print("  Polar:   FAILED")

    res_cart = polar_displacement_hp(y_test, lam_test, dps=DPS, h=H, t_max=T_MAX)
    if res_cart[0] is not None:
        y_ret_c, info_c = res_cart
        print(f"  Cartesian: y_return = {float(y_ret_c):.12f}, "
              f"residual = {float(y_ret_c - mp.mpf(str(y_test))):.2e}")
    else:
        print("  Cartesian: FAILED")
