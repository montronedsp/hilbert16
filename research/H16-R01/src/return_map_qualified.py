# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R01 — Research-grade Poincare return map for the Yu–Zeng (2020) system.

System S (Yu–Zeng 2020, eq. 13, corrected parameters, verified from primary
source):
    x' = lam * x - y - 10 x^2 + (5 + delta) x y + y^2
    y' = x + x^2 + (-25 + 8 eps - 9 delta) x y
Section: x = 0, 0 < y < 1, crossing dx/dt < 0.

This module corrects the weaknesses audited in Phase 1 of H16-R01:
  1. Parameters are created as mpmath constants at the *requested* working
     precision (not import-time defaults), so higher dps is meaningful.
  2. The variational equation and the divergence integral are integrated from
     t = 0 on the section (pure mpmath RK4 driver), so the initial
     section-departure step is included in the fundamental matrix and the
     period is the full time on the section.
  3. Section crossings are refined by bisection re-integration, not linear
     interpolation.
  4. Root conditioning is reported: |P(y) - y| = r implies root uncertainty
     ~ r / |rho - 1| for multiplier rho.
  5. Floquet multiplier is obtained three independent ways (variational,
     divergence/Liouville, finite-difference).
  6. Sign-change brackets are accepted only when the return map is defined at
     both endpoints.

This is NUMERICAL software: it reports estimated error and conditioning, but
does not provide rigorous interval bounds (CAPD/MPFR validated integration is
unavailable in this environment).
"""
import json
import os

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)

# ---------------------------------------------------------------------------
# Exact parameters (Yu–Zeng 2020, eq. 13, verified from primary source PDF)
# Stored as decimal strings; mpmath constants created lazily at the working
# precision via parameters(dps).
# ---------------------------------------------------------------------------

PARAM_STRS = {
    "lam": "-0.00000002",   # -2 / 10^8
    "eps": "-0.001",        # -1 / 1000
    "del": "-0.1",          # -1 / 10
}

_param_cache = {}


def parameters(dps):
    """Return (LAM, EPS, DEL) as mpmath constants at precision dps."""
    dps = int(dps)
    if dps in _param_cache:
        return _param_cache[dps]
    with mp.workdps(dps):
        LAM = mp.mpf(PARAM_STRS["lam"])
        EPS = mp.mpf(PARAM_STRS["eps"])
        DEL = mp.mpf(PARAM_STRS["del"])
    _param_cache[dps] = (LAM, EPS, DEL)
    return _param_cache[dps]


# ---------------------------------------------------------------------------
# Vector field, Jacobian and divergence
# ---------------------------------------------------------------------------

def rhs_factory(lam, eps, del_):
    """Vector-field RHS using the *passed* parameters (mpmath at dps)."""
    TEN = mp.mpf(10)
    FIVE = mp.mpf(5)
    M25 = mp.mpf(-25)
    M9 = mp.mpf(-9)

    def rhs(t, s):
        x, y = s
        return [lam * x - y - TEN * x * x + (FIVE + del_) * x * y + y * y,
                x + x * x + (M25 + 8 * eps - 9 * del_) * x * y]
    return rhs


def aug_rhs_factory(lam, eps, del_):
    """Augmented RHS: [x, y, m00, m01, m10, m11, g].

    dM/dt = A M   (fundamental matrix, M(0) = I)
    dg/dt = div f   (g(0) = 0; g(T) = int_0^T div f dt)
    """
    TEN = mp.mpf(10)
    FIVE = mp.mpf(5)
    M25 = mp.mpf(-25)
    M9 = mp.mpf(-9)
    ONE = mp.mpf(1)
    TWO = mp.mpf(2)

    def aug_rhs(t, z):
        x, y = z[0], z[1]
        m00, m01, m10, m11 = z[2], z[3], z[4], z[5]
        g = z[6]
        a00 = lam - TWO * TEN * x + (FIVE + del_) * y
        a01 = -ONE + (FIVE + del_) * x + TWO * y
        a10 = ONE + TWO * x + (M25 + 8 * eps - 9 * del_) * y
        a11 = (M25 + 8 * eps - 9 * del_) * x
        fx = lam * x - y - TEN * x * x + (FIVE + del_) * x * y + y * y
        fy = x + x * x + (M25 + 8 * eps - 9 * del_) * x * y
        d = (lam + (-TWO * TEN + M25 + 8 * eps - 9 * del_) * x
             + (FIVE + del_) * y)
        return [fx, fy,
                a00 * m00 + a01 * m10,
                a00 * m01 + a01 * m11,
                a10 * m00 + a11 * m10,
                a10 * m01 + a11 * m11,
                d]
    return aug_rhs


# ---------------------------------------------------------------------------
# RK4 drivers (pure mpmath)
# ---------------------------------------------------------------------------

def rk4_step(f, t, s, h):
    """One classical RK4 step (mpmath arithmetic, any dimension)."""
    k1 = f(t, s)
    y2 = [s[i] + h * k1[i] / 2 for i in range(len(s))]
    k2 = f(t + h / 2, y2)
    y3 = [s[i] + h * k2[i] / 2 for i in range(len(s))]
    k3 = f(t + h / 2, y3)
    y4 = [s[i] + h * k3[i] for i in range(len(s))]
    k4 = f(t + h, y4)
    return [s[i] + h * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6
            for i in range(len(s))]


def integrate_to(y0, dps, h, t_target, f, s0=None):
    """Integrate from (0, y0) [or s0] to t_target; return (t, state)."""
    mp.dps = int(dps)
    y0 = mp.mpf(y0)
    h = mp.mpf(h)
    t_target = mp.mpf(t_target)
    if s0 is None:
        s0 = [mp.mpf(0), y0]
    else:
        s0 = [mp.mpf(str(v)) for v in s0]
    t, s = mp.mpf(0), list(s0)
    while t < t_target:
        h_step = min(h, t_target - t)
        s = rk4_step(f, t, s, h_step)
        t += h_step
    return t, s


def integrate_from(s_at_t, t_start, dps, h, t_target, f):
    """Integrate from state s_at_t at time t_start to t_target; return (t, s).

    Used for cheap bisection refinement: each step integrates only a short
    sub-interval from a stored state, not from t = 0.
    """
    mp.dps = int(dps)
    h = mp.mpf(h)
    t_start = mp.mpf(t_start)
    t_target = mp.mpf(t_target)
    s = [mp.mpf(str(v)) for v in s_at_t]
    t = t_start
    while t < t_target:
        h_step = min(h, t_target - t)
        s = rk4_step(f, t, s, h_step)
        t += h_step
    return t, s


def integrate_aug_store(y0, dps, h, t_max, f_aug):
    """Integrate augmented system from t=0 storing the trajectory.

    Returns lists ts, xs, ys, ms (each m is [m00,m01,m10,m11]), gs.
    Starts at s0 = [0, y0, I, 0] so M,g cover [0, t] including the initial
    section-departure step (weakness 6).
    """
    mp.dps = int(dps)
    y0 = mp.mpf(y0)
    h = mp.mpf(h)
    t_max = mp.mpf(t_max)
    ZERO = mp.mpf(0); ONE = mp.mpf(1)
    s = [ZERO, y0, ONE, ZERO, ZERO, ONE, ZERO]  # x, y, M, g
    n = int(t_max / h) + 2
    ts = [mp.mpf(0)] * n
    states = [list(s)] * n
    t = mp.mpf(0)
    for i in range(n):
        ts[i] = t
        states[i] = list(s)
        if t >= t_max:
            break
        h_step = min(h, t_max - t)
        s = rk4_step(f_aug, t, s, h_step)
        t += h_step
    # trim to actual
    k = i + 1
    return ts[:k], states[:k]


# ---------------------------------------------------------------------------
# Section event: x = 0, dx/dt < 0
# ---------------------------------------------------------------------------

def section_x0_event_value(s):
    return s[0]


# ---------------------------------------------------------------------------
# First return (corrected)
# ---------------------------------------------------------------------------

def first_return(y0, lam=None, eps=None, del_=None, dps=30,
                 h=mp.mpf('0.001'), eps_step=mp.mpf('1e-7'),
                 t_max=100.0, refine_crossing=True, n_bisection=60,
                 fd_step=mp.mpf('1e-4')):
    """
    First return on section x = 0, dx/dt < 0, at mpmath precision dps.

    Returns (y_return, T, info) or (None, None, info).
    info keys: m11_var, div_mult, fd_mult, period, residual, cond_factor,
               root_uncert, transverse, xp_at_crossing, method.
    """
    mp.dps = int(dps)
    y0 = mp.mpf(y0)
    h = mp.mpf(h)
    eps_step = mp.mpf(eps_step)
    t_max = mp.mpf(t_max)
    LAM, EPS, DEL = parameters(dps)
    lam = mp.mpf(lam) if lam is not None else LAM
    eps = mp.mpf(eps) if eps is not None else EPS
    del_ = mp.mpf(del_) if del_ is not None else DEL

    ZERO = mp.mpf(0); ONE = mp.mpf(1)
    s0_aug = [ZERO, y0, ONE, ZERO, ZERO, ONE, ZERO]
    rhs = rhs_factory(lam, eps, del_)
    aug_rhs = aug_rhs_factory(lam, eps, del_)

    # Integrate augmented system from t = 0 (M = I, g = 0) so the whole flow
    # on the section, including the departure, is in M and g.
    ts, states = integrate_aug_store(y0, dps, h, t_max, aug_rhs)

    # Skip the initial section intersection: x(0)=0, and x'(0) = -y0 < 0 so
    # x goes negative immediately. Find first index past eps_step where x<0.
    start_i = 1
    while start_i < len(ts) and ts[start_i] < eps_step:
        start_i += 1
    if start_i >= len(ts):
        return None, None, {"no_data": True}

    # Scan for the first x = 0 crossing going from + to - AFTER leaving.
    x_prev = states[start_i][0]
    y_prev = states[start_i][1]
    t_prev = ts[start_i]
    cross_idx = None
    for i in range(start_i + 1, len(ts)):
        x_next = states[i][0]
        if x_prev > 0 and x_next < 0:
            cross_idx = i
            break
        x_prev, y_prev, t_prev = x_next, states[i][1], ts[i]

    if cross_idx is None:
        return None, None, {"no_crossing": True, "t_max_reached": True}

    t_lo, t_hi = ts[cross_idx - 1], ts[cross_idx]

    # Refine crossing by bisection re-integration from t=0 (weakness 3).
    if refine_crossing:
        lo, hi = t_lo, t_hi
        s_lo = list(states[cross_idx - 1])  # state at lo, x(lo) > 0
        for _ in range(n_bisection):
            tm = (lo + hi) / 2
            _, sm = integrate_from(s_lo, lo, dps, h, tm, aug_rhs)
            if sm[0] > 0:
                lo = tm
                s_lo = list(sm)
            else:
                hi = tm
        t_cross = (lo + hi) / 2
    else:
        t_cross = (t_lo + t_hi) / 2

    _, s_ret = integrate_to(y0, dps, h, t_cross, aug_rhs, s0=s0_aug)
    x_ret, y_ret = s_ret[0], s_ret[1]
    m00, m01, m10, m11 = s_ret[2], s_ret[3], s_ret[4], s_ret[5]
    gT = s_ret[6]

    T = t_cross  # full time on the section from t = 0

    # Transversality: x'(T)
    fx, _ = rhs(float(t_cross), (float(x_ret), float(y_ret)))
    xp = mp.mpf(str(fx))
    transverse = abs(xp) > mp.mpf('1e-10')

    # --- Floquet multiplier: three independent methods ---
    # (a) variational equation: dP/dy0 = m11 (y'(T) = 0 on section x=0).
    m11_var = m11

    # (b) divergence / Liouville: rho = exp(int_0^T div f dt) = exp(g(T))
    div_mult = mp.exp(gT)

    # (c) finite difference of P (base RHS only)
    fd_mult = _fd_multiplier(y0, lam, eps, del_, dps, h, eps_step,
                             t_max, fd_step)

    residual = y_ret - y0
    denom = abs(m11_var - 1)
    cond_factor = mp.mpf(1) / denom if denom > 0 else mp.inf
    root_uncert = abs(residual) * cond_factor

    info = {
        "y0": mp.nstr(y0, 12), "dps": int(dps), "h": mp.nstr(h, 8),
        "eps_step": mp.nstr(eps_step, 6), "t_max": mp.nstr(t_max, 8),
        "m11_var": mp.nstr(m11_var, 14),
        "div_mult": mp.nstr(div_mult, 14),
        "fd_mult": mp.nstr(fd_mult, 14) if fd_mult is not None else None,
        "period": mp.nstr(T, 14),
        "residual": mp.nstr(residual, 14),
        "cond_factor": mp.nstr(cond_factor, 8),
        "root_uncert": mp.nstr(root_uncert, 8),
        "transverse": bool(transverse),
        "xp_at_crossing": mp.nstr(xp, 6),
        "method": "augmented_rk4_mpmath_pure",
    }
    return y_ret, T, info


def _fd_multiplier(y0, lam, eps, del_, dps, h, eps_step, t_max, fd_step):
    """Finite-difference Floquet multiplier: (P(y0+fd)-P(y0-fd))/(2 fd).

    Uses the base return map P (no variational equation) so this is an
    independent formulation of dP/dy0. fd_step balanced between truncation
    (~fd^2) and integration-noise (~1e-12/fd) error.
    """
    if fd_step is None or fd_step <= 0:
        return None
    fd_step = mp.mpf(fd_step)
    yp = y0 + fd_step
    ym = y0 - fd_step
    if ym <= 0:
        return None
    rp, _, ip = first_return(yp, lam, eps, del_, dps=dps, h=h,
                             eps_step=eps_step, t_max=t_max,
                             refine_crossing=True, fd_step=None)
    rm, _, im = first_return(ym, lam, eps, del_, dps=dps, h=h,
                             eps_step=eps_step, t_max=t_max,
                             refine_crossing=True, fd_step=None)
    if rp is None or rm is None:
        return None
    return (rp - rm) / (2 * fd_step)


# ---------------------------------------------------------------------------
# Displacement and bracket refinement
# ---------------------------------------------------------------------------

def displacement(y0, lam=None, eps=None, del_=None, dps=30,
                 h=mp.mpf('0.001'), eps_step=mp.mpf('1e-7'), t_max=100.0):
    """D(y0) = P(y0) - y0. None if return map undefined."""
    y_ret, T, info = first_return(y0, lam, eps, del_, dps=dps, h=h,
                                  eps_step=eps_step, t_max=t_max)
    if y_ret is None:
        return None, info
    return y_ret - mp.mpf(y0), info


def scan_brackets(y_lo, y_hi, n, lam=None, eps=None, del_=None, dps=30,
                  h=mp.mpf('0.001'), eps_step=mp.mpf('1e-7'), t_max=100.0):
    """Scan D(y) on [y_lo, y_hi] for sign-change brackets.

    Weakness 7: a bracket is recorded only when D is defined (finite) at both
    endpoints; an undefined point resets the scan (no silent crossing of an
    undefined region).
    """
    step = (mp.mpf(y_hi) - mp.mpf(y_lo)) / (n - 1)
    brackets = []
    prev_y = None
    prev_d = None
    for i in range(n):
        y = mp.mpf(y_lo) + step * i
        d, _ = displacement(y, lam, eps, del_, dps=dps, h=h,
                            eps_step=eps_step, t_max=t_max)
        if d is None:
            prev_y, prev_d = y, None
            continue
        if prev_d is not None and d * prev_d < 0:
            brackets.append((prev_y, y))
        prev_y, prev_d = y, d
    return brackets


def refine_bracket(y_lo, y_hi, lam=None, eps=None, del_=None, dps=30,
                   h=mp.mpf('0.001'), eps_step=mp.mpf('1e-7'),
                   t_max=100.0, xtol=mp.mpf('1e-12'), rtol=mp.mpf('1e-12')):
    """Brent refinement of a sign-change bracket (endpoints must be defined)."""
    def g(yy):
        d, info = displacement(yy, lam, eps, del_, dps=dps, h=h,
                               eps_step=eps_step, t_max=t_max)
        if d is None:
            raise ValueError(f"Return map undefined at y={yy}")
        return d

    glo, info_lo = displacement(y_lo, lam, eps, del_, dps=dps, h=h,
                                eps_step=eps_step, t_max=t_max)
    ghi, info_hi = displacement(y_hi, lam, eps, del_, dps=dps, h=h,
                                eps_step=eps_step, t_max=t_max)
    if glo is None or ghi is None:
        return None, {"undefined_endpoint": True}
    if glo * ghi > 0:
        return None, {"no_sign_change": True}

    from scipy.optimize import brentq
    y_star = float(brentq(lambda yy: float(g(mp.mpf(str(yy)))),
                          float(y_lo), float(y_hi),
                          xtol=float(xtol), rtol=float(rtol)))
    y_star = mp.mpf(str(y_star))
    y_ret, T, info = first_return(y_star, lam, eps, del_, dps=dps, h=h,
                                  eps_step=eps_step, t_max=t_max)
    info.update({"y_lo": mp.nstr(y_lo, 12), "y_hi": mp.nstr(y_hi, 12),
                 "method": "brentq"})
    return {"y_star": y_star, "y_return": y_ret, "period": T, "info": info}, None
