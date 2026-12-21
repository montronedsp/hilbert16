# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
M06.06 — Validated integration proof of concept.

Interval-arithmetic enclosure integrator for the Yu–Zeng system, built on
mpmath.iv (interval arithmetic). Provides a rigorous (if conservative)
enclosure of the flow over short time intervals.

Status / honesty:
  * CAPD / MPFR-based validated integrators are NOT available in this
    environment (no CAPD headers/libs, no Python MPFR binding), so this is a
    proof of concept only.
  * The step below is a first-order interval Taylor step with a Jacobian
      remainder. It yields a mathematically rigorous enclosure *provided the
      trajectory stays inside the input box during the step* (the standard
      wrapping-effect caveat). It is NOT a full validated integrator.
  * Consequently this does NOT certify the four cycles; it measures enclosure
      growth and documents exactly what is missing for M06.07 (see
      certification/interval_certification_attempt.py).

Yu–Zeng system (eq. 13, corrected parameters):
    x' = lam*x - y - 10 x^2 + (5 + delta) x y + y^2
    y' = x + x^2 + (-25 + 8 eps - 9 delta) x y
"""
import mpmath as mp
from mpmath import iv

# Exact parameters (Yu–Zeng 2020, eq. 13, verified from primary source PDF)
LAM = iv.mpf('-0.00000002')   # -2 / 10^8
EPS = iv.mpf('-0.001')        # -1 / 1000
DEL = iv.mpf('-0.1')          # -1 / 10

TEN = iv.mpf(10)
FIVE = iv.mpf(5)
M25 = iv.mpf(-25)
M9 = iv.mpf(-9)


def f_iv(x, y):
    """Interval enclosure of the vector field over the box (x, y)."""
    return [
        LAM * x - y - TEN * x * x + (FIVE + DEL) * x * y + y * y,
        x + x * x + (M25 + 8 * EPS + M9 * DEL) * x * y,
    ]


def jac_iv(x, y):
    """Interval enclosure of the Jacobian over the box (x, y)."""
    return [
        [LAM - TEN * 2 * x + (FIVE + DEL) * y,
         -IV_ONE + (FIVE + DEL) * x + TWO * y],
        [ONE + TWO * x + (M25 + 8 * EPS + M9 * DEL) * y,
         (M25 + 8 * EPS + M9 * DEL) * x],
    ]


ONE = iv.mpf(1)
TWO = iv.mpf(2)
IV_ONE = ONE


def _iv_matvec(J, v):
    """Interval matrix-vector product J (2x2 of iv.mpf) times v (2-vector)."""
    return [
        J[0][0] * v[0] + J[0][1] * v[1],
        J[1][0] * v[0] + J[1][1] * v[1],
    ]


def step_iv(X, h):
    """
    One rigorous first-order interval Taylor step.

    X = (iv_x, iv_y) enclosure of the state at time t. Returns an enclosure of
    the state at time t + h:

        X_{n+1} ⊆ X_n + h * f(X_n) + (h^2/2) * J(X_n) * f(X_n)

    The remainder term J(X_n)*f(X_n) encloses f'(z) f(z) for z in X_n.
    Rigorous provided the trajectory remains inside X_n during the step.
    """
    h = iv.mpf(h)
    fx, fy = f_iv(X[0], X[1])
    J = jac_iv(X[0], X[1])
    Mx, My = _iv_matvec(J, (fx, fy))
    h2 = h * h / 2
    return [
        X[0] + h * fx + h2 * Mx,
        X[1] + h * fy + h2 * My,
    ]


def flow_iv(y0, T, h=None):
    """
    Enclose the flow from section point (0, y0) over time [0, T].

    Returns the final enclosure (iv_x, iv_y) and the list of intermediate
    enclosures (for growth measurement). h defaults to T/200.
    """
    mp.dps = 30
    iv.dps = 30
    if h is None:
        h = T / 200
    h = iv.mpf(h)
    X = [iv.mpf(0), iv.mpf(y0)]
    enclosures = [(iv.mpf(0), X[0], X[1])]
    t = iv.mpf(0)
    T = iv.mpf(T)
    while t < T:
        h_step = min(h, T - t)
        X = step_iv(X, h_step)
        t = t + h_step
        enclosures.append((t, X[0], X[1]))
    return X, enclosures


def enclosure_width(X):
    """Sum of widths of the two components."""
    return (X[0].b - X[0].a) + (X[1].b - X[1].a)


def growth_demo(y0=mp.mpf('0.0058772'), T=mp.mpf('6.28'), h=mp.mpf('0.01')):
    """
    Measure enclosure-width growth over one period of LC2.

    Prints the width at t=0 and at t=T, illustrating how quickly a naive
    first-order interval step blows up (wrapping effect) — hence why M06.07
    cannot certify the four cycles with this machinery alone.
    """
    X0 = [iv.mpf(0), iv.mpf(y0)]
    w0 = enclosure_width(X0)
    XT, enc = flow_iv(y0, T, h)
    wT = enclosure_width(XT)
    print("M06.06 enclosure-growth demo (LC2, one period T ~", mp.nstr(T, 6), ")")
    print("  width at t=0 :", mp.nstr(w0, 6))
    print("  width at t=T :", mp.nstr(wT, 6))
    print("  growth factor:", mp.nstr(wT / w0, 6) if w0 > 0 else "n/a")
    print("  final x enclosure:", iv.nstr(XT[0], 6))
    print("  final y enclosure:", iv.nstr(XT[1], 6))
    print("  Conclusion: width grows by orders of magnitude over one period;")
    print("              a naive first-order interval step cannot certify the")
    print("              four cycles (need CAPD/Taylor models + higher order).")
    return w0, wT, enc


if __name__ == "__main__":
    growth_demo()
