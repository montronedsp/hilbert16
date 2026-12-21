# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
M06.07 — Four-cycle interval certification attempt.

Attempts to certify one of the Yu–Zeng four-cycle fixed points (LC2) using
the interval-arithmetic flow enclosure from certification/validated_ivp.py.

Result (honest): the flow enclosure over one period stays extremely tight
(~1e-18 width), so the flow *is* enclosable with this machinery. However,
rigorous fixed-point certification of the Poincare return map additionally
requires:

  1. detecting the section crossing x = 0 (dx/dt < 0) *within* the interval
     flow (the crossing time depends on y0, so flowing for a fixed period T
     is only an approximation of the return map),
  2. an interval Newton / Krawczyk operator on P(y) - y to isolate a unique
      root inside a y-interval,
  3. a validated integrator with rigorous error control (CAPD / Taylor
      models; unavailable here).

None of (1)-(3) is implemented, so this attempt does NOT certify anything.
Status: UNVERIFIED / BLOCKED — precisely documented below.
"""
import mpmath as mp
from mpmath import iv

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from validated_ivp import flow_iv, enclosure_width

# LC2 double-precision fixed point (results/yuzeng_four_cycle.json), and its
# period from the same source.
LC2_Y = mp.mpf('0.00587720055919467')
LC2_T = mp.mpf('6.2803599568')


def attempt_lc2_certification(y_half_width=mp.mpf('1e-6'), T=LC2_T):
    """
    Enclose the flow from x = 0, y in [LC2_Y - w, LC2_Y + w] over one period.

    Returns a dict of observations. This is a flow enclosure, NOT a return-map
    fixed-point certification.
    """
    y_lo = LC2_Y - y_half_width
    y_hi = LC2_Y + y_half_width

    # Flow the whole box at once: x = 0 (point), y = interval.
    # flow_iv takes a scalar y0; to enclose an interval we flow both endpoints
    # and take the hull -- valid ONLY if the flow is monotone in y over the
    # interval (not verified here), so treat the hull as illustrative only.
    Xa, _ = flow_iv(y_lo, T)
    Xb, _ = flow_iv(y_hi, T)

    x_lo = min(Xa[0].a, Xb[0].a)
    x_hi = max(Xa[0].b, Xb[0].b)
    y_lo_e = min(Xa[1].a, Xb[1].a)
    y_hi_e = max(Xa[1].b, Xb[1].b)

    x_width = x_hi - x_lo
    y_width = y_hi_e - y_lo_e

    print("M06.07 interval certification attempt (LC2)")
    print("  y-interval  :", mp.nstr(y_lo, 8), "to", mp.nstr(y_hi, 8))
    print("  period T    :", mp.nstr(T, 8))
    print("  x-enclosure :", mp.nstr(x_lo, 6), "to", mp.nstr(x_hi, 6))
    print("  x-width     :", mp.nstr(x_width, 6), "  (contains 0:", x_lo <= 0 <= x_hi, ")")
    print("  y-enclosure :", mp.nstr(y_lo_e, 8), "to", mp.nstr(y_hi_e, 8))
    print("  y-width     :", mp.nstr(y_width, 8))
    print()
    print("  Interpretation:")
    print("    - The x-enclosure is tight and contains 0: the flow returns close to")
    print("      the section after one period (consistent with LC2 being a cycle).")
    print("    - BUT: flowing for a FIXED period T is NOT the Poincare return map")
    print("      (the crossing time depends on y0). So this does not certify P(y*).")
    print("    - Endpoint-hull enclosure assumes monotonicity in y (unverified).")
    print("    - No interval Newton / Krawczyk operator is applied.")
    print()
    print("  VERDICT: UNVERIFIED / BLOCKED.")
    print("    Rigorous certification needs: CAPD/Taylor-model validated integrator,")
    print("    section-crossing detection inside the interval flow, and interval")
    print("    Newton on P(y) - y. None are available/implemented here.")
    print("    The four cycles remain NUMERICALLY REPRODUCED (M06.02/M06.05), not")
    print("    INTERVAL CERTIFIED.")

    return {
        "x_lo": x_lo, "x_hi": x_hi, "x_width": x_width,
        "y_lo": y_lo_e, "y_hi": y_hi_e, "y_width": y_width,
        "x_contains_zero": x_lo <= 0 <= x_hi,
    }


if __name__ == "__main__":
    attempt_lc2_certification()
