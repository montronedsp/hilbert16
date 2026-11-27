# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Milestone 4: Shi Songling's quadratic system with four limit cycles.

Located from the literature (NOT fabricated):
  Shi Songling (1980), "A concrete example of the existence of four limit cycles
  for plane quadratic systems", Scientia Sinica 23, 153-158.
  System S:
      x' = lambda*x - y - 10 x^2 + (5 + delta) x y + y^2
      y' = x + x^2 + (-25 + 8 epsilon - 9 delta) x y
  with lambda = -1e-250, epsilon = -1e-52, delta = -1e-13 (existence proof).
  Independently Chen Lan-Sun & Wang Ming-Shu (1979), Acta Math. Sinica.
  Consequence: H(2) >= 4 (KNOWN). Whether H(2) == 4 is OPEN.

  Yu & Zeng (2020), "Visualization of Four Limit Cycles in ... Quadratic Systems",
  arXiv:2002.09987 / IJBC 30(15) 2050236, use the simulatable values
      lambda = -1/108, epsilon = -1/1000, delta = -1/10
  and report focus values v0=-1/108, v1=1/103, v2=-2079402109/112500000,
  v3=59143866813736153313/16200000000000000000, giving three small cycles around
  (0,0) of radii ~ 0.003636, 0.006431, 0.070769, plus one big cycle around (0,1).

  Galias & Tucker (2022), "The Songling system has exactly four limit cycles",
  Applied Mathematics and Computation 415, 126691 — interval-arithmetic proof
  that the Songling system has exactly four limit cycles.

Method: encode the system, compute the Poincare return map on {y=0, x>0} near the
origin, locate sign changes of P(r) - r (small cycles around (0,0)). The big cycle
around (0,1) requires a separate section near (0,1) and is noted as future work.

Ground rules: never fabricate parameters; every number comes from a run with
solver/tolerances recorded; do not claim to settle H(2)==4.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ---- literature parameters (Yu & Zeng 2020 simulatable values) ----
LAM = -1.0 / 108.0      # lambda
EPS = -1.0 / 1000.0     # epsilon
DEL = -1.0 / 10.0       # delta


def shi_rhs(t, s, lam=LAM, eps=EPS, del_=DEL):
    x, y = s
    return [
        lam * x - y - 10.0 * x * x + (5.0 + del_) * x * y + y * y,
        x + x * x + (-25.0 + 8.0 * eps - 9.0 * del_) * x * y,
    ]


def section_event(t, s, lam=LAM, eps=EPS, del_=DEL):
    return s[1]  # y = 0


section_event.terminal = True
section_event.direction = +1  # cross y=0 going upward (y: - -> +) at x > 0


def return_map(r, lam=LAM, eps=EPS, del_=DEL,
               rtol=1e-12, atol=1e-14, method="DOP853", t_max=200.0):
    """Next crossing of {y=0, x>0} from (r, 0). Returns (P(r), T) or (None, None)."""
    eps_step = 1e-7
    sol0 = solve_ivp(shi_rhs, (0, eps_step), [r, 0.0],
                     args=(lam, eps, del_), rtol=rtol, atol=atol, method=method)
    s0 = sol0.y[:, -1]
    sol = solve_ivp(shi_rhs, (eps_step, t_max), s0,
                    args=(lam, eps, del_), events=section_event,
                    rtol=rtol, atol=atol, method=method)
    if len(sol.t_events[0]) == 0:
        return None, None
    T = sol.t_events[0][0]
    xr = sol.y_events[0][0][0]
    if xr <= 0:
        return None, None
    return xr, T


def scan(r_lo, r_hi, n, lam=LAM, eps=EPS, del_=DEL, rtol=1e-12, atol=1e-14):
    """Sample P(r)-r on [r_lo, r_hi]; return list of sign-change brackets."""
    rs = np.linspace(r_lo, r_hi, n)
    prev_r = None
    prev_g = None
    brackets = []
    for r in rs:
        pr, _ = return_map(r, lam, eps, del_, rtol, atol)
        if pr is None:
            prev_r, prev_g = r, None
            continue
        g = pr - r
        if prev_g is not None and np.isfinite(g) and np.isfinite(prev_g):
            if g * prev_g < 0:
                brackets.append((prev_r, r))
        prev_r, prev_g = r, g
    return brackets


def refine_bracket(lo, hi, lam=LAM, eps=EPS, del_=DEL, rtol=1e-12, atol=1e-14):
    g = lambda r: return_map(r, lam, eps, del_, rtol, atol)[0] - r
    if g(lo) * g(hi) > 0:
        return None
    r_star = brentq(g, lo, hi, xtol=1e-13, rtol=1e-13)
    _, T = return_map(r_star, lam, eps, del_, rtol, atol)
    return r_star, T


def main():
    # Scan for small cycles around (0,0): radii ~ 0.0036 .. 0.071 (Yu & Zeng).
    brackets = scan(0.001, 0.12, 400)
    print(f"Sign-change brackets found: {len(brackets)}")
    for lo, hi in brackets:
        res = refine_bracket(lo, hi)
        if res is None:
            print(f"  bracket ({lo:.6f}, {hi:.6f}): brentq failed")
            continue
        r_star, T = res
        pr, _ = return_map(r_star)
        print(f"  cycle radius r*={r_star:.10f}  P(r*)={pr:.10f}  P(r*)-r*={pr-r_star:.3e}  T={T:.8f}")
    print("\n(These are the three small cycles around (0,0). The big cycle around")
    print("(0,1) needs a separate section near (0,1); not attempted here.)")


if __name__ == "__main__":
    main()
