# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Milestone 2: Lienard systems and the Hopf bifurcation.

System (Lienard form):
    x' = y - F(x),      y' = -x
    F(x) = x^3 / 3 - mu * x

Equilibrium at the origin. Jacobian:
    J(0,0) = [[-F'(0), 1], [-1, 0]] = [[mu, 1], [-1, 0]]
    trace = mu,  det = 1.
Hopf bifurcation at mu = 0:
    mu < 0: trace < 0  -> origin stable (sink)
    mu > 0: trace > 0  -> origin unstable (source)
    At mu = 0 a pair of complex eigenvalues crosses the imaginary axis.

For mu > 0 small, F has zeros at 0, +/-sqrt(3 mu), F(x) > 0 for
0 < x < sqrt(3 mu) and F(x) < 0 for x > sqrt(3 mu); F(x) -> +inf as
x -> +inf. By Lienard's theorem there is a UNIQUE stable limit cycle
surrounding the now-unstable origin. This is a supercritical Hopf:
a small-amplitude stable cycle is born as mu crosses 0 from below.

Near the Hopf point the cycle amplitude scales as sqrt(mu) (standard
Hopf scaling), verified numerically via the Poincare return map on the
section {y = 0, x > 0}. Returns to the positive x-axis are downward
crossings (y' = -x < 0 for x > 0), so section direction = -1.

Method:
  - Return map P(r): start at (r, 0), integrate to next downward crossing
    of {y=0, x>0}, return x. Fixed points P(r*) = r* are limit cycles.
  - Stability: multiplier P'(r*) via variational equation (|P'| < 1 stable).
  - Amplitude vs mu: fit A ~ C * sqrt(mu) for small mu > 0; log-log
    slope should be ~0.5.
  - Tolerance convergence: DOP853, rtol <= 1e-10.

References (KNOWN, cited -- classical reproduction, nothing open claimed):
  - Lienard's theorem on a unique stable limit cycle (Lienard 1928;
    see Perko, Differential Equations and Dynamical Systems, Springer).
  - Hopf bifurcation amplitude scaling ~ sqrt(parameter) (Hopf 1942;
    Guckenheimer & Holmes, Nonlinear Oscillations, Springer).
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "..", "results")
os.makedirs(RESULTS, exist_ok=True)


def lienard_rhs(t, s, mu):
    x, y = s
    F = x ** 3 / 3.0 - mu * x
    return [y - F, -x]


def section_event(t, s, mu):
    return s[1]  # y = 0


section_event.terminal = True
section_event.direction = -1  # downward crossing at x > 0 (y: + -> -)


def first_return(r, mu, rtol=1e-11, atol=1e-13, method="DOP853", t_max=200.0):
    """Next downward crossing of {y=0, x>0} from (r, 0). Returns (P(r), T)."""
    eps_step = 1e-7
    sol0 = solve_ivp(lienard_rhs, (0, eps_step), [r, 0.0],
                     args=(mu,), rtol=rtol, atol=atol, method=method)
    s0 = sol0.y[:, -1]
    sol = solve_ivp(lienard_rhs, (eps_step, t_max), s0,
                    args=(mu,), events=section_event,
                    rtol=rtol, atol=atol, method=method)
    if len(sol.t_events[0]) == 0:
        return None, None
    T = sol.t_events[0][0]
    xr = sol.y_events[0][0][0]
    if xr <= 0:
        return None, None
    return xr, T


def lienard_variational(t, z, mu):
    """Augmented [x, y, m00, m01, m10, m11]; dM/dt = A M, M(0)=I.
    A = Df = [[-F'(x), 1], [-1, 0]], F'(x) = x^2 - mu.
    At return to Sigma (y=0), P'(r) = m00 (f_1 = y = 0 on Sigma).
    """
    x, y, m00, m01, m10, m11 = z
    Fpx = x * x - mu
    return [
        y - (x ** 3 / 3.0 - mu * x),
        -x,
        -Fpx * m00 + m10,
        -Fpx * m01 + m11,
        -m00,
        -m01,
    ]


def first_return_variational(r, mu, rtol=1e-11, atol=1e-13, method="DOP853",
                             t_max=200.0):
    """Return (P(r), T, dPdr) using the variational equation."""
    eps_step = 1e-7
    sol0 = solve_ivp(lienard_rhs, (0, eps_step), [r, 0.0],
                     args=(mu,), rtol=rtol, atol=atol, method=method)
    s0 = sol0.y[:, -1]
    z0 = [s0[0], s0[1], 1.0, 0.0, 0.0, 1.0]
    sol = solve_ivp(lienard_variational, (eps_step, t_max), z0,
                    args=(mu,), events=section_event,
                    rtol=rtol, atol=atol, method=method)
    if len(sol.t_events[0]) == 0:
        return None, None, None
    T = sol.t_events[0][0]
    xr = sol.y_events[0][0][0]
    m00 = sol.y_events[0][0][2]
    if xr <= 0:
        return None, None, None
    return xr, T, m00


def find_cycle(mu, r_lo=0.01, r_hi=4.0, rtol=1e-11, atol=1e-13):
    """Find a limit-cycle radius for given mu via return-map fixed point."""
    g = lambda r: first_return(r, mu, rtol, atol)[0] - r
    glo = g(r_lo)
    ghi = g(r_hi)
    if not np.isfinite(glo) or not np.isfinite(ghi):
        return None
    if glo * ghi > 0:
        return None
    r_star = brentq(g, r_lo, r_hi, xtol=1e-12, rtol=1e-12)
    _, T = first_return(r_star, mu, rtol, atol)
    _, _, dPdr = first_return_variational(r_star, mu, rtol, atol)
    return r_star, T, dPdr


def amplitude_vs_mu(mus, r_lo=0.01, r_hi=4.0):
    rows = []
    for mu in mus:
        res = find_cycle(mu, r_lo, r_hi)
        if res is None:
            rows.append({"mu": mu, "amplitude": None, "period": None,
                         "multiplier": None, "found": False})
            continue
        r_star, T, dPdr = res
        rows.append({"mu": mu, "amplitude": r_star, "period": T,
                     "multiplier": dPdr, "found": True})
    return rows


def fit_amplitude_scaling(rows):
    """Fit A = C * mu^slope for mu > 0; log-log slope -> ~0.5 (Hopf)."""
    pts = [(r["mu"], r["amplitude"]) for r in rows
           if r["found"] and r["mu"] > 0 and r["amplitude"] is not None]
    if len(pts) < 2:
        return None
    mu_arr = np.array([p[0] for p in pts])
    A_arr = np.array([p[1] for p in pts])
    mask = A_arr > 0
    if mask.sum() < 2:
        return None
    mu_arr = mu_arr[mask]
    A_arr = A_arr[mask]
    slope, intercept = np.polyfit(np.log(mu_arr), np.log(A_arr), 1)
    return {"slope": float(slope), "intercept": float(intercept),
            "C": float(np.exp(intercept)), "n": int(mask.sum())}


def main():
    mus = [-0.5, -0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2, 0.5, 1.0]
    rows = amplitude_vs_mu(mus)
    print(f"{'mu':>6}  {'found':>5}  {'amplitude':>12}  {'period':>10}  "
          f"{'multiplier':>12}  stable")
    for r in rows:
        if r["found"]:
            print(f"{r['mu']:>6.3f}  {True!s:>5}  {r['amplitude']:12.8f}  "
                  f"{r['period']:10.6f}  {r['multiplier']:12.6e}  "
                  f"{abs(r['multiplier']) < 1}")
        else:
            print(f"{r['mu']:>6.3f}  {False!s:>5}  {'--':>12}  {'--':>10}  "
                  f"{'--':>12}  --")

    fit = fit_amplitude_scaling(rows)
    print("\nAmplitude scaling fit A = C * mu^slope (mu > 0):")
    if fit:
        print(f"  slope = {fit['slope']:.4f}  (Hopf prediction: 0.5)")
        print(f"  C     = {fit['C']:.6f}")
        print(f"  n points = {fit['n']}")
    else:
        print("  not enough points")

    # Tolerance convergence at mu = 0.2.
    print("\nTolerance convergence (mu = 0.2):")
    conv = []
    for rtol, atol in [(1e-8, 1e-10), (1e-10, 1e-12), (1e-11, 1e-13),
                       (1e-12, 1e-14)]:
        res = find_cycle(0.2, rtol=rtol, atol=atol)
        conv.append({"rtol": rtol, "atol": atol, "amplitude": res[0] if res else None,
                     "period": res[1] if res else None,
                     "multiplier": res[2] if res else None})
        if res:
            print(f"  rtol={rtol:g}: amp={res[0]:.10f}  T={res[1]:.10f}  "
                  f"mult={res[2]:.6e}")
        else:
            print(f"  rtol={rtol:g}: not found")

    out = {"rows": rows, "fit": fit, "convergence": conv}
    with open(os.path.join(RESULTS, "lienard_hopf.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results/lienard_hopf.json")

    # Bifurcation diagram plot.
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        mus_plot = [r["mu"] for r in rows if r["found"] and r["mu"] >= 0]
        amps = [r["amplitude"] for r in rows if r["found"] and r["mu"] >= 0]
        plt.figure(figsize=(5.5, 4))
        plt.plot(mus_plot, amps, "bo-", label="numerical amplitude")
        if fit:
            mu_grid = np.linspace(0.01, max(mus_plot), 200)
            plt.plot(mu_grid, fit["C"] * np.sqrt(mu_grid), "r--",
                     label=f"fit C*sqrt(mu), slope={fit['slope']:.3f}")
        plt.axvline(0, color="gray", lw=0.8)
        plt.xlabel("mu")
        plt.ylabel("limit-cycle amplitude (radius on y=0 section)")
        plt.title("Lienard Hopf bifurcation: amplitude vs mu")
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(RESULTS, "lienard_hopf_bifurcation.png"), dpi=140)
        print("Saved results/lienard_hopf_bifurcation.png")
    except Exception as e:
        print(f"Plot skipped: {e}")


if __name__ == "__main__":
    main()
