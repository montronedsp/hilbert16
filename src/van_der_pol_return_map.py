# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Milestone 1: Van der Pol limit cycle via a Poincare return map.

System (first-order form):
    x' = y
    y' = mu * (1 - x^2) * y - x

Section Sigma = {(x, y): y = 0, x > 0}.
Orbits cross Sigma going from y > 0 to y < 0 (since y' = -x < 0 there).
Return map P(r): start at (r, 0), integrate to the next crossing of Sigma, return x.

Checks performed:
  1. Fixed point r* of P (P(r*) = r*) found by Brent root finding.
  2. Floquet multiplier P'(r*) by integrating the variational equation
     alongside the flow (exact up to integrator tolerance), cross-checked
     against central differences. Stable cycle means |P'| < 1.
  3. For small mu, compare against the first-order averaging prediction:
         amplitude ~ 2,  multiplier ~ exp(-2*pi*mu).
  4. For mu = 1, compare period against the commonly cited value ~6.6633.
  5. Convergence sweep over integration tolerances.

Run:  python src/van_der_pol_return_map.py
"""
import json
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "..", "results")
os.makedirs(RESULTS, exist_ok=True)


def vdp(t, s, mu):
    x, y = s
    return [y, mu * (1.0 - x * x) * y - x]


def section_event(t, s, mu):
    return s[1]  # y = 0


section_event.terminal = True
section_event.direction = -1  # y goes + -> - at x > 0


def first_return(r, mu, rtol=1e-12, atol=1e-14, method="DOP853"):
    """Return (P(r), T) : next crossing of Sigma starting at (r, 0)."""
    t_max = 50.0 + 20.0 * mu  # generous upper bound on the period
    # Start slightly off the section in time so the t=0 zero is not re-detected:
    # we integrate a tiny step first with y' = -r (known sign) via the ODE itself.
    eps = 1e-6
    sol0 = solve_ivp(vdp, (0, eps), [r, 0.0], args=(mu,), rtol=rtol, atol=atol, method=method)
    s0 = sol0.y[:, -1]
    sol = solve_ivp(
        vdp, (eps, t_max), s0, args=(mu,), events=section_event,
        rtol=rtol, atol=atol, method=method,
    )
    if len(sol.t_events[0]) == 0:
        raise RuntimeError(f"No return found for r={r}, mu={mu}")
    T = sol.t_events[0][0]
    xs = sol.y_events[0][0][0]
    return xs, T


def vdp_variational(t, z, mu):
    """Augmented system [x, y, m00, m01, m10, m11] where M = D_z phi_t.

    dM/dt = A(x,y) M,  A = Df = [[0, 1], [-1 - 2 mu x y, mu (1 - x^2)]],  M(0) = I.
    At the return to Sigma (y=0), P'(r) = m00 because f_1(x(T),0)=y(T)=0.
    """
    x, y, m00, m01, m10, m11 = z
    axy = -1.0 - 2.0 * mu * x * y
    dxy = mu * (1.0 - x * x)
    return [
        y,
        mu * (1.0 - x * x) * y - x,
        m10,
        m11,
        axy * m00 + dxy * m10,
        axy * m01 + dxy * m11,
    ]


def first_return_variational(r, mu, rtol=1e-12, atol=1e-14, method="DOP853"):
    """Return (P(r), T, dPdr) using the variational equation.

    dPdr = m00 at the first return to Sigma (derivation: differentiating
    phi_{T(r)}(r,0) = (P(r),0) and using f_1 = y = 0 on Sigma).
    """
    t_max = 50.0 + 20.0 * mu
    eps = 1e-6
    sol0 = solve_ivp(vdp, (0, eps), [r, 0.0], args=(mu,), rtol=rtol, atol=atol, method=method)
    s0 = sol0.y[:, -1]
    z0 = [s0[0], s0[1], 1.0, 0.0, 0.0, 1.0]  # M(0) = I
    sol = solve_ivp(
        vdp_variational, (eps, t_max), z0, args=(mu,), events=section_event,
        rtol=rtol, atol=atol, method=method,
    )
    if len(sol.t_events[0]) == 0:
        raise RuntimeError(f"No return found for r={r}, mu={mu}")
    T = sol.t_events[0][0]
    xs = sol.y_events[0][0][0]
    m00 = sol.y_events[0][0][2]
    return xs, T, m00


def find_fixed_point(mu, rtol=1e-12, atol=1e-14):
    g = lambda r: first_return(r, mu, rtol, atol)[0] - r
    lo, hi = 0.5, 6.0
    if g(lo) * g(hi) > 0:
        raise RuntimeError("Fixed point not bracketed")
    r_star = brentq(g, lo, hi, xtol=1e-13, rtol=1e-13)
    _, T = first_return(r_star, mu, rtol, atol)
    return r_star, T


def multiplier_fd(r_star, mu, h=1e-5, rtol=1e-12, atol=1e-14):
    """Central-difference Floquet multiplier (kept as a cross-check)."""
    p_plus = first_return(r_star + h, mu, rtol, atol)[0]
    p_minus = first_return(r_star - h, mu, rtol, atol)[0]
    return (p_plus - p_minus) / (2 * h)


def multiplier_variational(r_star, mu, rtol=1e-12, atol=1e-14):
    """Exact (tolerance-limited) Floquet multiplier via the variational equation."""
    _, _, dPdr = first_return_variational(r_star, mu, rtol, atol)
    return dPdr


def main():
    out = {}

    # ---- 1. mu sweep -------------------------------------------------
    mus = [0.05, 0.1, 0.5, 1.0, 2.0]
    table = []
    for mu in mus:
        r, T = find_fixed_point(mu)
        lam_var = multiplier_variational(r, mu)
        lam_fd = multiplier_fd(r, mu)
        row = {
            "mu": mu, "r_star": r, "period": T,
            "multiplier_variational": lam_var,
            "multiplier_fd": lam_fd,
            "avg_pred_multiplier_exp(-2*pi*mu)": float(np.exp(-2 * np.pi * mu)),
            "stable": bool(abs(lam_var) < 1),
        }
        table.append(row)
        print(f"mu={mu:5.2f}  r*={r:.10f}  T={T:.10f}  P'(r*)var={lam_var:.8e}  "
              f"P'(r*)fd={lam_fd:.8e}  exp(-2 pi mu)={np.exp(-2*np.pi*mu):.8e}  stable={abs(lam_var)<1}")
    out["sweep"] = table

    # ---- 2. mu = 1 reference -----------------------------------------
    r1, T1 = find_fixed_point(1.0)
    out["mu1_period"] = T1
    out["mu1_amplitude_on_section"] = r1
    print(f"\nmu=1: period = {T1:.10f}  (literature ~ 6.6633), x-amplitude = {r1:.10f}")

    # ---- 3. tolerance convergence ------------------------------------
    conv = []
    for rtol, atol in [(1e-6, 1e-8), (1e-8, 1e-10), (1e-10, 1e-12), (1e-12, 1e-14)]:
        r, T = find_fixed_point(1.0, rtol, atol)
        conv.append({"rtol": rtol, "atol": atol, "r_star": r, "period": T})
        print(f"tol rtol={rtol:g}: r*={r:.12f}  T={T:.12f}")
    out["tolerance_convergence_mu1"] = conv

    # ---- 4. plots ----------------------------------------------------
    mu = 1.0
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))

    # phase portrait with several initial conditions
    for s0 in [(0.1, 0.0), (0.5, 0.5), (4.0, 0.0), (-3.0, 3.0), (1.0, -4.0)]:
        sol = solve_ivp(vdp, (0, 40), s0, args=(mu,), rtol=1e-10, atol=1e-12,
                        dense_output=True, method="DOP853")
        ts = np.linspace(0, 40, 4000)
        xy = sol.sol(ts)
        ax[0].plot(xy[0], xy[1], lw=0.9, alpha=0.8)
        ax[0].plot(*s0, "ko", ms=3)
    sol = solve_ivp(vdp, (0, T1), [r1, 0.0], args=(mu,), rtol=1e-12, atol=1e-14,
                    dense_output=True, method="DOP853")
    xy = sol.sol(np.linspace(0, T1, 2000))
    ax[0].plot(xy[0], xy[1], "r", lw=2.2, label="limit cycle")
    ax[0].axvline(0, color="gray", lw=0.4)
    ax[0].plot([0, 5], [0, 0], "b--", lw=1.2, label="section y=0, x>0")
    ax[0].set(title=f"Van der Pol phase portrait (mu={mu})", xlabel="x", ylabel="y=x'")
    ax[0].legend(loc="upper left")

    # return map and diagonal
    rs = np.linspace(0.3, 4.5, 60)
    Ps = [first_return(r, mu)[0] for r in rs]
    ax[1].plot(rs, Ps, "b", label="P(r)")
    ax[1].plot(rs, rs, "k--", lw=0.8, label="P(r)=r")
    ax[1].plot([r1], [r1], "ro", label=f"fixed point r*={r1:.4f}")
    ax[1].set(title="Poincare return map", xlabel="r", ylabel="P(r)")
    ax[1].legend()

    # cobweb
    r = 0.5
    ax[2].plot(rs, Ps, "b")
    ax[2].plot(rs, rs, "k--", lw=0.8)
    for _ in range(8):
        pr = first_return(r, mu)[0]
        ax[2].plot([r, r], [r, pr], "g", lw=0.9)
        ax[2].plot([r, pr], [pr, pr], "g", lw=0.9)
        r = pr
    ax[2].set(title="Cobweb: convergence to r*", xlabel="r", ylabel="P(r)")

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS, "vdp_return_map.png"), dpi=140)

    with open(os.path.join(RESULTS, "vdp_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved results/vdp_return_map.png and results/vdp_results.json")


if __name__ == "__main__":
    main()
