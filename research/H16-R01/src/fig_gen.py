# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R01 — Generate bifurcation-diagram figures from verified numerical data.

Plots (from data recorded in results/):
  fig1: rho-1 vs lambda for LC1 (unstable) and LC2 (stable) — shows they move in
        opposite stability directions and never reach rho=1 at the same lambda.
  fig2: section ordinate y* vs lambda for LC1 and LC2 — shows they remain
        well separated (dy ~ 2.4e-3) and never collide.

Together these figures support the Phase 3 negative result: no saddle-node of
limit cycles in the tested lambda neighbourhood.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
DATA = os.path.join(ROOT, "results")
FIGS = os.path.join(ROOT, "research", "H16-R01", "figures")
os.makedirs(FIGS, exist_ok=True)

# Verified data from return_map_qualified.py (dps=30, h=0.001), direct tests.
lam = [-2.0e-8, -1.9e-8, -1.8e-8]
lc1_dr1 = [8.525749995e-8, 8.807410001e-8, 9.089070008e-8]
lc1_y = [0.00345363451934, 0.0034536345296365, 0.003453634539933]
lc2_dr2 = [-2.6513511e-7, -2.6256382e-7, -2.5999255e-7]
lc2_y = [0.005877200559, 0.0058772005758285, 0.005877200592657]

# --- Figure 1: rho - 1 vs lambda (stability) ---
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.plot(lam, lc1_dr1, "o-", color="tab:red", label="LC1 (unstable, rho>1)")
ax.plot(lam, lc2_dr2, "o-", color="tab:blue", label="LC2 (stable, rho<1)")
ax.axhline(0, color="k", lw=0.8, ls="--")
ax.set_xlabel(r"$\lambda$")
ax.set_ylabel(r"$\rho-1 = dP/dy - 1 = D_y(y^*)$")
ax.set_title("Multiplier vs $\lambda$ (eps=-1e-3, delta=-0.1 fixed)")
ax.legend()
ax.grid(True, alpha=0.3)
ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig1_multiplier_vs_lambda.png"), dpi=150)
plt.close(fig)

# --- Figure 2: y* vs lambda (section ordinate) ---
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.plot(lam, lc1_y, "o-", color="tab:red", label="LC1")
ax.plot(lam, lc2_y, "o-", color="tab:blue", label="LC2")
ax.set_xlabel(r"$\lambda$")
ax.set_ylabel(r"$y^*$ (section $x=0$, $dx/dt<0$)")
ax.set_title("Fixed-point position vs $\lambda$")
ax.legend()
ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig2_position_vs_lambda.png"), dpi=150)
plt.close(fig)

# --- Figure 3: |rho-1| conditioning (log) ---
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.semilogy(lam, [abs(v) for v in lc1_dr1], "o-", color="tab:red", label="LC1 |rho-1|")
ax.semilogy(lam, [abs(v) for v in lc2_dr2], "o-", color="tab:blue", label="LC2 |rho-1|")
ax.set_xlabel(r"$\lambda$")
ax.set_ylabel(r"$|\rho-1|$ (log)")
ax.set_title("Distance from the saddle-node value $\\rho=1$ (log scale)")
ax.legend()
ax.grid(True, alpha=0.3, which="both")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig3_conditioning.png"), dpi=150)
plt.close(fig)

print("Figures written to", FIGS)
for f in sorted(os.listdir(FIGS)):
    print("  ", f)
