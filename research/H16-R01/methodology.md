# H16-R01 — Numerical Methodology

## Corrections applied (Phase 1 audit)

The return-map infrastructure was audited and the following weaknesses
corrected before trusting new results:

1. Arbitrary-precision parameter constants are now created at the *requested*
   working precision (mpmath `mp.mpf` from decimal strings inside
   `parameters(dps)`, cached per dps). Previously they were created at import
   time (mpmath default 15 digits), silently capping every higher-dps run.
2. Increasing arithmetic precision without improving integration accuracy is
   avoided: an h-refinement convergence study (Phase 2) shows y* is identical
   across h = 0.002, 0.001, 0.0005 at dps = 30, so the computation is converged
   and dps = 30 is not false confidence.
3. Section crossings are refined by bisection re-integration from the flow
   (state error ~ h^4), not linear interpolation of stored points (O(h^2)).
4. Residual thresholds of 1e-6 are not used for validation; root uncertainty
   is reported as |residual| / |rho - 1| (conditioning analysis).
5. Solver cross-validation requires agreement between independent solvers
   (DOP853 and LSODA must both find the cycle and agree), not success from one.
6. The variational equation and divergence integral are integrated from t = 0
   on the section (pure mpmath RK4 driver), so the initial section-departure
   step is included in the fundamental matrix and the period is the full time
   on the section.
7. Sign-change brackets are accepted only when the return map is defined at
   both endpoints; an undefined point resets the scan (no silent crossing of
   undefined/discontinuous regions).
8. Reproducibility: Python 3.13, numpy 2.3.2, scipy 1.8.1, mpmath 1.3.0,
   sympy 1.14.0, matplotlib, pytest; versions pinned in requirements.txt.
   All data is generated from committed scripts; every figure is plotted from
   recorded JSON data.

## Integrator

Pure mpmath classical RK4 with fixed step h (global error ~ h^4), working at
mp.dps digits. scipy solve_ivp (DOP853) is used only for bracket refinement
(brentq) and cross-validation, not as the primary high-precision driver.

## Floquet verification

Three independent computations of the multiplier rho (variational,
divergence/Liouville, finite-difference). Agreement of rho_var = rho_div is
the Liouville check; rho_fd provides a third, formulation-independent estimate.

## Continuation (Phase 4)

Predictor: use the previous lambda's cycle position as the guess.
Corrector: first-return evaluation at the guess (the displacement residual
reports how close the guess is to the fixed point). Tracked across a lambda
grid; no pseudo-arclength was needed because no fold in lambda was encountered
(the branches are graphs y*(lambda), rho(lambda) over the tested range).

## Environment

All computations run from committed scripts in research/H16-R01/src/.
Raw data is committed as JSON under results/. Figures are plotted from the
recorded data (fig_gen.py). No GitHub Actions; commits use the montronedsp
author identity without AI co-author metadata.

## What is NOT claimed

- No rigorous interval bounds (CAPD/MPFR validated integrators unavailable;
  M06.06/M06.07 BLOCKED). High-precision floating-point is NOT described as
  validated numerics.
- No proof of H(2) = 4 or H(2) >= 5.
- No novel bifurcation; the saddle-node hypothesis returned negative.
