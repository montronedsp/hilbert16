# H16-R01 — Mathematical Formulation

## System under study

Yu–Zeng (2020), equation (13), corrected parameters (verified from the primary
source PDF; see M06.01 / literature review):

    x' = lam * x - y - 10 x^2 + (5 + delta) x y + y^2        (1)
    y' = x + x^2 + (-25 + 8 eps - 9 delta) x y               (2)

with

    lam = -2 / 10^8   = -2e-8
    eps = -1 / 1000   = -1e-3
    delta = -1 / 10   = -0.1

This is a planar quadratic polynomial vector field (degree n = 2), the setting
of the second part of Hilbert's sixteenth problem (uniform bound H(n) on the
number of limit cycles; open even for n = 2).

## Poincare return map

Section: Sigma = {x = 0, 0 < y < 1}, crossing direction dx/dt < 0
(x decreasing through 0).

For an initial section point y0, integrate (1)-(2) until the first return to
Sigma going from x > 0 to x < 0. The return ordinate is P(y0) and the return
time is T(y0). The displacement function is

    D(y0) = P(y0) - y0.

A limit cycle corresponds to a fixed point y* of P, i.e. D(y*) = 0, with the
transversality condition x'(T) != 0 (the crossing is genuine, not tangential).

The four numerically reproduced fixed points (LC1–LC4) are:

| Cycle | y* | T | |multiplier| | stable |
|-------|----|----|------|--------|
| LC1 | 0.003453634519 | 6.282282 | 1.0000000853 | No |
| LC2 | 0.005877200559 | 6.280360 | 0.9999997349 | Yes |
| LC3 | 0.030571249403 | 6.021859 | 1.0041556297 | No |
| LC4 | 0.044427142099 | 4.678047 | 1.1699e-04 | Yes |

## Floquet multiplier — three independent computations

For a periodic orbit in the plane, one Floquet multiplier is 1 (tangent to the
orbit) and the other is

    rho = exp( int_0^T div f(x(t)) dt )          (Liouville / Abel)

where

    div f = df1/dx + df2/dy
          = lam + (-45 + 8 eps - 9 delta) x + (5 + delta) y.

Three independent estimates of rho:

1. Variational equation: integrate dM/dt = A(x,y) M, M(0) = I, alongside the
   flow. On Sigma (x = 0), y'(T) = 0, so dP/dy0 = m11 = rho.
2. Divergence / Liouville: accumulate g' = div f with g(0) = 0; rho = exp(g(T)).
3. Finite difference of P: rho ~= (P(y0 + h) - P(y0 - h)) / (2 h), h ~ 1e-4,
   balancing truncation (~h^2) against integration noise (~1e-12/h).

Verification (Phase 2): rho_var = rho_div exactly (Liouville's theorem) for
LC1–LC3; rho_fd agrees to the finite-difference step error (~6e-10). LC4's
rho_var disagrees with rho_div (see literature/method notes); rho_div matches
the published |multiplier| = 1.1699e-4 and is taken as robust.

## Root conditioning (weakness 4)

For a fixed point y* with multiplier rho, write D(y) = P(y) - y. Near y*,

    D(y*) = 0,   D_y(y*) = rho - 1.

If the computed residual is r = |P(y0) - y0| at a nearby point y0, then the
root uncertainty is estimated by

    delta y* ~= r / |rho - 1|.

The conditioning factor 1/|rho - 1| is large when rho ~= 1 (weakly hyperbolic
cycle), so a small residual does NOT imply an accurate root:

| Cycle | rho - 1 | cond = 1/|rho-1| | root uncertainty |
|-------|---------|------------------|------------------|
| LC1 | +8.53e-8 | 1.17e7 | 1.18e-9 |
| LC2 | -2.65e-7 | 3.77e6 | 1.37e-10 |
| LC3 | +4.16e-3 | 2.41e2 | 7.0e-14 |
| LC4 | ~1.17e-4 | ~1.0 | 1.18e-8 |

LC1 and LC2 are weakly hyperbolic (rho close to 1); their residuals must be
interpreted through this conditioning.

## Saddle-node bifurcation of limit cycles (Phase 3)

A saddle-node (double limit cycle) under parameter lambda requires, at the
same (y*, lambda):

    D(y*, lambda) = 0          (cycle exists)
    D_y(y*, lambda) = 0        i.e. rho = 1

with nondegeneracy D_yy != 0 and D_lambda != 0.

Investigation: hold eps = -1e-3, delta = -0.1 fixed; vary lambda around
-2e-8. Track LC1 (rho > 1, unstable) and LC2 (rho < 1, stable).

Results (Phase 3): as lambda increases from -2e-8 to -1.8e-8:
- LC1: rho - 1 increases (+8.53e-8 -> +9.09e-8), moving AWAY from 1.
- LC2: rho - 1 increases toward 0 (-2.65e-7 -> -2.60e-7), toward 1 from below.
- y1 and y2 remain separated by dy ~ 2.4e-3 (movement ~1e-11 per 1e-9 lambda).

Conclusion: LC1 and LC2 require OPPOSITE lambda directions to reach rho = 1
and remain spatially separated. NO saddle-node is detected in the tested
neighbourhood. The hypothesis is not supported; reported as a negative result.

## Scaling

The small parameter lam = -2e-8 sets a near-integrable regime: the unperturbed
(lam = 0) system has a centre, and the small cycles are weak-focus cycles.
Bautin's order-<=3 theorem bounds small-amplitude cyclicity from one focus at 3;
the observed four cycles use the (3:1) two-nest distribution (Shi 1980).
