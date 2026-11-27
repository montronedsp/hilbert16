# CLAIMS

Each claim is tagged KNOWN / COMPUTED / CONJECTURE / UNVERIFIED.

## Background
- KNOWN: Hilbert's 16th problem is unresolved. The open second-part question is
  whether a uniform bound H(n) on limit cycles exists for polynomial planar
  systems of degree n; it is open even for n = 2.
- KNOWN: Ecalle and Ilyashenko proved each individual polynomial system has
  finitely many limit cycles. This is NOT the same as a uniform bound H(n).
- KNOWN: Lower bounds H(2) >= 4 and H(3) >= 13.

## Milestone 1 (Van der Pol)
- COMPUTED: for mu in {0.05, 0.1, 0.5, 1, 2} the return map on {y=0, x>0}
  has a fixed point with |P'(r*)| < 1, i.e. an orbitally stable limit cycle.
  Integrator: scipy DOP853, rtol=1e-12, atol=1e-14.
- COMPUTED: mu = 1 gives T = 6.663286859, r* = 2.008619861. Changing tolerances
  from 1e-8 down to 1e-12 changes T and r* only at the ~1e-11 level.
- COMPUTED: for small mu the multiplier tracks exp(-2*pi*mu) (agreement to
  ~1e-4 at mu = 0.05), as first-order averaging predicts.
- FIXED: Floquet multiplier P'(r*) is now obtained by integrating the variational
  equation alongside the flow (dPdr = m00 at the return; derivation in
  src/van_der_pol_return_map.py), cross-checked against central differences.
  At mu = 2 the variational value is 1.274e-08 (FD gave 1.28e-08, near the old
  h = 1e-5 noise floor); treat mu = 2 as "very small", not exact.
- COMPUTED: tests/tests/test_vdp.py asserts T(mu=1) ~ 6.6632868593, |P'(r*)| < 1,
  P(r*) == r*, and stability across the mu sweep. 4 passed.
- NOT CLAIMED: uniqueness of the cycle. That follows from Lienard's theorem
  (KNOWN), not from this numerical experiment.

## Milestone 2 (Lienard Hopf bifurcation)
System: x' = y - x^3/3 + mu*x,  y' = -x (F(x) = x^3/3 - mu*x).
- KNOWN: Hopf bifurcation at mu = 0; trace(J(0,0)) = mu, det = 1.
  Origin stable for mu < 0, unstable for mu > 0. Supercritical Hopf:
  a unique stable limit cycle is born for mu > 0 (Lienard's theorem,
  Lienard 1928 / Perko; Hopf 1942 / Guckenheimer & Holmes).
- COMPUTED: return map on {y=0, x>0} (downward crossings), DOP853
  rtol=1e-11, atol=1e-13, multiplier via variational equation.
  No cycle for mu in {-0.5, -0.2, -0.1}; stable cycle found for
  mu in {0.05, 0.1, 0.2, 0.5, 1.0}, all with |P'(r*)| < 1.
- COMPUTED: amplitude scaling fit A = C * mu^slope (mu > 0):
  slope = 0.4876 (Hopf prediction 0.5), C = 1.94, 5 points.
- COMPUTED: tolerance convergence at mu = 0.2 confirmed (amplitude stable
  to ~1e-10 across rtol 1e-8 -> 1e-12).
- COMPUTED: tests/test_lienard_hopf.py asserts no cycle for mu < 0,
  stable cycle for mu > 0, slope ~ 0.5, tolerance convergence. 4 passed.

## Milestone 4 (Shi Songling 4-cycle quadratic system)
- KNOWN: H(2) >= 4, shown independently by Shi Songling (1980, Scientia Sinica 23,
  153-158) and Chen Lan-Sun & Wang Ming-Shu (1979, Acta Math. Sinica). Whether
  H(2) == 4 is OPEN.
- KNOWN: Shi's system
      x' = lambda x - y - 10 x^2 + (5+delta) x y + y^2
      y' = x + x^2 + (-25 + 8 epsilon - 9 delta) x y
  with lambda=-1e-250, epsilon=-1e-52, delta=-1e-13 (hierarchy
  0<-lambda<<-epsilon<<-delta) has 3 small cycles around (0,0) + 1 big cycle
  around (0,1).
- KNOWN: Galias & Tucker (2022, Applied Mathematics and Computation 415, 126691)
  proved the Songling/Shi system has EXACTLY four limit cycles via interval
  arithmetic.
- COMPUTED: system S encoded in src/milestone4_shi.py; return map on {y=0,x>0},
  DOP853 rtol=1e-12 atol=1e-14.
- COMPUTED: with Shi's actual parameters the 3 small cycles have radii far below
  double precision (~1e-64 or smaller) — unreachable by a standard return map.
- COMPUTED: with Yu & Zeng (2020) simulatable values
  (lambda=-1/108, epsilon=-1/1000, delta=-1/10), exactly ONE return-map cycle
  resolves: r* = 0.085369653820, P(r*)-r* = +6.9e-17, T = 5.67519321. The three
  small cycles (~0.0036, 0.0064, 0.0708) predicted by Yu & Zeng's normal form are
  NOT reproduced (those values violate the required parameter hierarchy).
- UNVERIFIED: the claim that lambda=-1/108, epsilon=-1/1000, delta=-1/10 yields
  4 cycles — the computation contradicts the normal-form prediction of 3 small
  cycles; do not treat these values as a verified 4-cycle example.
- NOT CLAIMED: 4 numerically verified cycles. H(2)==4 remains open. Full
  verification requires interval arithmetic (see Galias & Tucker 2022) or a
  different simulatable published example.

## Milestone 5 (cubic example with many cycles) — BLOCKED (gap)
- KNOWN: H(3) >= 13, shown by Li, Liu & Yang (2009, J. Diff. Eqs. 246, 3609-3619),
  Li & Liu (2010), Yang et al. (2010). Whether H(3)==13 is OPEN.
- KNOWN: Li–Liu–Yang (2009) construction is NON-CONSTRUCTIVE (counts zeros of
  Abelian integrals); exact parameter values are not given in clean simulatable
  form in freely accessible sources. Yang–Han–Li–Yu (2010, IJBC 20, 2569-2577)
  determines parameters "purely numerically" (Chebyshev approximations) — no
  exact closed-form set available.
- KNOWN: Kukles cubic canonical form (Gaiko 2016/2017, arXiv:1611.08113) has at
  most 4 limit cycles in (3:1) distribution, but no clean simulatable parameter
  set realizing 4 cycles is published.
- GAP: no exact, simulatable parameter set for a multi-cycle cubic system has
  been located from freely accessible literature. Per the no-fabrication rule,
  Milestone 5 cannot be executed as specified; no cubic system or parameters are
  invented. See notes/milestone5-notes.md.
- NOT CLAIMED: any numerically verified multi-cycle cubic example.

