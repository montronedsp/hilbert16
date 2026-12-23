# CLAIMS

Each claim is tagged KNOWN / EXACTLY VERIFIED / NUMERICALLY REPRODUCED /
INTERVAL CERTIFIED / CONJECTURE / UNVERIFIED / REFUTED / BLOCKED.

Every meaningful scientific claim must have traceable evidence.

## Background
- KNOWN: Hilbert's 16th problem is unresolved. The open second-part question is
  whether a uniform bound H(n) on limit cycles exists for polynomial planar
  systems of degree n; it is open even for n = 2.
- KNOWN: Ecalle and Ilyashenko proved each individual polynomial system has
  finitely many limit cycles. This is NOT the same as a uniform bound H(n).
- KNOWN: Lower bounds H(2) >= 4 and H(3) >= 13.

## Milestone 1 (Van der Pol)
- NUMERICALLY REPRODUCED: for mu in {0.05, 0.1, 0.5, 1, 2} the return map on
  {y=0, x>0} has a fixed point with |P'(r*)| < 1, i.e. an orbitally stable
  limit cycle. Integrator: scipy DOP853, rtol=1e-12, atol=1e-14.
- NUMERICALLY REPRODUCED: mu = 1 gives T = 6.663286859, r* = 2.008619861.
  Tolerance convergence from 1e-8 to 1e-12 changes T and r* only at ~1e-11.
- NUMERICALLY REPRODUCED: for small mu the multiplier tracks exp(-2*pi*mu)
  (agreement to ~1e-4 at mu = 0.05), as first-order averaging predicts.
- FIXED: Floquet multiplier P'(r*) via variational equation (dPdr = m00 at
  return), cross-checked vs central differences. At mu = 2: 1.274e-08.
- NUMERICALLY REPRODUCED: tests/test_vdp.py (4 tests pass).
- NOT CLAIMED: uniqueness of the cycle (follows from Lienard's theorem, KNOWN,
  not from this experiment).

## Milestone 2 (Lienard Hopf bifurcation)
System: x' = y - x^3/3 + mu*x,  y' = -x (F(x) = x^3/3 - mu*x).
- KNOWN: Hopf bifurcation at mu = 0; trace(J(0,0)) = mu, det = 1. Origin
  stable for mu < 0, unstable for mu > 0. Supercritical Hopf (Lienard 1928 /
  Perko; Hopf 1942 / Guckenheimer & Holmes).
- NUMERICALLY REPRODUCED: return map on {y=0, x>0} (downward crossings),
  DOP853 rtol=1e-11, atol=1e-13, multiplier via variational equation.
  No cycle for mu in {-0.5, -0.2, -0.1}; stable cycle for mu in
  {0.05, 0.1, 0.2, 0.5, 1.0}, all |P'(r*)| < 1.
- NUMERICALLY REPRODUCED: amplitude scaling fit A = C * mu^slope (mu > 0):
  slope = 0.4876 (Hopf prediction 0.5), C = 1.94, 5 points.
- NUMERICALLY REPRODUCED: tolerance convergence at mu = 0.2 confirmed.
- NUMERICALLY REPRODUCED: tests/test_lienard_hopf.py (4 tests pass).

## M06.01 — Primary-source transcription audit
- REFUTED: Yu & Zeng (2020) equation (13) parameters lambda = -1/108.
  The rendered equation (13) on printed page 2050236-4 of
  https://publish.uwo.ca/~pyu/pub/preprints/YZ_IJBC2020.pdf reads:
    lambda = -2 / 10^8,  epsilon = -1 / 1000,  delta = -1 / 10
  PDF text extraction dropped the superscript in "10^8", rendering it as
  "108", and also dropped the numerator 2. Old code had lambda = -1/108
  (TWO errors: wrong numerator AND wrong denominator).
- VERIFIED: Correct hierarchy 0 < -lambda << -epsilon << -delta holds:
  2e-8 << 1e-3 << 1e-1. The old lambda = -1/108 ≈ -9.3e-3 VIOLATED this
  hierarchy (not << 1e-3), explaining why three small cycles were not found.
- AUDITED: Galias & Tucker (2022) use lambda = -10^-200, NOT -10^-250
  (Shi's original value). These are distinct benchmarks; do not substitute.

## M06.02 — Corrected four-cycle numerical reproduction
- NUMERICALLY REPRODUCED: Four return-map fixed points on section x=0, 0<y<1,
  dx/dt<0, with corrected parameters lambda=-2e-8, epsilon=-1e-3, delta=-0.1
  (Yu & Zeng 2020 eq. 13). Integrator: scipy DOP853, rtol=1e-12, atol=1e-14.

| Candidate | Computed y* | Expected y | Computed T | Expected T | |multiplier| | stable |
|-----------|-------------|------------|------------|------------|-------------|--------|
| LC1 | 0.00345363583942 | 0.0034536346 | 6.2822820860 | 6.282282 | 1.0000000853 | No |
| LC2 | 0.005877200559 | 0.0058772004 | 6.2803599568 | 6.280360 | 0.9999997349 | Yes |
| LC3 | 0.030571249403 | 0.0305712494 | 6.0218589654 | 6.021859 | 1.0041556297 | No |
| LC4 | 0.044427142099 | 0.0444271421 | 4.6780466742 | 4.678047 | 1.1699e-04 | Yes |

- NUMERICALLY REPRODUCED: LC1 tolerance convergence confirmed — y* stable to
  ~1e-10 across rtol 1e-8 → 1e-12.
- NUMERICALLY REPRODUCED: Four cycles are geometrically distinct (y* values
  differ by > 1e-6).
- NUMERICALLY REPRODUCED: Solver cross-validation (DOP853, LSODA) confirms LC4.
- NOT CLAIMED: These four fixed points alone do not prove H(2) = 4 or even
  that these are limit cycles of the full system (need isolation and
  transversality verification, which is partially done via multiplier != 1).
- RETRACTED: Previous claim that Yu-Zeng simulatable values fail to produce
  three small cycles. This was due to the incorrect lambda = -1/108
  transcription. The corrected values DO produce four cycles.
## M06.03 — Shared return-map infrastructure
- NUMERICALLY REPRODUCED: Generic return-map infrastructure in
  src/return_map_core.py (first return, displacement, bracket scanning,
  Brent refinement, tolerance study, solver cross-validation).
- NUMERICALLY REPRODUCED: Yu & Zeng module refactored to use shared
  infrastructure (src/yuzeng_return_map.py).
- NUMERICALLY REPRODUCED: All 21 tests pass (tests/test_vdp.py,
  test_lienard_hopf.py, test_lyapunov.py, test_yuzeng_four_cycle.py).

## M06.04 — Symbolic mathematics qualification
- EXACTLY VERIFIED: Homological-equation residual L(V_k) + N_k^nonrad = 0 at
  every recursion degree k = 3..8 (symbolic/lyapunov_qualified.py, exact
  rational arithmetic, residual asserted not just computed).
- EXACTLY VERIFIED: Homological solve verified exactly (M g = hvec) and
  inconsistency rejected (RREF-row consistency check, raises ValueError).
- EXACTLY VERIFIED: Degree and zero-angular-mean checks on every V_k.
- EXACTLY VERIFIED: sigma4, sigma6, sigma8 agree exactly between
  symbolic/lyapunov_qualified.py and src/lyapunov.py (cross-implementation
  audit); the fast instance recursion focal_quantities_at() agrees with
  symbolic substitution at test instances.
- EXACTLY VERIFIED: Return-map leading coefficient c3 = pi*C4 derived exactly
  (P(r) - r = pi*C4*r^3 + O(r^4); factor pi, correcting an earlier 2*pi
  draft error) and independently confirmed numerically on the order-1 weak
  focus a02 = a11 = 1 (c3 ~ pi/4, DOP853 rtol=1e-12/atol=1e-14, ~1%).
- NUMERICALLY REPRODUCED: first-order weak focus a02 = a11 = 1, sigma4 = 1/4
  != 0 (tests/test_symbolic_lyapunov.py).
- EXACTLY VERIFIED: centres — linear centre (all params zero) and Hamiltonian
  centre H = -(x^2+y^2)/2 + x^3/3 + x y^2 (exact first integral), sigma4 =
  sigma6 = sigma8 = 0 (consistent with Bautin's order <= 3 theorem).
- OPEN (not claimed, no fabrication): exact small-coefficient second-order
  weak focus (sigma4 = sigma6 = 0, sigma8 != 0). Bautin's theorem guarantees
  existence; an exact-rational search over ~1000 slices returned only centres.
- NUMERICALLY REPRODUCED: tests/test_symbolic_lyapunov.py (8 tests pass); all
  21 repo tests pass.


## M06.06 — Validated integration proof of concept
- BLOCKED (tooling): CAPD / MPFR-based validated integrators are NOT available
  in this environment (no CAPD headers/libs, no Python MPFR binding), so a
  rigorous validated integrator cannot be built here.
- NUMERICALLY REPRODUCED (PoC only): certification/validated_ivp.py implements
  a first-order interval-arithmetic enclosure step (mpmath.iv, Taylor with
  Jacobian remainder) and measures enclosure-width growth over one LC2 period
  (~width stays ~1e-18 for a point start; ~1e-8 for a 2e-6-wide y-box).
- NOT CLAIMED: this is not a validated integrator and does not certify
  anything; see M06.07.

## M06.07 — Four-cycle interval certification attempt
- UNVERIFIED / BLOCKED: certification/interval_certification_attempt.py
  encloses the LC2 flow over one period from a y-box around LC2. The x-enclosure
  is tight but does NOT contain 0 (flowing for a fixed period T is not the
  Poincare return map; the crossing time depends on y0).
- NOT CLAIMED: no fixed point is interval certified. Rigorous certification
  needs: a CAPD/Taylor-model validated integrator, section-crossing detection
  inside the interval flow, and an interval Newton/Krawczyk operator on
  P(y) - y. None are available or implemented.
- The four cycles remain NUMERICALLY REPRODUCED (M06.02 / M06.05), not
  INTERVAL CERTIFIED.

## M06.08 — Research roadmap + first tractable experiment
- NUMERICALLY REPRODUCED (exploratory): research/roadmap.md (roadmap) and
  research/continuation_lambda.py (continuation of the four Yu–Zeng cycles as
  lambda varies in [-2e-8, -1.8e-8]); results in
  results/continuation_lambda.json. All four cycles tracked smoothly across
  9 lambdas; no saddle-node or fifth cycle in this range.
- NOT CLAIMED: any new result; the continuation is reproducible exploration
  only, documented as NUMERICALLY REPRODUCED / conjecture-level at most.


## Milestone 4 (Shi Songling 4-cycle quadratic system)
- KNOWN: H(2) >= 4 (Shi Songling 1980, Scientia Sinica 23, 153-158;
  Chen Lan-Sun & Wang Ming-Shu 1979, Acta Math. Sinica). H(2) == 4 is OPEN.
- KNOWN: Shi's system with lambda=-1e-250, epsilon=-1e-52, delta=-1e-13 has
  3 small cycles around (0,0) + 1 big cycle around (0,1).
- KNOWN: Galias & Tucker (2022, AMC 415, 126691) proved EXACTLY four limit
  cycles via interval arithmetic.
- COMPUTED: System encoded; Shi's actual parameters place 3 small cycles at
  radii ~1e-64 or smaller — unreachable in double precision.
- BLOCKED: Double-precision verification of Shi's 3 small cycles; needs
  arbitrary precision (M06.05) or interval arithmetic (M06.06/M06.07).

## Milestone 5 (cubic example with many cycles) — BLOCKED (gap)
- KNOWN: H(3) >= 13 (Li, Liu & Yang 2009, J. Diff. Eqs. 246, 3609-3619;
  Li & Liu 2010; Yang et al. 2010). H(3) == 13 is OPEN.
- KNOWN: Li–Liu–Yang (2009) construction is NON-CONSTRUCTIVE (Abelian
  integrals); exact parameter values not available in clean simulatable form
  from freely accessible sources.
- GAP: No exact, simulatable parameter set for a multi-cycle cubic system
  located in freely accessible literature. Per the no-fabrication rule, no
  cubic system or parameters are invented. See notes/milestone5-notes.md.
- NOT CLAIMED: Any numerically verified multi-cycle cubic example.

## Claims taxonomy
- KNOWN: Established results from citable literature (author, year, source).
- EXACTLY VERIFIED: Rigorously proven (e.g., interval arithmetic).
- NUMERICALLY REPRODUCED: Computed and verified numerically with tolerances
  recorded; not a rigorous proof.
- INTERVAL CERTIFIED: Verified via interval arithmetic / validated numerics.
- CONJECTURE: Unverified hypothesis.
- UNVERIFIED: Claimed but not yet checked.
- REFUTED: Shown to be incorrect.
- BLOCKED: Cannot proceed due to missing information or technical obstacle.


## H16-R01 — Computational Research on Quadratic Limit Cycles

Branch: research/h16-r01-bifurcation. Directory: research/H16-R01/.
Research question: does varying lambda (eps=-1e-3, delta=-0.1 fixed) cause the
Yu–Zeng (2020) cycles LC1 (rho>1) and LC2 (rho<1) to collide in a saddle-node
of limit cycles (D=0 and dD/dy=0, i.e. rho=1)?

- NUMERICALLY REPRODUCED: four Yu–Zeng cycles on section x=0, dx/dt<0, with
  corrected parameters lambda=-2e-8, epsilon=-1e-3, delta=-0.1 (LC1..LC4 as
  tabulated in M06.02).
- REPRODUCED (independent Floquet verification): multiplier rho computed three
  ways — variational equation (dP/dy0=m11), divergence/Liouville
  (rho=exp(int div f dt)), finite difference of P. rho_var = rho_div exactly
  (Liouville's theorem) for LC1-LC3; rho_fd agrees to step error (~6e-10).
  LC4's rho_var disagrees with rho_div (rho_div matches the published
  |multiplier|=1.1699e-4; **RESOLVED in H16-R02 Phase 1**: integration accuracy
  artifact — h=0.001 flipped the sign of m11; at h=0.0002, dps=50, m11 =
  exp(gT) = det(M) ≈ 1.170e-4, matching the published value. Liouville error
  = 1.85e-9 confirms consistency.)
- NUMERICAL OBSERVATION (convergence): LC2 h-refinement at dps=30
  (h=0.002/0.001/0.0005) gives identical y* — converged, not false confidence.
- NUMERICAL OBSERVATION (conditioning): root uncertainty = |residual|/|rho-1|;
  LC1 cond=1.17e7 (root_uncert 1.18e-9), LC2 cond=3.77e6 (root_uncert 1.37e-10).
- NUMERICAL OBSERVATION / NEGATIVE RESULT (saddle-node scan, lambda in
  [-2e-8, -1.8e-8]): LC1 rho-1 increases (+8.53e-8 -> +9.09e-8, AWAY from 1);
  LC2 rho-1 increases toward 0 (-2.65e-7 -> -2.60e-7, toward 1 from below);
  dy stays ~2.4e-3 (no collision). They require opposite lambda directions to
  reach rho=1. NO saddle-node detected; hypothesis not supported.
- NOVELTY UNESTABLISHED: no candidate saddle-node parameter value was found,
  so there is nothing to novelty-check. No result is presented as a novel
  advance on Hilbert's sixteenth problem (no-fabrication rule).
- BLOCKED: rigorous interval certification (CAPD/MPFR validated integrators
  unavailable; see Galias & Tucker 2022 precedent). Results are high-precision
  floating-point, not interval-certified.
- All data, scripts and figures under research/H16-R01/ (report.md,
  literature_review.md, math_formulation.md, methodology.md, src/, results/,
  figures/).


## H16-R02 — Numerical Integrity and Symbolic Bifurcation Analysis

Branch: research/h16-r02-numerical-integrity. Directory: research/H16-R02/.

- RESOLVED (LC4 Floquet discrepancy): The variational-equation multiplier
  (m11 = -1.69e-4) disagreed with the divergence/Liouville multiplier
  (exp(gT) = +1.16e-4) for LC4. h-refinement at dps=50 showed the discrepancy
  was an integration accuracy artifact: h=0.001 gave the wrong sign; at
  h=0.0002, m11 = exp(gT) = det(M) ≈ 1.170e-4 (Liouville error = 1.85e-9),
  matching the published |multiplier| = 1.1699e-4. Validates the weakness that
  higher precision without better integration accuracy creates false confidence.

- EXACTLY VERIFIED (symbolic focal quantities): Computed C4, C6, C8 symbolically
  for the Bautin normal form. At Yu–Zeng quadratic slice (lam=0, eps=-1e-3,
  delta=-0.1): C4 = 1/50, C6 = -45364667/750000, C8 = 23709250574135017/
  180000000000. The discriminant of the truncated radial normal form
  g(u) = lam/2 + C4·u/2 + C6·u²/2 + C8·u³/2 is negative for all real lam
  (complex roots) — no saddle-node predicted by the truncated form.

- NUMERICAL OBSERVATION / NEGATIVE RESULT (saddle-node scan, 2-parameter):
  Continued LC1 and LC2 across a 12-point (eps, delta) grid around the Yu–Zeng
  point (lam fixed at -2e-8). LC1 crosses rho=1 as delta → more negative
  (Hopf bifurcation at approx eps=-1e-3, delta≈-0.17). LC2 crosses rho=1 as
  eps → more negative (Hopf bifurcation at approx eps≈-2.2e-3, delta=-0.1).
  These are separate Hopf bifurcations at different parameter points — no
  saddle-node (requires rho1=rho2=1 at the same point). LC1-LC2 separation
  dy ≈ 0.00242357 is constant — cycles never approach.

- EXACTLY VERIFIED (Songling C4 = 0): At Shi's parameters (lam=-1e-250,
  eps=-1e-52, delta=-1e-13), C4 = 0 exactly (second-order weak focus).
  C6 ≈ -4e-9, C8 ≈ 0.89. Cycle radii scale as r ~ |lam|^(1/4) ≈ 3e-63,
  explaining the reported 1e-64 scale. Direct integration infeasible (~1e64
  steps required); normal-form + asymptotic analysis recommended.

- BLOCKED (validated numerics tooling): CAPD, MPFR Python binding, and
  interval ODE libraries are NOT available. Only mpmath.iv (interval arithmetic,
  no rigorous ODE error bounds) and system libmpfr.so.6 (C library, no Python
  binding) are present. High-precision results are NOT interval-certified.

- FEASIBILITY STUDY (DSP transfer): Weak-focus normal form, quadratic vector
  fields, multiple limit cycles, parameter continuation, and discretization
  verification are transferable to nonlinear audio DSP. Critical requirement:
  discretization must preserve the continuous-time bifurcation structure. No
  MontroneDSP instruments modified.

- All data, scripts and figures under research/H16-R02/ (report.md,
  literature_review.md, math_formulation.md, methodology.md, src/, results/,
  figures/, notes/).
