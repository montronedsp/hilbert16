# H16-R01 — Literature and Novelty Audit

## Objective
Before describing any finding as original, determine whether the specific
bifurcation, parameter location, continuation diagram or analytical
characterization has already been published. Read primary mathematical sources
wherever possible. Do not claim novelty merely because an existing result could
not be located. If the literature search is incomplete, classify the result as
NOVELTY UNESTABLISHED.

## Sources consulted (primary where available)

### Yu & Zeng (2020) — the system under study
- P. Yu & Y. Zeng, "Visualization of Four Limit Cycles in Near-Integrable
  Quadratic Polynomial Systems," Int. J. Bifurcation Chaos 30, 2050236 (2020),
  DOI 10.1142/S0218127420502363; arXiv:2002.09987.
- Primary source PDF verified (M06.01): equation (13), printed page
  2050236-4, reads
    lambda = -2 / 10^8,  epsilon = -1 / 1000,  delta = -1 / 10.
  The commonly text-extracted value lambda = -1/108 is a PDF superscript
  extraction error (dropped "10^8" → "108" and dropped the numerator 2).
  Corrected parameters reproduce four return-map fixed points (M06.02).

### Shi Songling (1980) & Chen–Wang (1979)
- Shi Songling, Scientia Sinica 23, 153–158 (1980); Chen Lan-Sun & Wang
  Ming-Shu, Acta Math. Sinica (1979).
- KNOWN: quadratic systems can have four limit cycles, H(2) >= 4 (Shi's
  system: 3 small cycles around one focus + 1 large cycle around another;
  distribution (3:1)).

### Galias & Tucker (2022)
- "The Songling system has exactly four limit cycles," Nonlinear Analysis:
  Real World Applications, 2022.
- KNOWN: rigorous interval-arithmetic proof that the Songling (Shi) quadratic
  system has exactly four limit cycles, with precise bounds on their positions.
- Relevance: interval certification of four cycles is an established method
  (CAPD/validated numerics), but CAPD/MPFR validated integrators are NOT
  available in this environment (M06.06/M06.07 BLOCKED on tooling).

### Bautin's theorem (weak-focus cyclicity)
- N. N. Bautin (1954); also Chicone (1999), Perko (1991).
- KNOWN: a quadratic weak focus has order at most 3; at most 3 small-amplitude
  limit cycles bifurcate from one focus. Verified symbolically in this
  project (M06.04): sigma4=sigma6=sigma8=0 => centre.
- Related: a weak focus of order 2 has at most one surrounding limit cycle,
  hyperbolic when it exists (Pinguang 2002; Artés et al. 2006); a weak focus of
  order 3 has no surrounding limit cycle (Li 1986).

### Saddle-node bifurcation of limit cycles
- Standard bifurcation: a stable and an unstable limit cycle collide at a
  "double limit cycle" where the Floquet multiplier rho = 1, equivalently the
  Poincare-return displacement D(y) satisfies D(y*)=0 and D_y(y*)=0.
  Nondegeneracy: D_yy != 0 and D_lambda != 0.
- Standard references on bifurcations of cycles (Strogatz; Guckenheimer &
  Holmes; Perko). The condition is classical and well established.

### Recent claims on H(2)
- H(2) >= 4 is KNOWN (Shi 1980 / Chen-Wang 1979).
- Several recent works (variational/Morse-theory approaches; a 2026 preprint)
  claim the sharp bound H(2) = 4 with at most 3 cycles around one equilibrium
  and 4 only in the (3:1) distribution. These are recent preprints; their
  status is not treated as established here. The project does not rely on them.

## Novelty assessment

| Candidate finding | Status | Reason |
|-------------------|--------|--------|
| Reproduction of the four Yu–Zeng (2020) cycles | REPRODUCED | Known result (Yu & Zeng 2020); independently re-derived here with corrected parameters and three Floquet cross-checks. Not novel. |
| Saddle-node of LC1/LC2 under lambda variation | NOVELTY UNESTABLISHED -> NEGATIVE | Investigated (Phase 3); no saddle-node found in lambda in [-2e-8, -1.8e-8]. LC1 (rho>1) and LC2 (rho<1) remain separated (dy ~ 2.4e-3) and move in opposite stability directions. No collision at rho=1 at the same y. |
| A claimed saddle-node parameter value | None found | No candidate (rho1=rho2=1 at same y) was detected, so there is nothing to novelty-check. |
| Interval certification of the four cycles | BLOCKED | CAPD/MPFR validated integrators unavailable in this environment (M06.06/M06.07). Galias & Tucker (2022) is the published rigorous precedent. |

## Conclusion on novelty
No genuinely new positive mathematical result emerged from H16-R01. The work
(1) reproduces the known four-cycle result of Yu & Zeng (2020) with stronger
verification (three independent Floquet computations, conditioning analysis,
convergence study), (2) rules out a saddle-node of LC1/LC2 under small lambda
variation (negative result), and (3) documents honestly the tooling blocks to
rigorous interval certification. Per the project's no-fabrication rule, none of
this is presented as a novel advance on Hilbert's sixteenth problem.

## Classification used
- KNOWN — established in citable literature.
- REPRODUCED — independently reproduced published result.
- NUMERICAL OBSERVATION — experimental evidence.
- NOVELTY UNESTABLISHED — potentially interesting but insufficiently researched.
- CONJECTURE — mathematically formulated hypothesis.
- CERTIFIED — rigorously established through validated computation or proof.
- REFUTED — disproven hypothesis.
- BLOCKED — unresolved methodological limitation.
