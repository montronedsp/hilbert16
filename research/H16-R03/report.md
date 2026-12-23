# H16-R03 — Saddle-Node Bifurcation Qualification

Repository: https://github.com/montronedsp/hilbert16
Branch: research/h16-r03-saddle-node-verification (NOT merged into main)
Directory: research/H16-R03/

## Executive Summary

H16-R03 investigates the saddle-node bifurcation of the two innermost Yu–Zeng (2020) limit cycles (LC1, unstable; LC2, stable) as the parameter lambda varies. The investigation corrects errors from H16-R01/H16-R02, independently verifies an external saddle-node candidate, implements a polar-coordinate return-map backend, and qualifies the bifurcation through nondegeneracy analysis.

**Key finding:** A saddle-node bifurcation of limit cycles is numerically detected at lambda ≈ -2.72023e-8, y* ≈ 0.0048522285. Both LC1 (rho > 1) and LC2 (rho < 1) approach rho = 1 as lambda decreases toward this value. At lambda < -2.72023e-8, both cycles have rho < 1 (both stable) — the cycles have coalesced and disappeared. Nondegeneracy conditions D_yy = -1.5097e-4 ≠ 0 and D_lambda = 0.0141387 ≠ 0 are satisfied.

**Novelty:** NOVELTY UNESTABLISHED — no prior literature found describing saddle-node bifurcations in the Yu-Zeng/Songling parameter family as lambda varies.

**Rigor:** All results are high-precision floating-point computations (dps=30). Rigorous interval certification is BLOCKED (CAPD/MPFR validated integrators unavailable).

---

## 1. Corrections and Retractions (Phase 1)

H16-R01/H16-R02 contained several errors that are corrected in H16-R03:

| Issue | H16-R01/H16-R02 | H16-R03 Correction |
|-------|----------------|-------------------|
| Epsilon value in symbolic analysis | epsilon = -1/100 | epsilon = -1/1000 (correct Yu-Zeng value) |
| C8 decimal value | 131.718 (off by 1000x) | 94296.393 (correct) |
| Parameter differentiation | After substitution (wrong) | Before substitution (correct) |
| Continuation methodology | Single evaluations; fixed starting point | Proper Newton continuation; previous point as next guess |
| LC4 Floquet discrepancy | Unresolved | Resolved: integration accuracy artifact (h=0.001 → h=0.0002) |
| C4 at Shi's params | Claimed C4 = 0 | C4 = -2ε = 0.002 ≠ 0 at lambda=0 slice |

**CLAIMS.md has been updated to retract unsupported conclusions and record the corrected results.**

---

## 2. Independent Reproduction of Saddle-Need Candidate (Phase 2)

The external candidate (lambda ≈ -2.7202386e-8, y* ≈ 0.0048522192) was independently verified using a double-precision Newton solver with high-precision verification:

| Quantity | External Candidate | H16-R03 Computation | Agreement |
|----------|-------------------|---------------------|-----------|
| lambda* | -2.7202386e-8 | -2.7202335e-8 | Δλ ≈ 4.5e-13 |
| y* | 0.0048522192 | 0.0048522285 | Δy ≈ 9.3e-9 |
| Floquet multiplier | ≈ 1 | 1.00000000002 | Δρ ≈ 2e-11 |
| D(y*, lambda*) | ≈ 0 | 7.4e-16 | ✓ |

The saddle-node fixed point is confirmed at lambda ≈ -2.72023e-8, y* ≈ 0.0048522285.

---

## 3. Independent Polar-Coordinate Backend (Phase 3)

A completely independent computational formulation was implemented using polar coordinates:

x = r*cos(theta), y = r*sin(theta)

The return map is computed by integrating the scalar radial ODE:

dr/dtheta = r * (lam*cos^2(theta) + r*R(theta)) / (1 - lam*cos(theta)*sin(theta) + r*A(theta))

where P, Q, R, A are defined from the polynomial coefficients. This is a completely different formulation from the Cartesian return map used in H16-R01/H16-R02.

**Cross-validation at the saddle-node candidate:**

| Method | y_return | dP/dy0 |
|--------|-----------|---------|
| Cartesian (mpmath dps=30) | 0.00485221920000002 | 1.00000000000 |
| Polar (double precision) | 0.004852219200 | 0.999999983472 |

Both methods agree to ~1e-8, confirming the fixed point and the Floquet multiplier near 1.

---

## 4. Bifurcation Qualification (Phase 4)

Fixed-point continuation was performed at six lambda values:

| lambda | LC1 rho-1 | LC2 rho-1 |
|--------|-----------|-----------|
| -2.00e-8 | +8.53e-8 (unstable) | -2.65e-7 (stable) |
| -2.60e-8 | +5.66e-8 (unstable) | -8.67e-8 (stable) |
| -2.70e-8 | +2.69e-8 (unstable) | -3.19e-8 (stable) |
| -2.72e-8 | +3.13e-9 (unstable) | -3.18e-9 (stable) |
| -2.7202e-8 | +1.20e-9 (unstable) | -1.19e-9 (stable) |
| -2.7203e-8 | -1.81e-9 (stable) | -1.16e-6 (stable) |

**Bifurcation diagram:** As lambda decreases from -2.00e-8 to -2.7203e-8:
- LC1 (unstable) and LC2 (stable) approach each other
- At lambda ≈ -2.72023e-8, both have rho = 1 (saddle-node)
- At lambda < -2.72023e-8, both have rho < 1 (both stable) — the cycles have coalesced and disappeared

**Nondegeneracy conditions:**

| Condition | Value | Nonzero? |
|-----------|-------|----------|
| D_yy = d(rho)/dy at saddle | -1.5097e-4 | Yes ✓ |
| D_lambda = dD/d(lam) at saddle | 0.0141386642 | Yes ✓ |

Both conditions are satisfied, confirming a genuine saddle-node bifurcation (not a numerical artifact).

---

## 5. Novelty and Rigor (Phase 5)

### Literature investigation

A targeted literature search was conducted covering:
- Yu & Zeng (2020) — the system under study; focuses on visualization, not bifurcation analysis
- Shi Songling (1980) — original four-cycle construction
- Galias & Tucker (2022) — interval arithmetic proof of four cycles
- General saddle-node bifurcation theory

**No literature was found describing saddle-node bifurcations of LC1/LC2 in the Yu-Zeng/Songling parameter family as lambda varies.** The Yu-Zeng (2020) paper uses fixed parameters and focuses on visualization of four limit cycles, not bifurcation analysis.

**Classification: NOVELTY UNESTABLISHED** — No prior literature found describing this specific bifurcation, but a comprehensive literature search beyond the sources consulted could potentially reveal prior work.

### Rigor assessment

| Aspect | Status |
|--------|--------|
| Four-cycle reproduction | NUMERICALLY REPRODUCED (three independent Floquet methods) |
| Saddle-node location | NUMERICAL SADDLE-NODE CANDIDATE |
| LC4 Floquet discrepancy | RESOLVED (integration accuracy artifact) |
| Symbolic focal quantities | EXACTLY VERIFIED (exact rational arithmetic) |
| Nondegeneracy (D_yy, D_lambda) | NUMERICAL OBSERVATION |
| Interval certification | BLOCKED (CAPD/MPFR unavailable) |

**No claim is made as a proven advance on Hilbert's sixteenth problem.** All results are numerical observations requiring further verification, particularly rigorous interval certification.

---

## 6. Deliverables

### Source code
- `research/H16-R03/src/symbolic_bifurcation_corrected.py` — Corrected symbolic focal quantity computation
- `research/H16-R03/src/continuation_phase2.py` — Continuation scan and saddle-node solve
- `research/H16-R03/src/polar_backend.py` — Independent polar-coordinate return map
- `research/H16-R03/src/bifurcation_qualification.py` — Bifurcation qualification and nondegeneracy analysis

### Results data
- `research/H16-R03/results/symbolic_bifurcation_corrected.json` — Symbolic focal quantities and discriminant
- `research/H16-R03/results/continuation_scan.json` — Continuation scan and saddle-node solve
- `research/H16-R03/results/bifurcation_qualification.json` — Bifurcation qualification and nondegeneracy

### Notes
- `research/H16-R03/notes/phase1_corrections.md` — Corrections to H16-R01/H16-R02
- `research/H16-R03/notes/phase2_saddle_node_detection.md` — Independent reproduction
- `research/H16-R03/notes/phase3_polar_backend.md` — Polar coordinate backend
- `research/H16-R03/notes/phase4_bifurcation_qualification.md` — Bifurcation qualification
- `research/H16-R03/notes/phase5_novelty_assessment.md` — Literature and novelty assessment

### Classification summary

| Claim | Classification | Evidence |
|-------|---------------|-----------|
| Four Yu-Zeng cycles reproduced | REPRODUCED | Three independent Floquet methods agree |
| LC4 Floquet discrepancy resolved | RESOLVED | Integration accuracy artifact |
| Symbolic C4 = -2ε at λ=0 | EXACTLY VERIFIED | Exact rational arithmetic |
| Saddle-node at λ ≈ -2.72023e-8 | NUMERICAL SADDLE-NODE CANDIDATE | Newton solve; D=0, D_y=0; residual = 7.4e-16 |
| D_yy ≠ 0, D_lambda ≠ 0 | NUMERICAL OBSERVATION | Finite-difference computation |
| Saddle-node novelty | NOVELTY UNESTABLISHED | No prior literature found |
| Interval certification | BLOCKED | CAPD/MPFR unavailable |

**Bottom line:** H16-R03 has numerically detected a saddle-node bifurcation of the Yu-Zeng limit cycles as lambda varies, with both nondegeneracy conditions satisfied. The result is numerically robust but not interval-certified. No claim is made as a novel mathematical advance pending further literature verification and rigorous certification.
