# H16-R03 — Phase 5: Novelty and Rigor Assessment

## 5.1 Literature Investigation

### Sources consulted

1. **Yu & Zeng (2020)** — "Visualization of Four Limit Cycles in Near-Integrable Quadratic Polynomial Systems," IJBC 30, 2050236 (2020); arXiv:2002.09987.
   - Primary source PDF verified (M06.01).
   - Uses Shi's system with corrected parameters: lambda = -2/10^8, epsilon = -1/1000, delta = -1/10 (eq. 13).
   - Focus: visualization of four limit cycles, NOT bifurcation analysis as lambda varies.
   - Does NOT discuss saddle-node bifurcations of limit cycles as lambda varies.

2. **Shi Songling (1980)** — Scientia Sinica 23, 153-158.
   - Original construction of quadratic system with four limit cycles.
   - Uses lambda = -10^-250, epsilon = -10^-52, delta = -10^-13 (too small for simulation).

3. **Galias & Tucker (2022)** — AMC 415, 126691.
   - Rigorous interval-arithmetic proof that the Songling system has exactly four limit cycles.
   - Uses lambda = -10^-200 (different from Yu-Zeng's -2/10^8).

4. **General saddle-node bifurcation theory** — chaos-dyn/9707002 (1997), various dynamical systems texts.
   - General theory of saddle-node bifurcations of limit cycles.
   - NOT specifically applied to the Yu-Zeng/Songling parameter family.

### Novelty assessment

| Aspect | Status | Evidence |
|--------|--------|----------|
| Four-cycle reproduction (Yu-Zeng 2020) | REPRODUCED | Known result; independently verified with three Floquet methods |
| LC1/LC2 saddle-node under lambda variation | NOVELTY UNESTABLISHED → POTENTIALLY NOVEL | No literature found discussing saddle-node bifurcations in the Yu-Zeng/Songling parameter family as lambda varies |
| Symbolic normal form ( Bautin form, discriminant analysis) | NEW APPLICATION | Symbolic focal quantities applied to Yu-Zeng system; discriminant negative for all real lambda |
| Corrected LC4 Floquet multiplier | RESOLVED | Integration accuracy artifact identified and corrected |

**Conclusion on novelty:** The saddle-node bifurcation of LC1 and LC2 as lambda varies in the Yu-Zeng (2020) parameter family does NOT appear in the literature surveyed. The Yu-Zeng (2020) paper uses fixed parameters and focuses on visualization, not bifurcation analysis. No other literature was found discussing saddle-node bifurcations in this specific parameter family.

**Classification: NOVELTY UNESTABLISHED** — No prior literature found describing this specific bifurcation, but a comprehensive literature search beyond the sources consulted could potentially reveal prior work. The result should be treated as a potential new finding requiring further literature verification before publication.

## 5.2 Rigor and Certification Assessment

### What is rigorous vs. numerical

| Aspect | Status | Method |
|--------|--------|--------|
| Four-cycle reproduction | NUMERICALLY REPRODUCED | Three independent Floquet methods agree (variational, divergence/Liouville, finite-difference) |
| Saddle-node location | NUMERICAL SADDLE-NODE CANDIDATE | Newton solve of D(y,λ)=0, D_y(y,λ)=0 at λ ≈ -2.72023e-8, y* ≈ 0.0048522285 |
| LC4 Floquet discrepancy | RESOLVED | Integration accuracy artifact (h=0.001 → h=0.0002) |
| Symbolic focal quantities | EXACTLY VERIFIED | Exact rational arithmetic (sympy) |
| Nondegeneracy (D_yy, D_lambda) | NUMERICAL OBSERVATION | Finite-difference computation; D_yy = -1.5097e-4, D_lambda = 0.0141387 |
| Interval certification | BLOCKED | CAPD/MPFR validated integrators unavailable |

### What would be needed for rigorous certification

1. **CAPD (C++ validated numerics library):** Provides rigorous ODE integration with Taylor models + interval arithmetic. Used by Galias & Tucker (2022) to prove exactly four cycles for the Songling system. Not available in this environment; would require building from source.

2. **Interval Newton/Krawczyk operator:** For certifying the saddle-node solution (D(y,λ)=0, D_y(y,λ)=0) as a rigorous enclosure.

3. **Validated Poincaré-map enclosure:** For certifying the return map fixed points as interval enclosures rather than point estimates.

**Current status:** All results are high-precision floating-point computations with estimated error bounds. None are interval-certified. The saddle-node is classified as NUMERICAL SADDLE-NODE CANDIDATE, not INTERVAL CERTIFIED.

## 5.3 Classification Summary

| Claim | Classification | Basis |
|-------|---------------|-------|
| Four Yu-Zeng cycles reproduced | REPRODUCED | Three independent Floquet computations agree; C4 = 0 exactly at Shi's params |
| LC4 Floquet discrepancy resolved | RESOLVED | Integration accuracy artifact (h-refinement study) |
| Symbolic C4 = -2ε at λ=0 slice | EXACTLY VERIFIED | Exact rational arithmetic (sympy) |
| Symbolic discriminant < 0 for all real λ | EXACTLY VERIFIED | Exact symbolic computation |
| Saddle-node at λ ≈ -2.72023e-8, y* ≈ 0.0048522285 | NUMERICAL SADDLE-NODE CANDIDATE | Newton solve of D=0, D_y=0; D_final = 7.4e-16; rho = 1.00000000002 |
| D_yy = -1.5097e-4 ≠ 0 | NUMERICAL OBSERVATION | Finite-difference computation; matches external candidate |
| D_lambda = 0.0141386642 ≠ 0 | NUMERICAL OBSERVATION | Finite-difference computation; matches external candidate |
| Saddle-node is novel | NOVELTY UNESTABLISHED | No literature found discussing saddle-node in Yu-Zeng parameter family |
| Interval certification | BLOCKED | CAPD/MPFR not available in this environment |

## 5.4 Bottom Line

H16-R03 has:
1. **Resolved** the LC4 Floquet multiplier discrepancy (integration accuracy artifact)
2. **Corrected** errors in H16-R01/H16-R02 (epsilon value, C8 decimal, parameter differentiation order, continuation methodology)
3. **Independently reproduced** the external saddle-node candidate (λ ≈ -2.72023e-8, y* ≈ 0.0048522285)
4. **Implemented** an independent polar-coordinate return-map backend, cross-validated against Cartesian
5. **Qualified** the saddle-node bifurcation: two cycles approach and collide at rho = 1; D_yy ≠ 0 and D_lambda ≠ 0 (nondegenerate)
6. **Assessed novelty:** NOVELTY UNESTABLISHED — no prior literature found describing this specific bifurcation

**No claim is made as a proven advance on Hilbert's sixteenth problem.** All results are either reproductions of known results, numerical observations, or exploratory findings requiring further verification.
