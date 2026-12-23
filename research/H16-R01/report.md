# H16-R01 — Concise Research Report

Repository: https://github.com/montronedsp/hilbert16
Branch: research/h16-r01-bifurcation
Directory: research/H16-R01/

## 1. Mathematical question investigated

Does varying the parameter lambda (with epsilon = -1e-3, delta = -0.1 fixed)
cause the two innermost Yu–Zeng (2020) limit cycles LC1 (unstable, rho > 1)
and LC2 (stable, rho < 1) to approach one another and undergo a saddle-node
bifurcation of limit cycles — i.e. a point where the Poincare-return
displacement D(y, lambda) = 0 and dD/dy = 0 (equivalently rho = dP/dy = 1)
at the same (y, lambda)?

This is a research hypothesis, not an assumed outcome. Hilbert's sixteenth
problem itself is not attacked directly.

## 2. What was independently established

### Reproduction (REPRODUCED)
The four Yu–Zeng (2020) limit cycles on the section x = 0, dx/dt < 0 were
reproduced with the corrected parameters lambda = -2/10^8,
epsilon = -1/1000, delta = -1/10 (M06.01 primary-source audit fixed a
transcription error, lambda = -1/108 -> -2/10^8):

| Cycle | y* | T | |multiplier| | stable |
|-------|----|----|------|--------|
| LC1 | 0.003453634519 | 6.282282 | 1.0000000853 | No |
| LC2 | 0.005877200559 | 6.280360 | 0.9999997349 | Yes |
| LC3 | 0.030571249403 | 6.021859 | 1.0041556297 | No |
| LC4 | 0.044427142099 | 4.678047 | 1.1699e-04 | Yes |

LC1 (rho - 1 = +8.53e-8) and LC2 (rho - 1 = -2.65e-7) are weakly hyperbolic
and straddle rho = 1 with opposite stability — the setup for a possible
saddle-node.

### Independent Floquet verification
The multiplier rho was computed three independent ways:
- variational equation (dP/dy0 = m11),
- divergence/Liouville (rho = exp(int div f dt)),
- finite difference of P.

Result: rho_var = rho_div exactly (Liouville's theorem) for LC1–LC3;
rho_fd agrees to the finite-difference step error (~6e-10). This is an
independent confirmation, not a restatement.

### Convergence study
h-refinement at dps = 30 (h = 0.002, 0.001, 0.0005) gives identical y* for
LC2, so the computation is converged and the high precision is not false
confidence.

### Conditioning analysis
Root uncertainty estimated as |residual| / |rho - 1|:
LC1: 1.18e-9 (cond 1.17e7); LC2: 1.37e-10 (cond 3.77e6). Small residuals
are correctly interpreted through the weak hyperbolicity.

## 3. What remains numerical rather than rigorous

Everything. No CAPD/MPFR validated integrator is available in this
environment (M06.06/M06.07 BLOCKED on tooling), so the results are
high-precision floating-point computations, NOT interval-certified. The
saddle-node search is a numerical scan over a finite lambda grid, not a
proof of absence. LC4's variational multiplier disagrees with its
divergence multiplier (rho_div matches the published value); the source of
the discrepancy (section-crossing subtlety for the outer cycle) is noted
but not resolved.

## 4. Is the finding already known

- Four limit cycles in quadratic systems: KNOWN (Shi 1980 / Chen-Wang 1979,
  H(2) >= 4; Galias & Tucker 2022 proved the Songling system has exactly
  four via interval arithmetic). The Yu–Zeng (2020) four-cycle result is
  being REPRODUCED here, not claimed as new.
- Bautin's theorem (quadratic weak focus order <= 3): KNOWN.
- Saddle-node of limit cycles (rho = 1, D = D_y = 0): classical, well
  established.
- A saddle-node of the Yu–Zeng LC1/LC2 under lambda variation: NOT found in
  the literature search; but also NOT found numerically here.

## 5. Evidence supporting potential originality

None positive. The saddle-node investigation returned NEGATIVE: as lambda
increases from -2e-8 to -1.8e-8, LC1's rho - 1 increases
(+8.53e-8 -> +9.09e-8, moving AWAY from 1) while LC2's increases toward 0
(-2.65e-7 -> -2.60e-7, toward 1 from below); they require OPPOSITE lambda
directions to reach rho = 1 and remain spatially separated (dy ~ 2.4e-3,
movement ~1e-11 per 1e-9 lambda). No collision at rho = 1 at the same y.
No candidate (rho1 = rho2 = 1 at same y) exists to novelty-check.

Per the project's no-fabrication rule, no result is presented as a novel
advance on Hilbert's sixteenth problem.

## 6. What would be required to convert this into a publishable result

- A rigorous interval certification of at least two distinct cycles within
  explicitly defined section intervals (CAPD / validated Taylor integration;
  unavailable here — see Galias & Tucker 2022 for the precedent).
- If a saddle-node were suspected: rigorous localization of a double limit
  cycle (D = D_y = 0, D_yy != 0, D_lambda != 0) via interval Newton/Krawczyk,
  plus a bifurcation diagram over a wider parameter range and a comparison
  with the published literature on quadratic saddle-nodes of cycles.
- A literature-monograph-level check that the specific lambda-dependence of
  the Yu–Zeng cycles is not already documented.

## Bottom line

No genuinely new mathematical result emerged. H16-R01 reproduces the known
four-cycle result with stronger verification, rules out a saddle-node of
LC1/LC2 under small lambda variation (negative result, honestly reported),
and documents the tooling blocks to rigorous certification. The finding is
classified NUMERICAL OBSERVATION / negative result, with NOVELTY
UNESTABLISHED for any claimed saddle-node. Nothing here is claimed as a
proof or as an advance on Hilbert's sixteenth problem.

## Contents of research/H16-R01/

- report.md            — this report
- literature_review.md — sources and novelty assessment
- math_formulation.md  — system, return map, Floquet multipliers,
                         saddle-node conditions, conditioning
- methodology.md       — numerical methods, Phase-1 weakness fixes,
                         reproducibility
- src/return_map_qualified.py   — research-grade return map (all Phase-1 fixes)
- src/verify_flop.py, src/lc2_verify.py — Floquet verification + convergence
- src/saddle_node.py   — lambda continuation / saddle-node scan
- src/fig_gen.py       — bifurcation-diagram figures from recorded data
- data/                — raw JSON results
  - results/floquet_verification.json
  - results/lc2_verification.json
  - results/saddle_node_lambda_lean.json
- figures/
  - fig1_multiplier_vs_lambda.png   (rho - 1 vs lambda; opposite directions)
  - fig2_position_vs_lambda.png     (y* vs lambda; no collision)
  - fig3_conditioning.png           (|rho - 1| vs lambda, log scale)
