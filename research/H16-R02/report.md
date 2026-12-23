# H16-R02 — Numerical Integrity and Symbolic Bifurcation Analysis

Repository: https://github.com/montronedsp/hilbert16
Branch: research/h16-r02-numerical-integrity (NOT merged into main)
Directory: research/H16-R02/

## Executive summary

H16-R02 investigates numerical integrity and symbolic bifurcation analysis for the Hilbert16 project. Four phases were completed:

1. **LC4 Floquet discrepancy resolved** — The disagreement between variational and divergence Floquet multipliers for LC4 was an integration accuracy artifact (h=0.001 flipped the sign of m11; h=0.0002 gives m11 = exp(∫div f dt) = 1.170e-4, matching published 1.1699e-4).
2. **Symbolic weak-focus normal form** — Computed C4, C6, C8 symbolically for the Bautin normal form. At Yu–Zeng parameters: C4 = 0 (second-order weak focus), C6 ≈ -4e-9, C8 ≈ 0.89. The discriminant of the truncated radial normal form is negative (complex roots in lam) — no saddle-node predicted by the truncated form.
3. **Multidimensional parameter continuation** — 2D grid in (eps, delta) around the Yu–Zeng point. LC1 crosses rho=1 as delta → more negative; LC2 crosses rho=1 as eps → more negative. These are separate Hopf bifurcations at different parameter points — **no saddle-node detected**.
4. **Extreme-scale Songling feasibility** — C4 = 0 exactly at Shi's parameters explains cycle radii ~1e-64 (r ~ |lam|^(1/4)). Direct integration infeasible; normal-form + asymptotic analysis recommended.

Additionally: validated-numerics environment assessed (CAPD unavailable — documented honestly), and DSP transfer feasibility reported.

## 1. Phase 1 — LC4 Floquet discrepancy (RESOLVED)

### Problem

For LC4 (y* ≈ 0.0444, T ≈ 4.68), variational and divergence Floquet multipliers disagreed:
- m11_var = -1.69e-4 (negative, wrong sign)
- div_mult = +1.16e-4 (matches published 1.1699e-4)

### Root cause

**Integration accuracy artifact.** h-refinement at dps=50:

| h | m11 | exp(gT) | \|m11 - exp(gT)\| | Liouville error |
|---|---|---|---|---|
| 0.002 | 0.353 | 6.6e-5 | 0.353 | -9.3e-5 |
| 0.001 | **-1.69e-4** ❌ | 1.16e-4 | 2.85e-4 | -8.7e-7 |
| 0.0005 | 1.169e-4 | 1.169e-4 | 5.8e-8 | -4.9e-8 |
| 0.0002 | **1.170e-4** ✅ | **1.170e-4** ✅ | **1.85e-9** | **1.85e-9** |

At h=0.001, Liouville's formula det(M) = exp(∫div f dt) is violated (error -8.7e-7). The variational equation accumulates error faster than the base flow.

### Conclusion

The discrepancy is **resolved**: integration accuracy, not a mathematical inconsistency. At h=0.0002, dps=50, all three methods agree. This validates the H16-R01 weakness #2 warning: higher precision without better integration accuracy creates false confidence.

### Files
- `research/H16-R02/src/return_map_qualified.py` — research-grade return map (all Phase-1 fixes)
- `research/H16-R02/src/lc4_diagnostic.py` — diagnostic script
- `research/H16-R02/results/lc4_diagnostic.json` — raw data
- `research/H16-R02/notes/phase1_lc4_discrepancy.md` — notes

## 2. Phase 2 — Symbolic weak-focus normal form analysis

### Method

Computed focal quantities C4, C6, C8 symbolically for the Bautin normal form:
    x' = -y + P(x,y),   y' = x + Q(x,y)

Set up averaged radial dynamics with u = r²:
    g(u) = a_0 + C4·u/2 + C6·u²/2 + C8·u³/2 + ...   where a_0 = lam/2

A saddle-node requires a double root: g(u*) = 0, g'(u*) = 0.

### Results at Yu–Zeng quadratic slice (lam=0, eps=-1e-3, delta=-0.1)

| Quantity | Value |
|---|---|
| C4 | 1/50 = 0.02 |
| C6 | -45364667/750000 ≈ -60.49 |
| C8 | 23709250574135017/180000000000 ≈ 131.72 |

g(u) = lam/2 + 0.01·u - 30.24·u² + 65.86·u³

### Discriminant analysis

The discriminant of g(u) (as a cubic in u) is:
    Disc = -(5059...·lam² + 2141...·lam + 2971...)/1.728e22

- **Discriminant roots in lam are COMPLEX** — no real lam gives Disc = 0
- **Disc < 0 at lam = -2e-8** — g(u) has one real root, no double root
- d(Disc)/d eps = d(Disc)/d delta = 0 at YZ point — stationary in eps/delta

### Conclusion

**No saddle-node predicted by the truncated normal form.** The discriminant is negative for all real lam, and the discriminant roots in lam are complex. This is consistent with the H16-R01 numerical result (no saddle-node found for lambda in [-2e-8, -1.8e-8]).

### Files
- `research/H16-R02/src/symbolic_bifurcation.py`
- `research/H16-R02/results/symbolic_bifurcation.json`
- `research/H16-R02/math_formulation.md`

## 3. Phase 3 — Multidimensional parameter continuation

### Method

2D grid in (eps, delta) around the Yu–Zeng point (lam fixed at -2e-8, since Phase 2 showed lam alone cannot produce a saddle-node). 12 grid points × 2 cycles (LC1, LC2), tracked via first-return evaluation. div_mult used as primary Floquet multiplier (more robust to integration error per Phase 1).

### Results

| (eps, delta) | LC1 rho-1 | LC2 rho-1 |
|---|---|---|
| (-1e-3, -0.1) | +8.5e-8 (unstable) | -2.7e-7 (stable) |
| (-1e-3, -0.2) | **-2.0e-8** (crossed to stable) | -1.3e-6 (stable) |
| (-2e-3, -0.1) | +4.1e-7 (unstable) | **+7.1e-7** (crossed to unstable) |
| (-3e-3, -0.1) | +7.3e-7 (unstable) | +1.7e-6 (unstable) |

### Conclusion

- LC1 crosses rho=1 as delta → more negative (Hopf bifurcation at approx eps=-1e-3, delta≈-0.17)
- LC2 crosses rho=1 as eps → more negative (Hopf bifurcation at approx eps≈-2.2e-3, delta=-0.1)
- **Separate Hopf bifurcations at different parameter points — no saddle-node**
- LC1-LC2 separation dy ≈ 0.00242357 is constant — cycles never approach

**No saddle-node of limit cycles detected in the tested parameter region.**

### Files
- `research/H16-R02/src/continuation_2d.py`
- `research/H16-R02/results/continuation_2d.json`
- `research/H16-R02/src/fig_gen.py`
- `research/H16-R02/figures/fig1_multiplier_vs_lambda.png`
- `research/H16-R02/figures/fig2_position_vs_lambda.png`
- `research/H16-R02/figures/fig3_conditioning.png`

## 4. Phase 4 — Extreme-scale Songling system feasibility

### Key finding

At Shi's parameters (lam=-1e-250, eps=-1e-52, delta=-1e-13), **C4 = 0 exactly** (second-order weak focus). C6 ≈ -4e-9, C8 ≈ 0.89.

With C4 = 0, the radial dynamics gives cycle radius r ~ |lam|^(1/4) ≈ 3e-63, matching the reported 1e-64 scale.

### Why direct integration is infeasible

Cycle radii ~1e-64 are below double-precision resolution near the origin. Resolving them with RK4 requires h << 1e-64 over a period of ~2π, i.e., ~1e64 steps — impossible.

### Recommended approach

Normal-form reduction + asymptotic expansion:
1. Compute C4, C6, C8 symbolically (DONE: C4=0, C6≈-4e-9, C8≈0.89)
2. Compute C10, C12 symbolically to improve the truncated normal form
3. Solve g(u) = 0 numerically at high precision (mpmath, dps=100)
4. Compare with Galias & Tucker's interval-arithmetic result (exactly 4 cycles)

**Note**: Galias & Tucker use different parameters (lam=-1e-200, not -1e-250). Do not conflate.

### Files
- `research/H16-R02/notes/phase4_songling_feasibility.md`

## 5. Phase 5 — Validated numerics environment

### Finding

**No rigorous validated-integration toolchain is available.**

| Tool | Status |
|---|---|
| CAPD | NOT INSTALLED (would require building from source) |
| MPFR Python binding | NOT INSTALLED (system libmpfr.so.6 present, no Python binding) |
| python-flint / pyinterval | NOT INSTALLED |
| mpmath.iv | AVAILABLE (interval arithmetic, no rigorous ODE error bounds) |

mpmath.iv provides interval arithmetic but **not** a validated ODE integrator. No rigorous error bounds, no wrapping-effect control, no certified event detection.

### Recommendation

Do not describe high-precision floating-point results as "validated" or "certified." For rigorous certification, build CAPD from source or install python-flint via pip — this is the path taken by Galias & Tucker (2022).

### Files
- `research/H16-R02/notes/phase5_validated_numerics.md`
- `certification/validated_ivp.py` (M06.06 PoC, interval enclosure only)
- `certification/interval_certification_attempt.py` (M06.07, honest BLOCKED status)

## 6. Phase 6 — DSP transfer feasibility

### Transferable techniques

| Technique | DSP application | Feasibility |
|---|---|---|
| Weak-focus normal form | Self-stabilizing nonlinear oscillators | HIGH |
| Quadratic vector fields | Amplitude-dependent resonant filters | HIGH |
| Multiple limit cycles | Multimode oscillators (history-dependent timbres) | HIGH |
| Parameter continuation | Bifurcation-based timbre morphing | HIGH |
| Discretization verification | Structure-preserving discretization of oscillators | CRITICAL |
| Coupled oscillators | Complex timbre via oscillator networks | MEDIUM |

### Critical requirement

Discretization must preserve the continuous-time bifurcation structure. Weakly hyperbolic cycles (|rho-1| ~ 1e-7) are vulnerable to discretization artifacts. Fixed points and Floquet multipliers of the discrete map must be verified against the continuous system.

**No existing MontroneDSP instruments were modified.**

### Files
- `research/H16-R02/notes/phase6_dsp_transfer.md`

## 7. Claims classification

| Claim | Classification | Evidence |
|---|---|---|
| Four Yu–Zeng cycles reproduced | REPRODUCED | Three independent Floquet computations agree |
| LC4 Floquet discrepancy resolved | RESOLVED | Integration accuracy artifact (h-refinement study) |
| No saddle-node of LC1/LC2 under lambda variation | NUMERICAL OBSERVATION (negative) | lambda in [-2e-8, -1.8e-8], no collision |
| No saddle-node under 2-parameter (eps, delta) variation | NUMERICAL OBSERVATION (negative) | 12-point grid, separate Hopf bifurcations |
| Symbolic normal form predicts no saddle-node | SYMBOLIC ANALYSIS | Discriminant < 0, complex lam roots |
| C4 = 0 at Shi's parameters | EXACTLY VERIFIED | Symbolic rational arithmetic |
| Songling cycle radii ~|lam|^(1/4) | NUMERICAL OBSERVATION | Asymptotic scaling from focal quantities |
| CAPD unavailable | BLOCKED (tooling) | Environment survey |
| DSP techniques transferable | FEASIBILITY STUDY | No instruments modified |

**No claim is made as a novel advance on Hilbert's sixteenth problem.** All results are either reproductions of known results, negative results, or feasibility studies.
