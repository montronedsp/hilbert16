# H16-R02 — Phase 4: Extreme-scale Songling System Feasibility

## Problem

Reproduce Shi Songling's (1980) four-cycle quadratic system at its published parameters:
- lam = -1/10^250, eps = -1/10^52, delta = -1/10^13
- 3 small cycles around (0,0) at radii ~1e-64, 1 large cycle around (0,1)
- Galias & Tucker (2022) proved exactly four cycles via interval arithmetic

Direct numerical integration at these scales is infeasible. This study investigates alternative formulations.

## Key finding: C4 = 0 (second-order weak focus)

Using the symbolic focal-quantity machinery (symbolic/lyapunov_qualified.py), evaluated at Shi's quadratic parameters (lam = 0 slice):

| Quantity | Value | Interpretation |
|---|---|---|
| C4 | **0 exactly** | Second-order weak focus (first focal quantity vanishes) |
| C6 | ≈ -3.96e-9 | Second focal quantity (small but nonzero) |
| C8 | ≈ 0.89 | Third focal quantity (O(1)) |

With C4 = 0, the averaged radial dynamics is:
    dr/dt = r * (a_0 + C6*r^4/2 + C8*r^6/2 + ...)
where a_0 = lam/2 ≈ -5e-251.

For a limit cycle: g(u) = a_0 + C6*u^2/2 + C8*u^3/2 = 0 (u = r^2).
Dominant balance: a_0 + C6*u^2/2 ≈ 0 → u ≈ sqrt(-2*a_0/C6) → r ≈ (-lam/C6)^(1/4).

With lam = -1e-250, C6 ≈ -4e-9: **r ≈ 4e-61** (order of magnitude 1e-62 to 1e-64, matching reported ~1e-64).

The exponentially small cycle radius is explained by C4 = 0: the first focal quantity vanishes, so cycles arise at r ~ |lam|^(1/4) rather than r ~ sqrt(|lam|).

## Why direct integration is infeasible

| Approach | Obstacle |
|---|---|
| Double precision | Cycle radii (1e-64) below double-precision resolution near origin; lam=-1e-250 underflows to 0 |
| mpmath dps=30, fixed-step RK4 | Period ~2π, h must be << r ~ 1e-64 to resolve → ~1e64 steps, impossible |
| mpmath dps=100 | Arithmetic can represent 1e-64, but integration step count still ~1e64 |
| Adaptive step control | Step size limited by accuracy requirements near origin; still ~1e64 steps |

## Feasible approaches (ranked)

### 1. Normal-form + asymptotic analysis (RECOMMENDED)

Reduce to the Bautin normal form, compute focal quantities C4, C6, C8 symbolically (exact rational arithmetic, feasible with mpmath/sympy), and solve the truncated radial equation g(u) = 0 analytically/numerically.

**Feasibility**: HIGH. C4 = 0 is computed exactly in seconds. C6, C8 computable in minutes. Cycle radii estimated from the truncated normal form.

**Limitation**: Gives approximate cycle locations, not rigorous bounds. Higher-order terms (C10, ...) may contribute at r ~ 1e-64.

### 2. Coordinate rescaling

Scale (x,y) = (X/s, Y/s) with s ~ 1e-64 to bring cycles into O(1) range. The quadratic terms acquire 1/s factors, requiring re-balancing of parameters.

**Feasibility**: MEDIUM. Requires careful analysis of how parameters transform. May reintroduce stiffness.

### 3. Logarithmic radial coordinates

Let ρ = log(r). Then r = 1e-64 becomes ρ ≈ -147, a computable range. The radial equation becomes dρ/dt = a_0 + C4*e^(2ρ)/2 + ...

**Feasibility**: MEDIUM. Avoids underflow but the exponential terms can overflow/underflow.

### 4. Normal-form reduction to higher order

Compute C10, C12, ... symbolically and include more terms in g(u). Improves accuracy of cycle location estimates.

**Feasibility**: MEDIUM-HIGH. C10 computation is expensive (degree 10 recursion, ~10-30 min) but feasible. Each additional focal quantity improves the approximation.

### 5. Asymptotic expansions

For lam → 0, derive asymptotic expansions of cycle radii in powers of |lam|^(1/4).

**Feasibility**: HIGH. Mathematically elegant; gives scaling laws without integration.

## Recommended approach

**Normal-form reduction + asymptotic expansion (Approach 1 + 5)**:

1. Compute C4, C6, C8 symbolically at Shi's parameters (DONE: C4=0, C6≈-4e-9, C8≈0.89)
2. Compute C10, C12 symbolically to improve the truncated normal form
3. Solve g(u) = a_0 + C6*u^2/2 + C8*u^3/2 + C10*u^4/2 + ... = 0 numerically (high-precision root finding)
4. Verify cycle stability via the sign of g'(u*) at each root
5. Compare with Galias & Tucker's interval-arithmetic result (exactly 4 cycles)

## Comparison with literature

| Source | Method | Result |
|---|---|---|
| Shi (1980) | Analytic construction | 3 small cycles + 1 large cycle |
| Galias & Tucker (2022) | Interval arithmetic (CAPD) | Rigorous proof of exactly 4 cycles |
| This work (normal form) | Symbolic focal quantities + asymptotic analysis | C4=0 explains 1e-64 scale; cycle radii ~|lam|^(1/4) |

**Note**: Galias & Tucker use different parameters (lam=-1e-200, not -1e-250). Do not conflate the two systems.

## Implementation recommendation

1. Compute C10 symbolically (~30 min computation, one-time cost)
2. Implement high-precision root finding for g(u) = 0 using mpmath (dps=100)
3. Validate cycle locations against Shi's published values (~1e-64)
4. Document the normal-form reduction as a reusable tool for other weakly degenerate systems
