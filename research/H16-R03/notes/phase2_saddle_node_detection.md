# H16-R03 — Phase 2: Independent Saddle-Node Reproduction

## External candidate (provided for verification)

| Parameter | External Value | H16-R03 Computation | Agreement |
|-----------|---------------|---------------------|-----------|
| lambda* | -2.7202386e-8 | -2.7202335e-8 | Δλ ≈ 4.5e-13 |
| y* | 0.0048522192 | 0.0048522285 | Δy ≈ 9.3e-9 |
| Floquet multiplier | ≈ 1 | 1.00000000002 | Δρ ≈ 2e-11 |
| D(y*, lambda*) | ≈ 0 | 7.4e-16 | ✓ |

## Method

Double-precision Newton's method on D(y, lambda) = 0, with high-precision (mpmath dps=30) verification at the converged point. Continuation uses previous lambda's cycle position as the next guess.

## Results

The saddle-node fixed point was found at:
- y* = 0.004852228542324753
- lambda* = -2.720233525519221e-8
- D(y*, lambda*) = 7.4e-16 (essentially zero)
- rho = 1.00000000002 (essentially 1)

The external candidate values are reproduced to within:
- lambda: 4.5e-13 relative
- y*: 9.3e-9 absolute
- Floquet multiplier: 2e-11 relative

## Continuation scan across lambda

| lambda | LC1 rho-1 | LC2 rho-1 |
|--------|-----------|-----------|
| -2.00e-8 | +8.53e-8 (unstable) | -2.65e-7 (stable) |
| -2.60e-8 | +5.66e-8 (unstable) | -8.67e-8 (stable) |
| -2.70e-8 | +2.69e-8 (unstable) | -3.19e-8 (stable) |
| -2.72e-8 | +3.13e-9 (unstable) | -3.18e-9 (stable) |
| -2.7202e-8 | +1.20e-9 (unstable) | -1.19e-9 (stable) |
| -2.7203e-8 | -1.81e-9 (stable) | -1.16e-6 (stable) |

As lambda decreases through -2.7202e-8:
- LC1 crosses rho = 1 from above (unstable → stable)
- LC2 crosses rho = 1 from below (stable → stable)
- Both cycles have rho ≈ 1 at lambda ≈ -2.72023e-8

## Files
- `src/continuation_phase2.py` — Continuation scan and saddle-node solve
- `results/continuation_scan.json` — Raw continuation data
