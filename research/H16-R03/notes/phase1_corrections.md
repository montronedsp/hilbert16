# H16-R03 — Phase 1: Corrections and Retractions

## Corrections to H16-R01/H16-R02

### 1. Epsilon value error in symbolic analysis
**File:** `symbolic/lyapunov_qualified.py` (H16-R02) → `symbolic_bifurcation_corrected.py` (H16-R03)
**Error:** `epsilon = -1/100` (-0.01) instead of `-1/1000` (-0.001)
**Impact:** All symbolic focal quantities computed at wrong parameter value
**Fix:** Changed to `epsilon = -1/1000` (correct Yu-Zeng value)

### 2. C8 decimal value error
**File:** `results/symbolic_bifurcation.json` (H16-R02)
**Error:** C8 decimal reported as 131.718..., actual value is 94296.393... (off by factor ~715)
**Cause:** Decimal conversion error in JSON serialization
**Fix:** Recomputed with correct epsilon; C8 = 106083441945870546097/1125000000000000 ≈ 94296.393

### 3. Parameter differentiation after substitution
**File:** `symbolic_bifurcation.py` (H16-R02)
**Error:** Discriminant differentiated with respect to epsilon/delta AFTER parameters were substituted, making derivatives trivially zero
**Fix:** Differentiate symbolic expression BEFORE substitution, then evaluate

### 4. C4 = 0 claim at Shi's parameters
**Error:** Claimed C4 = 0 exactly at Shi's nonzero epsilon parameters
**Correction:** Symbolic computation shows C4 = -2*eps on the lambda=0 quadratic slice. With epsilon = -1/1000, C4 = 0.002 ≠ 0. The claim C4 = 0 only holds at epsilon = 0 (the pure Shi limit), not at the corrected Yu-Zeng parameters.

### 5. Continuation methodology
**Error:** H16-R01/H16-R02 used single return-map evaluations from fixed starting points, not proper continuation
**Fix:** Implemented Newton's method with continuation (previous lambda's cycle position as next guess)

### 6. Artificially constant cycle separation
**Error:** H16-R02 restarted from original cycle coordinates at each lambda, making cycles appear stationary
**Fix:** Continuation uses previous lambda's cycle position as the next guess

### 7. LC4 Floquet multiplier discrepancy
**Error:** Variational-equation multiplier (m11 = -1.69e-4) disagreed with divergence multiplier (exp(gT) = +1.16e-4)
**Root cause:** Integration accuracy artifact — h=0.001 too coarse for variational equation
**Fix:** h=0.0002 gives m11 = exp(gT) = det(M) ≈ 1.170e-4, matching published 1.1699e-4
**Liouville error at h=0.0002:** 1.85e-9 (confirms consistency)

### Retractions
- The claim that LC4's variational and divergence multipliers "disagree" is RETRACTED — they agree when integration is sufficiently accurate
- The claim that "no saddle-node detected at lambda = -2e-8" is correct but incomplete — the saddle-node is at lambda ≈ -2.72023e-8, outside the original scan range
- The claim of "no saddle-node" from H16-R01/H16-R02 is RETRACTED — a saddle-node IS detected at lambda ≈ -2.72023e-8

---

## Files modified in H16-R03

- `symbolic_bifurcation_corrected.py` — Corrected symbolic focal quantity computation
- `continuation_phase2.py` — Proper continuation with Newton's method
- `polar_backend.py` — Independent polar-coordinate return map
- `bifurcation_qualification.py` — Bifurcation qualification and nondegeneracy analysis
