# H16-R02 — Phase 5: Validated Numerics Environment Assessment

## Summary

**No rigorous validated-integration toolchain is available in this environment.** CAPD, MPFR Python bindings, and interval ODE libraries are all absent. Only mpmath.iv (interval arithmetic) and the system libmpfr C library are present. Ordinary high-precision floating-point (mpmath at high dps) is NOT validated numerics and must not be described as such.

## Environment survey

| Tool | Status | Notes |
|---|---|---|
| CAPD (C++ validated numerics library) | NOT INSTALLED | Would require building from source; no Python bindings; requires compilation toolchain |
| python-flint (Arbitrary-precision arithmetic) | NOT INSTALLED | Could pip install (user-level) but provides arithmetic, not validated ODE integration |
| pyinterval / interval | NOT INSTALLED | Interval arithmetic only, no validated ODE solver |
| mpmath.iv | **AVAILABLE** (mpmath 1.3.0) | Interval arithmetic for scalar operations; no rigorous ODE error control; wrapping effect limits long integrations |
| libmpfr.so.6 | **AVAILABLE** (system C library) | MPFR arbitrary-precision floating-point; no Python binding; would require ctypes wrapping |
| mpmath (high-precision float) | AVAILABLE | Arbitrary-precision floating-point; NOT interval arithmetic; NOT validated |

## What validated numerics requires

A rigorous validated integrator must provide:
1. **Interval enclosures** of the solution (not just point estimates)
2. **Rigorous error bounds** on each integration step (Taylor remainder + roundoff)
3. **Wrapping effect control** (to prevent enclosure explosion over long integrations)
4. **Validated event detection** (section crossings with certified enclosures)

None of these are available in the current environment.

## What IS available: mpmath.iv interval arithmetic

mpmath.iv provides interval arithmetic for scalar operations. It was used in M06.06 (certification/validated_ivp.py) to implement a first-order interval Taylor step:

    X_{n+1} ⊆ X_n + h·f(X_n) + (h²/2)·J(X_n)·f(X_n)

This provides a **mathematically rigorous enclosure** of the flow over short intervals, **provided the trajectory stays inside the input box during the step**. However:
- It is **not a full validated integrator** (no adaptive step control, no rigorous remainder bounds beyond first order, no wrapping-effect mitigation)
- Enclosure width grows over one period (measured: ~1e-8 for a 2e-6-wide y-box over one LC2 period)
- It cannot certify the four cycles or any bifurcation

## What would be needed for rigorous certification

To certify the Yu–Zeng four cycles or a saddle-node bifurcation, one would need:

1. **CAPD** (Dynamical Systems Computation Library): Provides validated ODE integration via Taylor models + interval arithmetic. Used by Galias & Tucker (2022) to prove exactly four cycles for the Songling system.
   - Action: Build from source (requires C++ toolchain, possibly cmake). May need sudo for dependencies.

2. **Python binding for MPFR or ARB**: Enables high-precision interval arithmetic in Python.
   - Action: Try `pip install --user python-flint` or `pip install --user pyinterval`.

3. **Validated ODE integrator**: Either CAPD's integrator or a custom Taylor-method integrator with interval remainder terms.
   - Action: Implement or port; non-trivial engineering effort.

## Minimal validated-integration demonstration (available now)

Using mpmath.iv, a first-order interval Taylor step can be implemented (certification/validated_ivp.py, M06.06). Example:

```python
from mpmath import iv, mp
mp.dps = 30; iv.dps = 30
X = iv.mpf([0.003, 0.004]); Y = iv.mpf([0.005, 0.006])
# Interval enclosure of vector field over box (X, Y)
```

**Honest assessment**: This is a proof of concept only. It demonstrates that interval arithmetic is available, but it does NOT constitute validated numerics in the rigorous sense. The enclosure width grows over one period, and there is no certified event detection or root isolation.

## Recommendation

For rigorous certification of the Yu–Zeng four cycles or a saddle-node bifurcation:

1. **Short-term**: Use mpmath.iv for interval enclosure of the vector field (documented in M06.06). Be explicit that this is NOT validated numerics.
2. **Medium-term**: Build CAPD from source or install python-flint via pip. This is the path taken by Galias & Tucker (2022).
3. **Do not** describe high-precision floating-point results (mpmath at dps=30/50) as "validated" or "certified." They are numerical observations with estimated error bounds, not rigorous proofs.

## Comparison with published work

| Work | Method | Result |
|---|---|---|
| Galias & Tucker (2022) | CAPD + interval arithmetic | Rigorous proof: exactly 4 cycles for Songling system |
| This work | mpmath high-precision (dps=30/50) | Numerical reproduction with estimated error; NOT certified |
