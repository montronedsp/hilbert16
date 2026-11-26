# CLAIMS

Each claim is tagged KNOWN / COMPUTED / CONJECTURE / UNVERIFIED.

## Background
- KNOWN: Hilbert's 16th problem is unresolved. The open second-part question is
  whether a uniform bound H(n) on limit cycles exists for polynomial planar
  systems of degree n; it is open even for n = 2.
- KNOWN: Ecalle and Ilyashenko proved each individual polynomial system has
  finitely many limit cycles. This is NOT the same as a uniform bound H(n).
- KNOWN: Lower bounds H(2) >= 4 and H(3) >= 13.

## Milestone 1 (Van der Pol)
- COMPUTED: for mu in {0.05, 0.1, 0.5, 1, 2} the return map on {y=0, x>0}
  has a fixed point with |P'(r*)| < 1, i.e. an orbitally stable limit cycle.
  Integrator: scipy DOP853, rtol=1e-12, atol=1e-14.
- COMPUTED: mu = 1 gives T = 6.663286859, r* = 2.008619861. Changing tolerances
  from 1e-8 down to 1e-12 changes T and r* only at the ~1e-11 level.
- COMPUTED: for small mu the multiplier tracks exp(-2*pi*mu) (agreement to
  ~1e-4 at mu = 0.05), as first-order averaging predicts.
- FIXED: Floquet multiplier P'(r*) is now obtained by integrating the variational
  equation alongside the flow (dPdr = m00 at the return; derivation in
  src/van_der_pol_return_map.py), cross-checked against central differences.
  At mu = 2 the variational value is 1.274e-08 (FD gave 1.28e-08, near the old
  h = 1e-5 noise floor); treat mu = 2 as "very small", not exact.
- COMPUTED: tests/tests/test_vdp.py asserts T(mu=1) ~ 6.6632868593, |P'(r*)| < 1,
  P(r*) == r*, and stability across the mu sweep. 4 passed.
- NOT CLAIMED: uniqueness of the cycle. That follows from Lienard's theorem
  (KNOWN), not from this numerical experiment.
