# Milestone 4 notes: Shi Songling 4-cycle quadratic system

## Located parameters (from literature, NOT fabricated)

Shi Songling (1980), "A concrete example of the existence of four limit cycles for
plane quadratic systems", Scientia Sinica 23, 153-158. DOI: 10.1360/ya1980-23-2-153.

System S:
    x' = lambda*x - y - 10 x^2 + (5 + delta) x y + y^2
    y' = x + x^2 + (-25 + 8 epsilon - 9 delta) x y

Existence-proof parameters (Shi 1980):
    lambda = -1e-250,  epsilon = -1e-52,  delta = -1e-13
with hierarchy 0 < -lambda << -epsilon << -delta << 1.
Result: 3 small limit cycles around (0,0) (perturbing a third-order fine focus)
       + 1 big limit cycle around (0,1).  Hence H(2) >= 4 (KNOWN).
       Whether H(2) == 4 is OPEN.

Independent confirmation: Chen Lan-Sun & Wang Ming-Shu (1979), Acta Math. Sinica,
their own 4-cycle quadratic example.

## Simulatable values attempted (Yu & Zeng 2020)

Pei Yu & Yanni Zeng, "Visualization of Four Limit Cycles in Near-Integrable
Quadratic Polynomial Systems", arXiv:2002.09987 / IJBC 30(15) 2050236 (2020).
They propose lambda = -1/108, epsilon = -1/1000, delta = -1/10 ("much larger than
Shi") and report focus values giving 3 small cycles of radii ~0.003636, 0.006431,
0.070769 plus one big cycle around (0,1).

## What the computation shows (src/milestone4_shi.py)

- Encoded system S; Poincare return map on {y=0, x>0}, crossings upward
  (positive-x crossings go upward for this system; direction = +1).
- Integrator: scipy DOP853, rtol=1e-12, atol=1e-14.
- With lambda=-1/108, epsilon=-1/1000, delta=-1/10:
    P(r)-r < 0 for r in [0.001, 0.0708], P(0.1)-r > 0.
    Exactly ONE sign change, refined to a cycle at
        r* = 0.085369653820,  P(r*)-r* = +6.9e-17,  T = 5.67519321.
    The three small cycles (~0.0036, 0.0064, 0.0708) are NOT reproduced:
    these parameter values violate the required hierarchy
    0 < -lambda << -epsilon << -delta, so Yu & Zeng's normal-form values do not
    translate to three resolved return-map zeros. Do not interpret the single
    resolved cycle as verification of four cycles.
- With Shi's actual parameters (lambda=-1e-250, ...):
    the three small cycles have radii far below double precision (~1e-64 or
    smaller). Unreachable by a standard return map; integrating them needs
    arbitrary precision / interval arithmetic.

## Rigorous verification (literature)

Galias, Z. & Tucker, W. (2022), "The Songling system has exactly four limit cycles",
Applied Mathematics and Computation 415, 126691. DOI: 10.1016/j.amc.2021.126691.
Interval-arithmetic proof that the Songling/Shi system has EXACTLY four limit
cycles, with rigorous bounds on their positions. This is the credible verification;
a double-precision return-map experiment is not.

## Status / conclusion

- Exact parameters located and encoded: DONE (not fabricated).
- Return-map verification of all 4 cycles: NOT achieved in double precision.
  The located parameters place 3 cycles beyond double-precision reach.
- Do NOT claim H(2)==4 (OPEN). Do NOT claim to have verified 4 cycles numerically.
- Next step (requires specialist/interval arithmetic): reproduce Galias & Tucker's
  interval-arithmetic enclosure, or locate a different published 4-cycle quadratic
  example with simulatable coefficients.

## Claims tags

- KNOWN: H(2) >= 4 (Shi 1980; Chen & Wang 1979); H(2)==4 open.
- KNOWN: Galias & Tucker (2022) proved the Songling system has exactly 4 cycles
  via interval arithmetic.
- COMPUTED: encoded system S; one return-map cycle at r*=0.085369653820 with
  Yu & Zeng simulatable values; 3 small cycles NOT reproduced at those values.
- UNVERIFIED: claim that lambda=-1/108, epsilon=-1/1000, delta=-1/10 yields 4
  cycles (the computation contradicts the normal-form prediction of 3 small cycles).
- GAP: double precision cannot reach Shi's 1e-250 regime; interval arithmetic needed.
