# Milestone 5 notes: reproduce a known cubic example with many cycles — BLOCKED (gap)

## Goal (per AGENT_PROMPT.md)
Reproduce a known cubic polynomial system with many limit cycles (baseline H(3) >= 13),
verify the cycles by return-map sign changes. Do NOT fabricate parameters.

## Literature located (KNOWN, citable)

- Li, C., Liu, C., Yang, J. (2009), "A cubic system with thirteen limit cycles",
  J. Differential Equations 246(9), 3609–3619. DOI: 10.1016/j.jde.2009.01.038.
  **Construction is essentially NON-CONSTRUCTIVE:** based on counting zeros of
  Abelian integrals. No clean, closed-form parameter set given in the abstract /
  freely accessible excerpts.
- Yang, J., Han, M., Li, J., Yu, P. (2010), "Existence conditions of thirteen
  limit cycles in a cubic system", Int. J. Bifurcation Chaos 20(8), 2569–2577.
  DOI: 10.1142/S0218127410027209. Determines candidate values for lambda and the
  beta_i "purely numerically" via Chebyshev approximations of the Wronskian —
  parameters are NOT given as clean exact values in accessible excerpts.
- Kukles cubic system (Gaiko 2016/2017, arXiv:1611.08113; PHYSCON 2017):
  canonical form  x' = y,  y' = -(1/2)x(x-1)(x-2) + (alpha0 - beta + gamma +
  beta x + alpha2 x^2) y + (c + d x) y^2 + gamma y^3.
  At most 4 limit cycles in (3:1) distribution. No clean simulatable parameter
  set realizing 4 cycles is given (geometric/bifurcation analysis).
- Bendjeddou & Boukoucha (2016), "Explicit limit cycles of a cubic polynomial
  differential systems", Stud. Univ. Babeș-Bolyai Math. 61(1), 77–85.
  Gives explicitly-given algebraic/non-algebraic limit cycle(s) for a cubic
  system (full system equations not yet retrieved).

## Why Milestone 5 is blocked
- The best-known cubic lower bound (H(3) >= 13, Li–Liu–Yang 2009) is a
  non-constructive existence proof; exact parameters are not available in clean
  simulatable form from freely accessible sources.
- I must NOT fabricate a cubic system or guess parameters (AGENT_PROMPT.md rule).
- Verifying 13 (or even several) return-map sign changes requires exact parameters;
  without them any numerical "cycle" claim would be unverifiable / potentially an
  artifact.

## Claims tags (C claims
- KNOWN: H(3) >= 13 (Li–Liu–Yang 2009; Li & Liu 2010; Yang et al. 2010).
- KNOWN: Li–Liu–Yang construction is non-constructive (Abelian integrals).
- UNVERIFIED / GAP: no exact, simulatable parameter set for a multi-cycle cubic
  system has been located; Milestone 5 cannot be executed as specified.

## Next steps (need user decision)
1. If you can provide the exact parameters for Li–Liu–Yang 2009 or another
   published multi-cycle cubic system, I will encode it and verify cycles via
   return-map sign changes (DOP853, rtol<=1e-10, tolerance sweep).
2. Alternatively, pivot Milestone 5 to a smaller, exactly-parameterized cubic
   task I *can* verify (e.g., verify the explicitly-given limit cycle from
   Bendjeddou & Boukoucha 2016, once the system equations are retrieved).
3. Alternatively, move to Track B/C (cubic Melnikov/Abelian integrals, or a
   weak-Hilbert-16th computation) which may be more tractable symbolically.

## Status
Milestone 5: BLOCKED (gap documented). Not claimed as completed.
