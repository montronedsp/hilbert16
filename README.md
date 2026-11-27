# hilbert16-explorations

Computational explorations of limit cycles in planar polynomial vector fields,
motivated by the second part of Hilbert's 16th problem.

**Scope:** learning nonlinear dynamics and building reproducible, checkable
computations. This repo does NOT claim to solve any open problem. Hilbert's 16th
is still open (even H(2) is unknown), and any apparent new result is treated as
an error until independently verified.

## Status
- [x] Milestone 1: Van der Pol limit cycle via Poincare return map
  (fixed-point + variational-equation multiplier + tolerance sweep; 4 pytest pass)
- [x] Milestone 2: Lienard systems / Hopf bifurcation, small-amplitude cycles
  (supercritical Hopf at mu=0, amplitude ~ sqrt(mu) slope=0.4876, bifurcation
  diagram; 4 pytest pass)
- [x] Milestone 3: Lyapunov (focus) quantities for quadratic systems (sympy)
  (sigma4/sigma6/sigma8 computed; order/vanishing verified numerically on 3 param sets;
   4 pytest pass)
- [ ] Milestone 4: reproduce a known 4-limit-cycle quadratic example
  (Shi Songling / Chen-Wang). Exact parameters located and encoded
  (src/milestone4_shi.py, notes/milestone4-notes.md). Double-precision return map
  cannot reach Shi's 1e-250 regime (3 small cycles ~1e-64 radius); Yu & Zeng's
  simulatable values reproduce only 1 cycle, not 3. Rigorous verification exists
  via interval arithmetic (Galias & Tucker 2022). NOT claimed as 4 verified cycles.
- [ ] Milestone 5: reproduce a known cubic example with many cycles
  **BLOCKED (gap):** Li–Liu–Yang (2009) H(3)>=13 construction is non-constructive
  (Abelian integrals); no exact simulatable parameter set located in freely
  accessible literature. Per the no-fabrication rule, no cubic system or
  parameters are invented. See notes/milestone5-notes.md. Awaiting user decision:
  (a) provide exact parameters, (b) pivot to an exactly-parameterized cubic task,
  or (c) move to Track B/C.

## Run
    pip install -r requirements.txt
    python src/van_der_pol_return_map.py      # Milestone 1
    python src/lienard_hopf.py                # Milestone 2
    python src/milestone3_verify.py           # Milestone 3 numeric check
    python src/milestone4_shi.py              # Milestone 4 (single resolved cycle)
    python -m pytest tests/                   # all tests (12 pass)

Outputs go to `results/`. Literature notes in `notes/`.

## Milestone 1 results (mu = 1)
- Fixed point of return map on section {y=0, x>0}: r* = 2.008619860875
- Period: T = 6.663286859323
- Floquet multiplier P'(r*) ~ 8.6e-4 (stable, variational equation)
- Matches the commonly cited period ~6.6633 and the small-mu averaging
  prediction (amplitude ~ 2, multiplier ~ exp(-2 pi mu)).

## Milestone 2 results (Lienard x' = y - x^3/3 + mu*x, y' = -x)
- Hopf bifurcation at mu = 0: origin stable for mu < 0 (no cycle),
  unstable for mu > 0 with a unique stable limit cycle (Lienard's theorem).
- Amplitude vs mu for mu > 0: fit A = C * mu^slope, slope = 0.4876 (Hopf
  prediction 0.5), C = 1.94.
- Tolerance convergence at mu = 0.2 confirmed (amplitude stable to ~1e-10).

See `CLAIMS.md` for what is known vs. computed.
