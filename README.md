# hilbert16-explorations

Computational explorations of limit cycles in planar polynomial vector fields,
motivated by the second part of Hilbert's 16th problem.

**Scope:** learning nonlinear dynamics and building reproducible, checkable
computations. This repo does NOT claim to solve any open problem. Hilbert's 16th
is still open (even H(2) is unknown), and any apparent new result is treated as
an error until independently verified.

## Status
- [x] Milestone 1: Van der Pol limit cycle via Poincare return map
- [ ] Milestone 2: Lienard systems / Hopf bifurcation, small-amplitude cycles
- [ ] Milestone 3: Lyapunov (focus) quantities for quadratic systems (sympy)
- [ ] Milestone 4: reproduce a known 4-limit-cycle quadratic example
- [ ] Milestone 5: reproduce a known cubic example with many cycles

## Run
    pip install -r requirements.txt
    python src/van_der_pol_return_map.py

Outputs go to `results/`.

## Milestone 1 results (mu = 1)
- Fixed point of return map on section {y=0, x>0}: r* = 2.008619860875
- Period: T = 6.663286859323
- Floquet multiplier P'(r*) ~ 8.6e-4 (stable)
- Matches the commonly cited period ~6.6633 and the small-mu averaging
  prediction (amplitude ~ 2, multiplier ~ exp(-2 pi mu)).

See `CLAIMS.md` for what is known vs. computed.
