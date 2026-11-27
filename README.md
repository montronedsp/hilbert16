# hilbert16-explorations

Computational explorations of limit cycles in planar polynomial vector fields,
motivated by the second part of Hilbert's 16th problem.

**Scope:** building reproducible, checkable computations. This repo does NOT
claim to solve any open problem. Hilbert's 16th is still open (even H(2) is
unknown), and any apparent new result is treated as an error until
independently verified.

## Repository layout
```
src/          - Computation modules
benchmarks/   - Exact parameter registry (benchmark registry.md)
certification/ - Validated/interval computation (pending)
symbolic/     - Symbolic mathematics (Lyapunov quantities, etc.)
research/     - Original research experiments (pending)
tests/        - Regression tests
results/      - Numerical output (JSON, PNG)
notes/        - Per-milestone notes and open gaps
```

## Status
- [x] M06.01: Primary-source transcription audit (Yu-Zeng 2020 eq. 13:
      lambda = -2/10^8, NOT -1/108 — PDF text extraction dropped superscript)
- [x] M06.02: Corrected four-cycle numerical reproduction
      (section x=0, dx/dt<0; all 4 cycles found; 9 tests pass)
- [x] M06.03: Shared return-map infrastructure (src/return_map_core.py)
- [x] M01: Van der Pol limit cycle (variational multiplier; 4 tests pass)
- [x] M02: Lienard Hopf bifurcation (amplitude slope 0.4876 ~ 0.5; 4 tests pass)
- [x] M03: Lyapunov quantities for quadratic weak focus (sympy; 4 tests pass)
- [ ] M04: Shi Songling 4-cycle system (params located; double precision
      cannot reach Shi's 1e-250 regime; needs arbitrary precision)
- [ ] M05: Cubic multi-cycle example — BLOCKED (no exact simulatable
      parameters located in freely accessible literature)
- [ ] M06.04: Symbolic mathematics qualification (in progress)
- [ ] M06.05: Arbitrary-precision backend (pending)
- [ ] M06.06: Validated integration proof of concept (pending)
- [ ] M06.07: Four-cycle interval certification attempt (pending)
- [ ] M06.08: Original research roadmap (pending)

## Run
    pip install -r requirements.txt
    python src/yuzeng_return_map.py      # M06.02 four-cycle reproduction
    python src/van_der_pol_return_map.py # M01
    python src/lienard_hopf.py           # M02
    python src/milestone3_verify.py      # M03
    python -m pytest tests/              # all tests (21 pass)

Outputs go to `results/`. Exact parameter registry in `benchmarks/registry.md`.
Claims ledger in `CLAIMS.md`.

## Milestone 06.02 results (Yu–Zeng 2020, corrected parameters)
Section: x = 0, 0 < y < 1, dx/dt < 0. Parameters: lambda = -2e-8,
epsilon = -1e-3, delta = -0.1.

| Cycle | y* | Period T | |multiplier| | stable |
|-------|-----|----------|-------------|--------|
| LC1 | 0.003453076940 | 6.2822820860 | 1.0000000853 | No |
| LC2 | 0.005877200559 | 6.2803599568 | 0.9999997349 | Yes |
| LC3 | 0.030571249403 | 6.0218589654 | 1.0041556297 | No |
| LC4 | 0.044427142099 | 4.6780466742 | 1.1699e-04 | Yes |

Tolerance convergence confirmed. See CLAIMS.md for full claims ledger.

## Scientific integrity
All claims tagged in CLAIMS.md. Negative results preserved in notes/.
No GitHub Actions. Commits use MontroneDSP author identity only.
