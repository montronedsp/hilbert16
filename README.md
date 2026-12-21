# Hilbert16

**Computational Mathematics and AI-Assisted Research on Hilbert's Sixteenth Problem**

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey)](LICENSE-DOCS)
[![AI-assisted research: NVIDIA Nemotron](https://img.shields.io/badge/AI--assisted%20research-NVIDIA%20Nemotron-%2376B900)](https://huggingface.co/nvidia/NVIDIA-Nemotron-3.5-Super-VL-120B-A12B-BF16)
[![Research: Open Science](https://img.shields.io/badge/Research-Open%20Science-green)](AI_RESEARCH.md)

## Scientific introduction

Hilbert16 is an independent computational mathematics research initiative
investigating the second part of Hilbert's Sixteenth Problem — whether a
uniform bound exists on the number of limit cycles of planar polynomial vector
fields of a given degree. The problem remains open even for quadratic systems
(degree 2), where only the lower bound H(2) >= 4 is known.

The project lies at the intersection of:

- Planar polynomial dynamical systems
- Limit-cycle theory
- Symbolic mathematics
- Rigorous numerical analysis
- Agentic AI research
- Computer-assisted mathematical discovery

Its long-term ambition is to explore whether modern computational methods and
AI-assisted reasoning can contribute meaningful, verifiable partial results to
this substantial open problem. It is not an educational exercise; it is an
exploratory research initiative with serious mathematical objectives.

## Human–AI Research Initiative

Hilbert16 is an independent computational mathematics research initiative led
by Andrea Montrone, with research and engineering assistance from NVIDIA
Nemotron 3.5 Super VL.

The project investigates one of the most enduring open problems in mathematics
through a combination of human-directed inquiry, AI-assisted reasoning,
symbolic computation, numerical experimentation, and rigorous mathematical
verification. Beyond its mathematical objectives, Hilbert16 explores the role
of open AI models as active instruments of scientific research: generating
hypotheses, developing computational methods, reproducing published results,
and supporting the construction of independently verifiable mathematical
evidence.

All mathematical claims are evaluated through reproducible computation,
primary-source verification, and independent scrutiny. AI-generated reasoning
is treated as a research hypothesis, not as mathematical authority.

Hilbert16 is an independent initiative and is not affiliated with, endorsed
by, or sponsored by NVIDIA.

Official model reference: NVIDIA-Nemotron-3.5-Super-VL-120B-A12B-BF16
(Hugging Face, OpenMDW-1.1 license). Technical report: NVIDIA Nemotron 3.5
Super and Lightning Technical Report.

## Mathematical scope

The project's primary track is **quadratic polynomial vector fields** (Track A
in the project's original framing). Work to date includes:

- Lyapunov (focus) quantities for quadratic weak foci, computed symbolically
  with exact rational arithmetic and verified numerically.
- The Shi Songling four-cycle quadratic system, with its parameter
  transcription audited against primary sources.
- The Yu–Zeng (2020) four-cycle configuration, numerically reproduced with
  corrected parameters.
- Van der Pol and Liénard systems as validated benchmarks.

## Current research status

| Milestone | Status | Summary |
|-----------|--------|---------|
| M1 Van der Pol limit cycle | Complete | Variational-equation Floquet multiplier; tolerance convergence |
| M2 Liénard Hopf bifurcation | Complete | Supercritical Hopf; amplitude slope 0.4876 (prediction 0.5) |
| M3 Lyapunov quantities | Complete | Symbolic focal quantities through degree 10, with residual verification |
| M06.01 Transcription audit | Complete | Yu–Zeng eq. (13): lambda = -2/10^8, not -1/108 |
| M06.02 Four-cycle reproduction | Complete | Four return-map fixed points on section x=0, dx/dt<0 |
| M06.03 Shared infrastructure | Complete | Generic return-map module (return_map_core.py) |
| M06.04 Symbolic qualification | Complete | Authoritative symbolic implementation; residual + homological-equation verification; c3 = pi*C4 verified |
| M06.05 Arbitrary-precision backend | Done | mpmath arbitrary-precision backend (dps=30); double-precision fixed points confirmed (residuals ~1e-10) |
| M06.06 Validated integration | Done (PoC) | Interval enclosure step (mpmath.iv); CAPD unavailable, documented honestly |
| M06.07 Interval certification | BLOCKED/documented | Not certified; honest gaps documented (CAPD/Taylor models needed) |
| M06.08 Research roadmap | Done | Roadmap + lambda continuation experiment; all 4 cycles tracked across 9 lambdas |
| M4 Shi 4-cycle system | Partial | Parameters located; double precision cannot reach Shi's regime |
| M5 Cubic multi-cycle | Blocked | No exact simulatable parameters located in accessible literature |

## Selected verified computational results

### Yu–Zeng (2020) four-cycle system

Section: x = 0, 0 < y < 1, dx/dt < 0. Parameters:
lambda = -2/10^8, epsilon = -1/1000, delta = -1/10.

| Cycle | Section y* | Period T | |multiplier| | stable |
|-------|------------|----------|-------------|--------|
| LC1 | 0.00345363583942 | 6.2822820860 | 1.0000000853 | No |
| LC2 | 0.005877200559 | 6.2803599568 | 0.9999997349 | Yes |
| LC3 | 0.030571249403 | 6.0218589654 | 1.0041556297 | No |
| LC4 | 0.044427142099 | 4.6780466742 | 1.1699e-04 | Yes |

Integrator: scipy DOP853, rtol=1e-12, atol=1e-14. Tolerance convergence and
solver cross-validation (DOP853, LSODA) confirmed. Nine regression tests pass.

![Four-cycle displacement function and phase portraits for the Yu–Zeng
(2020) quadratic system on the section x=0, dx/dt<0. Four return-map fixed
points (LC1–LC4) are reproduced with tolerance-converged coordinates and
Floquet multipliers. Certification status: NUMERICALLY REPRODUCED — not
interval certified.](results/yuzeng_four_cycle_plots.png)

### Liénard Hopf bifurcation

System: x' = y - x^3/3 + mu*x, y' = -x. Amplitude scaling fit A = C * mu^slope
gives slope = 0.4876 (Hopf prediction 0.5) for mu > 0. No cycle for mu < 0;
stable cycle for mu > 0.

## Research methodology

The project follows an eight-step workflow:

1. **Formulation** — a mathematical question is formulated by the human lead.
2. **AI-assisted hypothesis generation** — Nemotron suggests approaches,
   literature, and implementations.
3. **Primary-source verification** — all literature values are checked against
   rendered equations in the original publication (not extracted text).
4. **Implementation** — symbolic or numerical code is written, with exact
   rational arithmetic where applicable.
5. **Independent computational reproduction** — results are reproduced with
   recorded tolerances and solver configurations.
6. **Adversarial mathematical review** — apparently novel results are
   scrutinized for artifacts and transcription errors.
7. **Rigorous certification** — where applicable, interval arithmetic or
   validated numerics elevate results to INTERVAL CERTIFIED.
8. **Publication of reproducible evidence** — code, data, and claims are
   committed with full traceability.

Claims are tagged: KNOWN / EXACTLY VERIFIED / NUMERICALLY REPRODUCED /
INTERVAL CERTIFIED / CONJECTURE / UNVERIFIED / REFUTED / BLOCKED.

Negative results and blocked milestones are preserved, not deleted.

## Repository structure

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

Key files:

- `LICENSE` — GPL-3.0-or-later (project software)
- `LICENSE-DOCS` — CC BY 4.0 (project documentation)
- `CITATION.cff` — citation metadata
- `AI_RESEARCH.md` — AI research methodology and transparency
- `THIRD_PARTY_NOTICES.md` — third-party licensing audit
- `CONTRIBUTING.md` — contribution standards
- `CLAIMS.md` — claims ledger with traceable evidence
- `benchmarks/registry.md` — exact parameter benchmark registry

## Installation and reproducibility

```bash
pip install -r requirements.txt
python src/yuzeng_return_map.py      # M06.02 four-cycle reproduction
python src/van_der_pol_return_map.py # M1
python src/lienard_hopf.py           # M2
python src/milestone3_verify.py      # M3
python -m pytest tests/              # all tests
```

requirements.txt pins numpy, scipy, matplotlib, sympy, pytest. Integration
tolerances, solvers, and maximum step sizes are recorded with every numerical
result.

## Research roadmap

Once the benchmark infrastructure is trustworthy, the project will
investigate:

- Quadratic systems near known four-cycle configurations
- Bifurcation continuation of stable and unstable cycles
- Saddle-node and homoclinic bifurcations of periodic orbits
- Global separatrix configurations and Poincaré compactification
- Near-Hamiltonian perturbations and Melnikov functions
- Abelian integrals and Picard–Fuchs equations
- Constructive lower-bound methods

The objectives H(2) >= 5 and H(2) <= 4 are legitimate long-term research
targets, but neither is represented as an expected outcome. No blind,
computationally expensive random search is undertaken before the mathematical
infrastructure is qualified.

## Academic citation

```
@software{montrone2026hilbert16,
  author    = {Andrea Montrone},
  title     = {Hilbert16 — Computational Mathematics and AI-Assisted Research on
               Hilbert's Sixteenth Problem},
  year      = {2026},
  url       = {https://github.com/montronedsp/hilbert16},
  version   = {0.1.0}
}
```

Or use `CITATION.cff` for citation-file-format-compatible metadata.

## Contributions

Contributions are welcome. See `CONTRIBUTING.md` for standards. There is no
CLA or copyright assignment requirement. AI assistance must be disclosed but
is not listed as authorship.

## Licensing and acknowledgments

- Original software: GNU GPL v3.0 or later (`LICENSE`)
- Original documentation and figures: CC BY 4.0 (`LICENSE-DOCS`)
- Third-party materials: their respective original licenses
  (`THIRD_PARTY_NOTICES.md`)

Hilbert16 uses AI-assisted reasoning (NVIDIA Nemotron 3.5 Super VL) as a
research tool. AI-generated reasoning is treated as a hypothesis, not
mathematical authority. The project is independent and not affiliated with
NVIDIA.

No GitHub Actions are used. Commits use the `montronedsp` author identity
without AI co-author metadata.
