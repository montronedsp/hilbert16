# Hilbert16

**Computational explorations of planar polynomial dynamical systems**

[![Software: GPL-3.0-or-later](https://img.shields.io/badge/software-GPL--3.0--or--later-blue)](LICENSE)
[![Documentation: CC BY 4.0](https://img.shields.io/badge/documentation-CC%20BY%204.0-lightgrey)](LICENSE-DOCS)

Hilbert16 is an independent computational mathematics project by Andrea Montrone, motivated by the second part of Hilbert's sixteenth problem. It develops numerical and symbolic tools for studying limit cycles, reproducing published examples, and exploring bifurcations in planar polynomial vector fields.

The second part of the problem asks whether there is a uniform finite bound on the number of limit cycles of planar polynomial systems of a given degree, and how to determine such a bound. The question remains open even for quadratic systems, for which the existence of systems with at least four limit cycles is established.

**Scope:** the work currently consists of numerical experiments, symbolic calculations and reproductions of known results. No solution of the open problem or improvement of its known bounds is claimed.

## Computational results

### Four limit cycles in a quadratic system

The main numerical benchmark reproduces the four-cycle configuration described by Yu and Zeng (2020), equation (13), using the Songling quadratic vector field:

$$
\begin{aligned}
\dot{x} &= \lambda x-y-10x^2+(5+\delta)xy+y^2,\\
\dot{y} &= x+x^2+(-25+8\varepsilon-9\delta)xy.
\end{aligned}
$$

The parameters are $\lambda=-2\times10^{-8}$, $\varepsilon=-10^{-3}$ and $\delta=-10^{-1}$. On the Poincaré section $x=0$, $0<y<1$, $\dot{x}<0$, the computed return map yields the following approximate fixed points and nontrivial Floquet multipliers.

| Cycle | Section coordinate | Period | Multiplier magnitude | Stability (numerical) |
| --- | ---: | ---: | ---: | --- |
| LC1 | 0.00345364 | 6.282282 | 1.0000000853 | Unstable |
| LC2 | 0.00587720 | 6.280360 | 0.9999997349 | Stable |
| LC3 | 0.03057125 | 6.021859 | 1.0041556297 | Unstable |
| LC4 | 0.04442714 | 4.678047 | 0.00011699 | Stable |

![Displacement function of the Poincaré return map and phase portraits for the four numerically reproduced limit cycles.](results/yuzeng_four_cycle_plots.png)

Results use SciPy's DOP853 integrator with relative tolerance $10^{-12}$ and absolute tolerance $10^{-14}$. The near-unity multipliers of LC1 and LC2 make these cycles particularly sensitive to numerical error. The fixed points are numerical approximations, not interval-certified enclosures. The table is rounded from the recorded [numerical output](results/yuzeng_four_cycle.json).

- [Benchmark parameters and primary-source references](benchmarks/registry.md)
- [Return-map implementation](src/yuzeng_return_map.py)
- [Regression tests](tests/test_yuzeng_four_cycle.py)

### Additional benchmarks

| Benchmark | Observed result |
| --- | --- |
| Van der Pol oscillator | Stable periodic orbit; period approximately 6.663287 at $\mu=1$ |
| Liénard system | Supercritical Hopf bifurcation; fitted amplitude exponent 0.4876, compared with the asymptotic prediction 0.5 |
| Quadratic weak foci | Symbolic focal quantities and exact homological-equation residual checks |
| Parameter continuation | Four numerical cycles tracked across nine values of $\lambda$ near the Yu–Zeng configuration |

The individual experiments, their assumptions and their current evidence status are documented in [CLAIMS.md](CLAIMS.md).

## Research software

| Area | Implementation | Status |
| --- | --- | --- |
| Poincaré return maps | [Numerical infrastructure](src/return_map_core.py) | Implemented |
| Periodic-orbit benchmarks | [Van der Pol](src/van_der_pol_return_map.py), [Liénard](src/lienard_hopf.py), [Yu–Zeng](src/yuzeng_return_map.py) | Numerically reproduced |
| Symbolic focal quantities | [Exact-arithmetic implementation](symbolic/lyapunov_qualified.py) | Symbolic checks implemented |
| Higher-precision integration | [mpmath backend](src/return_map_arb.py) | Experimental; further error-control and precision qualification needed |
| Validated numerics | [Interval enclosure prototype](certification/validated_ivp.py), [certification attempt](certification/interval_certification_attempt.py) | Proof of concept; not certified |
| Songling's original small-scale configuration | [Implementation](src/milestone4_shi.py) | Partial; requires suitable high-precision methods |
| Continuation | [Parameter experiment](research/continuation_lambda.py) | Exploratory |
| Cubic multi-cycle benchmarks | [Literature notes](notes/milestone5-notes.md) | Open |

The project distinguishes exact symbolic identities, numerical observations, certified statements and conjectures. Computational failures and unresolved questions remain in the repository so that the limitations of each experiment are visible.

## Reproducing the experiments

From the repository root, using Python and a clean virtual environment:

```bash
python -m venv .venv
# Activate the virtual environment before installing dependencies.
python -m pip install -r requirements.txt
python -m pip install mpmath

python src/van_der_pol_return_map.py
python src/lienard_hopf.py
python src/milestone3_verify.py
python src/yuzeng_return_map.py
python -m pytest tests/
```

The Python dependencies are currently unpinned. Record Python and package versions when reproducing numerical results. Solver settings and benchmark parameters are described in the implementations, result files and claims ledger.

The [arbitrary-precision experiment](src/return_map_arb.py) and [interval prototype](certification/validated_ivp.py) are separate experimental components; neither constitutes a validated ODE integrator.

## Repository layout

```text
src/            Numerical computation and benchmark implementations
symbolic/       Symbolic calculations and exact-arithmetic checks
benchmarks/     Benchmark definitions and parameter provenance
certification/  Experimental interval methods
research/       Exploratory studies and research roadmap
results/        Recorded numerical results and figures
tests/          Regression tests
notes/          Research notes and unresolved issues
```

## Next steps

The [research roadmap](research/roadmap.md) prioritizes:

- Improving error control for small or nearly neutral limit cycles.
- Reproducing results using higher-precision and validated numerical methods.
- Continuing periodic orbits near established quadratic configurations.
- Investigating bifurcations, local focal quantities and near-Hamiltonian perturbations.

A central methodological goal is to establish reliable numerical infrastructure before drawing conclusions about previously unexplored systems.

## Selected references

- Shi Songling (1980), *A concrete example of the existence of four limit cycles for plane quadratic systems*, Scientia Sinica 23(2), 153–158.
- Pei Yu and Yanni Zeng (2020), *Visualization of Four Limit Cycles in Near-Integrable Quadratic Polynomial Systems*, International Journal of Bifurcation and Chaos 30(15), 2050236. [DOI](https://doi.org/10.1142/S0218127420502363) · [Preprint](https://arxiv.org/abs/2002.09987)
- Zbigniew Galias and Warwick Tucker (2022), *The Songling system has exactly four limit cycles*, Applied Mathematics and Computation 415, 126691. [DOI](https://doi.org/10.1016/j.amc.2021.126691)

See the [benchmark registry](benchmarks/registry.md) for additional citations, parameter sets and provenance.

## Research transparency

AI tools, including [NVIDIA Nemotron 3.5 Super VL](https://huggingface.co/nvidia/NVIDIA-Nemotron-3.5-Super-VL-120B-A12B-BF16), have assisted with literature exploration, implementation and research workflows. Their outputs are treated as suggestions requiring mathematical and computational verification, not as evidence or authority. The project is independently maintained and is not affiliated with or endorsed by NVIDIA.

See [AI_RESEARCH.md](AI_RESEARCH.md) for the disclosure and verification methodology, and [CONTRIBUTING.md](CONTRIBUTING.md) for contribution guidelines. Corrections, reproducibility reports and mathematically grounded contributions are welcome.

## Citation and licensing

Citation metadata is available in [CITATION.cff](CITATION.cff). When referring to a particular computation, please also identify the relevant repository revision and benchmark.

- Software: [GNU GPL v3.0 or later](LICENSE).
- Original documentation and figures: [CC BY 4.0](LICENSE-DOCS).
- Third-party materials: see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
