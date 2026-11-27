# Third-Party Licensing Audit

This document lists the third-party software dependencies used by the Hilbert16
project, their licenses, and the project's obligations. It distinguishes
existing dependencies from proposed future integrations.

## Existing dependencies

| Package | Role | License | Source | GPL-compatible? | Notes |
|---------|------|---------|--------|-----------------|-------|
| Python | Runtime | PSF License | python.org | Yes | Runtime, not linked |
| NumPy | Numerical arrays | BSD-3-Clause | pypi.org/project/numpy | Yes | Permissive |
| SciPy | ODE integration, optimization | BSD-3-Clause | pypi.org/project/scipy | Yes | Permissive |
| SymPy | Symbolic mathematics | BSD-3-Clause | pypi.org/project/sympy | Yes | Permissive |
| Matplotlib | Plotting | PSF License | pypi.org/project/matplotlib | Yes | Permissive |
| pytest | Testing | MIT License | pypi.org/project/pytest | Yes | Permissive |

All existing dependencies use permissive licenses (BSD, MIT, PSF) that are
compatible with GPL-3.0-or-later. No copyleft dependencies are introduced.

## Proposed future integrations

| Library | Role | License | Status | Notes |
|---------|------|---------|--------|-------|
| mpmath | Arbitrary-precision arithmetic | BSD-3-Clause | Proposed | Permissive, GPL-compatible |
| CAPD | Validated ODE integration | Various (research license) | Proposed | Requires review; may not be GPL-compatible |
| MPFR | Arbitrary-precision floating point | LGPL-3.0+ | Proposed | GPL-compatible (LGPL) |
| FLINT/Arb | Arbitrary-precision interval arithmetic | Various | Proposed | Requires review |

CAPD uses a research-oriented license that may not be GPL-compatible. If CAPD
is integrated, the project must either (a) use it as a separate tool whose
output is imported rather than linked, or (b) relicense the project under a
compatible license, or (c) avoid CAPD and use MPFR/Arb directly.

## Nemotron model license

The NVIDIA Nemotron 3.5 Super VL model is licensed under the OpenMDW License
Agreement, version 1.1 (openmdw.ai/license/1-1/). This license governs the use
of the model weights and is separate from the license governing the Hilbert16
software repository. Hilbert16 does not distribute Nemotron weights and makes
no claims about the OpenMDW license beyond acknowledging it as the model's
governing terms.

## Third-party notices

This project does not include copies of third-party libraries. All dependencies
are installed by end users via `pip install -r requirements.txt`. Users are
responsible for reviewing the licenses of their installed dependencies.

## Attribution

No third-party code is copied verbatim into this repository. All source files
in `src/`, `symbolic/`, `tests/`, `benchmarks/`, `certification/`, and
`research/` are original project software (or AI-assisted original work) and
are licensed under GPL-3.0-or-later.
