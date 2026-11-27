# AI Research Methodology and Transparency

This document establishes a credible methodology for evaluating AI-assisted
mathematical research in the Hilbert16 project. It distinguishes AI-generated
suggestions from verified mathematical conclusions, and requires that every
meaningful scientific claim be backed by reproducible evidence.

## Human research direction and decision-making

All research direction in Hilbert16 is set by the human lead (Andrea Montrone).
AI models assist with implementation, literature search, hypothesis generation,
and code development, but they do not set research agendas, decide what claims
to make, or determine what constitutes sufficient evidence. The human lead
retains final authority over:

- Selection of mathematical problems and tracks
- Acceptance or rejection of computational results
- Determination of claim strength (KNOWN, NUMERICALLY REPRODUCED,
  INTERVAL CERTIFIED, CONJECTURE, UNVERIFIED, REFUTED, BLOCKED)
- Decisions about what to publish or archive

## NVIDIA Nemotron's role

NVIDIA Nemotron 3.5 Super VL serves as a research assistant: it helps generate
hypotheses, develop computational methods, reproduce published results, draft
code, and search the literature. It is treated as a research tool, not as a
mathematical authority. Its output is always subject to independent
verification before being incorporated into the project's claims.

Nemotron is acknowledged as a research tool and AI research assistant, not
listed as a human author or legal copyright holder. The project is an
independent initiative and is not affiliated with, endorsed by, or sponsored by
NVIDIA.

Official model reference: NVIDIA-Nemotron-3.5-Super-VL-120B-A12B-BF16
(Hugging Face), licensed under OpenMDW-1.1. Technical report:
NVIDIA Nemotron 3.5 Super and Lightning Technical Report.

## Other AI models

When other AI models are used for independent review or verification, their
use is documented in `research/ai-methodology/` with the same rigor applied to
Nemotron. No model's output is attributed to a different model, and no model
is retrospectively credited with results it did not produce.

## Symbolic verification through exact arithmetic

All symbolic computations (e.g., Lyapunov/focus quantities, homological
equations) use exact rational arithmetic via SymPy. Every homological equation
is checked for residual consistency, every polynomial is verified for correct
degree, and every normalization (zero angular mean) is explicitly confirmed.
Symbolic results are never treated as proven theorems unless independently
verified; they are numerical-exact computations subject to the same scrutiny
as any other computation.

## Numerical verification through convergence studies

Numerical claims (e.g., limit-cycle locations, periods, Floquet multipliers)
are supported by:

- Tolerance convergence studies (multiple rtol/atol levels)
- Solver cross-validation (DOP853, LSODA, Radau where applicable)
- Forward and backward return-map agreement
- Transversality checks at section crossings
- Distinction between undefined return maps and numerical zeros

Integration tolerances, solvers, and maximum step sizes are always recorded.

## Rigorous certification through validated numerical methods

Where interval arithmetic or validated ODE integration is available (e.g.,
CAPD with MPFR), results may be elevated to INTERVAL CERTIFIED status. Until
then, results remain NUMERICALLY REPRODUCED. Numerical convergence is never
described as rigorous interval certification.

## Adversarial review of apparently novel results

Any apparently novel discovery is treated as a hypothesis requiring
adversarial review. The burden of proof is on the claimant to demonstrate:

1. Correct transcription of literature parameters (primary-source verification)
2. Reproducible computation with recorded tolerances
3. Independence from numerical artifacts
4. Distinction between sign changes across discontinuities and genuine
   periodic orbits

Negative results and failed reasoning are preserved, not deleted.

## Known limitations of language-model reasoning

- LLMs can hallucinate parameter values, citations, and mathematical facts.
  Every literature value is checked against the primary source (rendered
  equations, not extracted text).
- LLMs cannot verify the correctness of their own code. All code is tested.
- LLMs are prone to transcription errors (e.g., dropped superscripts in PDF
  text extraction). All transcribed equations are re-verified against the
  rendered source.
- LLM output is non-deterministic; the same prompt may yield different
  results. All results are reproduced before being recorded.

## Research workflow

1. **Formulation** — a mathematical question is formulated by the human lead.
2. **AI-assisted hypothesis generation** — Nemotron suggests approaches,
   literature, and implementations.
3. **Primary-source verification** — all literature values are checked against
   rendered equations in the original publication.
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

## Research integrity

- No unverified model-generated proofs are presented as discoveries.
- AI assistance is disclosed in CLAIMS.md and documentation.
- No CLA or copyright assignment is required.
- The distinction between numerical observations, exact symbolic identities,
  interval-certified statements, and proven mathematical theorems is always
  maintained.
