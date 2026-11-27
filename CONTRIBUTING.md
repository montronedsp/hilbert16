# Contributing to Hilbert16

Hilbert16 is an independent computational mathematics research initiative
investigating the second part of Hilbert's Sixteenth Problem. Contributions
are welcome from mathematicians, numerical analysts, software engineers, and
AI-assisted researchers who share the project's commitment to reproducibility
and scientific integrity.

## No CLA or copyright assignment

There is no Contributor License Agreement and no copyright assignment
requirement. Contributors retain copyright over their original contributions,
which are licensed under GPL-3.0-or-later as part of the project.

## Standards for contributions

All contributions must meet the following standards:

### Reproducible computational experiments
Every numerical claim must be reproducible from the committed code, with
solver, tolerances, parameters, platform, and execution commands recorded.

### Exact mathematical formulations
All mathematical claims must be stated exactly, with definitions and
assumptions explicit. Approximate or heuristic claims must be labeled as such.

### Primary-source references
Literature values (parameters, equations, cycle counts) must be verified
against the rendered equations in the original publication, not against
extracted text or secondary summaries.

### Transparent computational methodology
Integration tolerances, solvers, maximum step sizes, working precision, and
convergence history must be recorded for every numerical result.

### Independent verification
Extraordinary claims require independent verification (different solver,
different precision, or independent implementation).

### Preservation of negative results
Negative results, failed experiments, and blocked milestones are preserved in
the repository, not deleted.

### Accurate authorship and attribution
Contributions are attributed to their human authors. AI assistance is
disclosed but not listed as authorship. No AI co-author metadata is added to
Git commits.

### License compliance
All contributions must be compatible with GPL-3.0-or-later (project software)
or CC BY 4.0 (project documentation). Third-party material retains its
original license.

## Claim taxonomy

Contributions must classify claims using the project's taxonomy:

- **KNOWN** — established results from citable literature
- **EXACTLY VERIFIED** — rigorously proven (e.g., interval arithmetic)
- **NUMERICALLY REPRODUCED** — computed and verified numerically
- **INTERVAL CERTIFIED** — verified via interval arithmetic / validated numerics
- **CONJECTURE** — unverified hypothesis
- **UNVERIFIED** — claimed but not yet checked
- **REFUTED** — shown to be incorrect
- **BLOCKED** — cannot proceed due to missing information or obstacle

## AI assistance disclosure

Any use of AI models in developing a contribution must be disclosed. AI output
is treated as a research hypothesis, not mathematical authority, and must be
independently verified before inclusion.

## Submission process

1. Fork the repository and create a feature branch.
2. Implement the contribution with tests.
3. Run the full test suite: `python -m pytest tests/`
4. Record all numerical results with tolerances and solver settings.
5. Update CLAIMS.md with the appropriate claim tags.
6. Submit a pull request with a clear description of the mathematical work.

## Research roadmap

Contributors should align with the project's research roadmap
(see README.md) and avoid blind, computationally expensive searches before
the mathematical infrastructure is qualified.

## Contact

Contribution decisions remain under the control of the human project lead.
No external announcements or publications are made without human approval.
