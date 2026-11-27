# Nemotron Scientific Case Study — Template

This directory accumulates genuine evidence about the usefulness and
limitations of NVIDIA Nemotron in mathematical research on Hilbert's Sixteenth
Problem. Each experiment is recorded using the format below.

## Case study record format

Each experiment is documented in a separate file named
`experiment-YYYYMMDD-short-description.md` with the following sections:

### Mathematical objective
The specific mathematical question or computation being attempted.

### Model and exact version
The AI model used (e.g., NVIDIA Nemotron 3.5 Super VL 120B-A12B-BF16) and its
exact version where known.

### Execution environment
Hardware, operating system, Python version, and dependency versions.

### Human instructions and intervention
The prompts given to the model and any human corrections or interventions
required during the experiment.

### Proposed mathematical approach
The approach suggested by the model, including any equations, algorithms, or
literature references it proposed.

### Implementation produced
The code or mathematical derivation produced, with a link to the relevant
commit.

### Computational verification
Results of running the implementation: tests passed, tolerances, convergence
studies, solver cross-validation.

### Independent review
Whether another model or a human expert reviewed the results, and their
findings.

### Errors or limitations encountered
Transcription errors, hallucinated parameters, failed convergences, or other
limitations observed during the experiment.

### Final scientific status
The current status of the experiment (e.g., NUMERICALLY REPRODUCED,
INTERVAL CERTIFIED, CONJECTURE, BLOCKED, REFUTED).

### Relevant Git commit
The commit SHA(s) associated with this experiment.

## Distinguishing successful autonomous reasoning from human-corrected work

Each record must clearly distinguish:
- Work the model produced autonomously that required no correction
- Work requiring human correction or intervention
- Work requiring another AI model's independent review

## Long-term objective

The accumulated case studies should form a credible, evidence-based record of
Nemotron's application to open mathematical research, suitable for sharing with
NVIDIA's Nemotron research team if the results justify doing so. No contact
with NVIDIA or external announcements are made at this stage.

## Current experiments

None yet. The first case study will document the M06.01-M06.03 work on the
Yu–Zeng 2020 four-cycle reproduction, including the transcription error
discovery (lambda = -2/10^8 vs. the incorrectly extracted -1/108) as an
example of an error requiring human correction.
