# Research roadmap (M06.08)

This document collects the project's original-research objectives once the
benchmark infrastructure is trustworthy, together with a first tractable
experiment. Everything here is exploratory: none of it is a claimed advance on
Hilbert's 16th problem, and nothing here is presented as a proven result.

## Guiding principle

Never run a blind, computationally expensive search before the mathematical
infrastructure is qualified. Every experiment below starts from a *known*
configuration (a published limit-cycle example) and perturbs it in a
controlled, reproducible way. Negative results and failed experiments are
preserved, not deleted.

## Long-term research targets (legitimate objectives, not expected outcomes)

- H(2) >= 5: a quadratic system with 5 small-amplitude limit cycles from one
  focus (would improve the best known lower bound H(2) >= 4).
- H(2) <= 4: an upper bound for quadratic systems (wide open).
- Constructive lower-bound methods (Abelian integrals, Melnikov functions,
  near-Hamiltonian perturbations, bifurcation continuation).

Neither H(2) >= 5 nor H(2) <= 4 is represented as an expected outcome of this
project.

## Prioritized original experiments

1. **Parameter continuation of the Yu–Zeng four cycles.** Vary (lambda,
   epsilon, delta) slightly around the corrected Yu–Zeng (2020) values and
   track the four return-map fixed points via Newton refinement. Record how
   each cycle moves, which pairs collide in saddle-nodes, and whether a fifth
   cycle can be nudged into existence near a collision. Reproduces and
   extends the known H(2) >= 4 example; any fifth cycle found would be
   treated as a conjecture requiring independent verification.

2. **Displacement-function zero count.** For the Yu–Zeng system, scan the
   displacement function D(y) on the section x = 0, dx/dt < 0 over a wider
   y-range with tight tolerances and count sign changes. Confirms (or
   refutes) that exactly four cycles exist in the scanned range — supporting
   the reproduction of H(2) >= 4, not proving it.

3. **Near-Hamiltonian perturbation.** Take a Hamiltonian quadratic center and
   add a small dissipative perturbation; track how small cycles bifurcate.
   Explores the Melnikov / Abelian-integral connection constructively.

4. **Bifurcation continuation near saddle-nodes.** Follow a stable-unstable
   cycle pair as a parameter varies to the saddle-node where they annihilate;
   record the critical parameter and the cycle amplitudes at collision.

## First tractable experiment (completed below)

`research/continuation_lambda.py`: continue the four Yu–Zeng cycles as
lambda varies in [-2e-8, -1.8e-8], tracking each fixed point with Newton
refinement on the return map.

Status: NUMERICALLY REPRODUCED (exploratory continuation), not a new claim.

## What would change the project's status

- An INTERVAL CERTIFIED four-cycle (M06.07 unblocked with CAPD).
- A verified fifth small cycle from a quadratic focus (H(2) >= 5) — would be
  treated as a conjecture requiring independent review.
- None of these has occurred.
