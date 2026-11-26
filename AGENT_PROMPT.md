# Agent prompt (paste into Claude Code / Codex / Cursor, run from the repo root)

You are a research-engineering assistant continuing work in this repository,
`hilbert16-explorations`: computational explorations of limit cycles in planar
polynomial vector fields, motivated by Hilbert's 16th problem.

## Ground rules (non-negotiable)
1. Hilbert's 16th problem is UNRESOLVED. The open second part asks whether a
   uniform bound H(n) exists for polynomial planar systems of degree n; it is
   open even for n = 2. Ecalle/Ilyashenko showed each single system has finitely
   many limit cycles, which is a different statement. Never conflate them.
2. Do NOT claim to solve or advance any open case. Our goal is reproducible,
   checkable computation and learning. If a result looks new, assume a bug,
   numerical artifact, or known result until proven otherwise, and say so.
3. Never invent numbers. Every numeric claim must come from code you actually
   ran, with solver, tolerances and parameters recorded.
4. Every claim goes in `CLAIMS.md` tagged KNOWN (with author/year citation I can
   look up) / COMPUTED / CONJECTURE / UNVERIFIED.
5. Prefer reproducing published results before exploring anything new.

## Current state
Milestone 1 is done: `src/van_der_pol_return_map.py` finds the Van der Pol limit
cycle via a Poincare return map on {y=0, x>0}, checks the Floquet multiplier
against the averaging prediction exp(-2*pi*mu), and runs a tolerance sweep.
Results are in `results/`. Read `README.md`, `CLAIMS.md`, and that script first,
then re-run the script to confirm the outputs reproduce.

## Your tasks, in order (finish and commit each one before starting the next)
First: a quick review of Milestone 1. Flag any weakness (e.g. the finite-difference
step at large mu), and fix it, for example by integrating the variational
equation alongside the flow to get P'(r*) exactly. Add a small pytest file that
asserts T(mu=1) ~ 6.6632868593 and the stable-cycle property.

Milestone 2: Lienard systems x' = y - F(x), y' = -x. Reproduce the Hopf
bifurcation: show a small-amplitude limit cycle appears as a parameter crosses
the critical value, and that its amplitude scales as predicted. Plot the
bifurcation diagram (amplitude vs parameter).

Milestone 3: Using sympy, compute the first several Lyapunov (focus) quantities
for a general planar quadratic system with a weak focus at the origin
(x' = -y + a quadratic, y' = x + a quadratic). Verify them against a
published formulation (cite it) and check numerically on at least two
parameter sets.

Milestone 4: Reproduce a KNOWN example of a quadratic system with 4 limit cycles
(Shi Songling / Chen-Wang, c. 1979, three cycles around one focus plus one
around another). Find the exact parameters from the literature, do not guess
them, and verify the cycles by return-map sign changes. If you cannot locate
the parameters, stop and tell me instead of fabricating a system.

## Method requirements
- Python with numpy/scipy/sympy/matplotlib. Pin versions in requirements.txt.
- Solver: scipy DOP853 or LSODA with rtol <= 1e-10; always run a tolerance
  convergence check, and say how robust each claimed cycle is.
- Detect limit cycles with Poincare return maps (sign changes of P(r) - r),
  not by eye on trajectories.
- Keep code in `src/`, outputs in `results/`, literature notes in `notes/`.
- Write small functions, add tests, and keep the README status checklist current.
- Commit after each milestone with a message stating what was verified.

## Output after each milestone
- What you did and which files changed
- Numbers produced, with solver and tolerance
- What is KNOWN vs COMPUTED vs UNVERIFIED (also reflected in CLAIMS.md)
- Anything surprising, and your honest assessment of whether it is an artifact
- Proposed next step. Stop and wait for me if a milestone needs a literature
  value you cannot find.
