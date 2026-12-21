# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
M06.08 — First tractable original experiment: parameter continuation.

Continues the four Yu–Zeng (2020) limit cycles as lambda varies slightly
around the corrected value (-2 / 10^8), tracking each return-map fixed point
via Newton refinement. For each lambda the previous lambda's cycle position is
used as the centre of a small continuation bracket.

Exploratory only: documents how the cycles move under perturbation. Any
apparent birth/annihilation of a cycle would be a conjecture requiring
independent verification (interval certification, different solver).
Nothing here is a claimed advance on Hilbert's 16th problem.

Output: results/continuation_lambda.json
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import yuzeng_return_map as YZ

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)

EPS = float(YZ.PARAMS_YZ_EQ13["eps"])   # -0.001
DEL = float(YZ.PARAMS_YZ_EQ13["del"])   # -0.1

# lambda sweep around the corrected value -2 / 10^8.
# Start at -2e-8 (where the brackets are known to work) and continue outward.
LAM_START = -2.0e-8
LAM_END = -1.8e-8
LAM_STEPS = 9  # inclusive of both ends

# Initial brackets around the four double-precision cycles (lambda = -2e-8).
INITIAL_BRACKETS = {
    "LC1": (0.0032, 0.0038),
    "LC2": (0.0050, 0.0060),
    "LC3": (0.0300, 0.0320),
    "LC4": (0.0440, 0.0450),
}


def continue_cycle(label, bracket, lam_values):
    """Track one cycle across the lambda sweep by continuation."""
    y_lo, y_hi = bracket
    trace = []
    for lam in lam_values:
        res = YZ.refine_bracket_yz(
            y_lo, y_hi, lam, EPS, DEL,
            rtol=1e-11, atol=1e-13, t_max=100.0,
        )
        if res is None:
            # Continuation broke: stop tracking this cycle.
            break
        y_star, T, dPdy0, info = res
        trace.append({
            "lam": lam,
            "y_star": y_star,
            "period": T,
            "multiplier": dPdy0,
            "stable": abs(dPdy0) < 1 if dPdy0 is not None else None,
        })
        # Next continuation bracket: small window around the new position.
        half = 0.0002
        y_lo = max(y_star - half, y_star * 0.999)
        y_hi = y_star + half
    return trace


def main():
    lam_values = [LAM_START + (LAM_END - LAM_START) * i / (LAM_STEPS - 1)
                  for i in range(LAM_STEPS)]

    results = {"lam_values": lam_values, "cycles": {}}
    for label, bracket in INITIAL_BRACKETS.items():
        trace = continue_cycle(label, bracket, lam_values)
        results["cycles"][label] = trace
        print(f"--- {label}: {len(trace)} of {len(lam_values)} lambdas tracked ---")
        for row in trace:
            print(f"  lam={row['lam']:.3e}  y*={row['y_star']:.10f}  "
                  f"T={row['period']:.8f}  |mult|={abs(row['multiplier']):.6e}  "
                  f"stable={row['stable']}")

    out_path = os.path.join(RESULTS, "continuation_lambda.json")
    def to_jsonable(obj):
        if isinstance(obj, dict):
            return {k: to_jsonable(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [to_jsonable(v) for v in obj]
        if isinstance(obj, (float, int, bool, str)) or obj is None:
            return obj
        return float(obj)  # numpy scalars
    with open(out_path, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print(f"\nSaved continuation to {out_path}")


if __name__ == "__main__":
    main()
