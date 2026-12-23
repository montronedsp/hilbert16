# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later
"""
H16-R02 Phase 1 — LC4 Floquet discrepancy diagnostic.

Problem: For LC4, the variational-equation multiplier (m11) and the
divergence/Liouville multiplier (exp(int div f dt)) disagree:
  m11_var  ≈ -1.69e-4  (negative!)
  div_mult ≈ +1.16e-4  (matches published |multiplier| = 1.1699e-4)

For a genuine periodic orbit on section x=0 where y'(T)=0, these MUST agree
(dP/dy0 = m11 = rho = exp(int div f dt)).

Diagnostics computed:
  1. det(M(T)) vs exp(g(T)) — Liouville's formula for the fundamental matrix.
     Holds for ANY flow, periodic or not. If violated, computational bug.
  2. m11 vs exp(g(T)) — should agree if y'(T) = 0.
  3. y'(T) at detected crossing — should be ~0 on section x=0.
  4. Trace check: trace(M) vs 1 + rho (eigenvalues of M are 1 and rho).
  5. Residual |P(y*) - y*| — is it really a fixed point?
  6. Sensitivity: vary integration tolerance, see if m11 converges.

Outputs: results/lc4_diagnostic.json
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "H16-R01", "src"))

import mpmath as mp

import return_map_qualified as Q

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)

LAM = mp.mpf('-0.00000002')
EPS = mp.mpf('-0.001')
DEL = mp.mpf('-0.1')
DPS = 50
H = mp.mpf('0.0002')
T_MAX = 20.0

# LC4 fixed point (from M06.02 / H16-R01)
Y0_LC4 = mp.mpf('0.04442714209864218')


def to_jsonable(obj):
    if isinstance(obj, mp.mpf):
        return mp.nstr(obj, 40)
    if isinstance(obj, dict):
        return {k: to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, float):
        return obj
    return obj


def main():
    results = {"parameter": {
        "lam": mp.nstr(LAM, 30), "eps": mp.nstr(EPS, 30), "del": mp.nstr(DEL, 30),
        "dps": DPS, "h": mp.nstr(H, 8), "y0": mp.nstr(Y0_LC4, 40)},
        "diagnostics": {}}

    print("=" * 70)
    print("LC4 Floquet discrepancy diagnostic (dps=%d, h=%s)" % (DPS, mp.nstr(H, 6)))
    print("=" * 70)

    # --- Full augmented integration, storing trajectory ---
    mp.dps = DPS
    rhs = Q.rhs_factory(LAM, EPS, DEL)
    aug_rhs = Q.aug_rhs_factory(LAM, EPS, DEL)
    ZERO = mp.mpf(0); ONE = mp.mpf(1)
    s0 = [ZERO, Y0_LC4, ONE, ZERO, ZERO, ONE, ZERO]

    # Integrate to one period (~4.68). First find the crossing by scanning.
    ts, states = Q.integrate_aug_store(Y0_LC4, DPS, H, T_MAX, aug_rhs)

    # Find first x=0 crossing from + to - after leaving section.
    # x(0)=0, dx/dt<0 → x goes negative. Find x<0 then x=0 crossing +→-.
    start_i = 1
    while start_i < len(ts) and ts[start_i] < mp.mpf('1e-7'):
        start_i += 1

    cross_idx = None
    x_prev = states[start_i][0]
    for i in range(start_i + 1, len(ts)):
        x_next = states[i][0]
        if x_prev > 0 and x_next < 0:
            cross_idx = i
            break
        x_prev = x_next

    if cross_idx is None:
        print("NO CROSSING FOUND", flush=True)
        results["diagnostics"]["error"] = "no crossing"
    else:
        t_lo, t_hi = ts[cross_idx - 1], ts[cross_idx]
        print("Crossing bracket: t in [%s, %s]" % (mp.nstr(t_lo, 10), mp.nstr(t_hi, 10)), flush=True)

        # Bisect crossing time
        lo, hi = t_lo, t_hi
        s_lo = list(states[cross_idx - 1])
        for _ in range(80):
            tm = (lo + hi) / 2
            _, sm = Q.integrate_from(s_lo, lo, DPS, H, tm, aug_rhs)
            if sm[0] > 0:
                lo = tm
                s_lo = list(sm)
            else:
                hi = tm
        t_cross = (lo + hi) / 2
        _, s_ret = Q.integrate_to(Y0_LC4, DPS, H, t_cross, aug_rhs, s0=s0)

        x_ret, y_ret = s_ret[0], s_ret[1]
        m00, m01, m10, m11 = s_ret[2], s_ret[3], s_ret[4], s_ret[5]
        gT = s_ret[6]

        T = t_cross
        residual = y_ret - Y0_LC4

        # --- Diagnostic 1: Liouville det(M) vs exp(g) ---
        detM = m00 * m11 - m01 * m10
        exp_g = mp.exp(gT)
        liouville_err = abs(detM - exp_g)

        # --- Diagnostic 2: m11 vs exp(g) ---
        m11_vs_exp_g = abs(m11 - exp_g)

        # --- Diagnostic 3: y'(T) ---
        # y' = f2 at crossing. f2 = x + x^2 + (...)xy. At x_ret ≈ 0, f2 ≈ 0.
        f2_at_cross = (x_ret + x_ret**2 +
                       (mp.mpf('-25') + 8 * EPS - 9 * DEL) * x_ret * y_ret)

        # --- Diagnostic 4: trace vs 1 + rho ---
        traceM = m00 + m11
        rho_exp_g = exp_g
        trace_check = abs(traceM - (1 + rho_exp_g))

        # --- Diagnostic 5: x'(T) transversality ---
        f1_at_cross = (LAM * x_ret - y_ret - mp.mpf(10) * x_ret**2
                       + (mp.mpf(5) + DEL) * x_ret * y_ret + y_ret**2)

        rec = {
            "t_cross": mp.nstr(t_cross, 30),
            "x_ret": mp.nstr(x_ret, 30),
            "y_ret": mp.nstr(y_ret, 30),
            "T": mp.nstr(T, 30),
            "residual": mp.nstr(residual, 30),
            "m00": mp.nstr(m00, 30),
            "m01": mp.nstr(m01, 30),
            "m10": mp.nstr(m10, 30),
            "m11": mp.nstr(m11, 30),
            "gT": mp.nstr(gT, 30),
            "detM": mp.nstr(detM, 30),
            "exp_gT": mp.nstr(exp_g, 30),
            "liouville_err": mp.nstr(liouville_err, 10),
            "m11_vs_exp_g": mp.nstr(m11_vs_exp_g, 10),
            "f2_at_cross": mp.nstr(f2_at_cross, 20),   # y'(T), should be ~0
            "f1_at_cross": mp.nstr(f1_at_cross, 20),   # x'(T), transversality
            "traceM": mp.nstr(traceM, 30),
            "trace_check_1_plus_rho": mp.nstr(trace_check, 10),
        }
        results["diagnostics"]["single_run"] = rec

        print("t_cross   = %s" % mp.nstr(t_cross, 15), flush=True)
        print("x_ret     = %s" % mp.nstr(x_ret, 15), flush=True)
        print("y_ret     = %s" % mp.nstr(y_ret, 15), flush=True)
        print("residual  = %s" % mp.nstr(residual, 10), flush=True)
        print("m11       = %s" % mp.nstr(m11, 15), flush=True)
        print("exp(gT)   = %s" % mp.nstr(exp_g, 15), flush=True)
        print("det(M)    = %s" % mp.nstr(detM, 15), flush=True)
        print("Liouville err detM-exp(gT) = %s" % mp.nstr(liouville_err, 6), flush=True)
        print("|m11 - exp(gT)| = %s" % mp.nstr(m11_vs_exp_g, 6), flush=True)
        print("y'(T) = f2(cross) = %s" % mp.nstr(f2_at_cross, 10), flush=True)
        print("x'(T) = f1(cross) = %s" % mp.nstr(f1_at_cross, 10), flush=True)
        print("trace(M) = %s, 1+rho = %s, diff = %s" %
              (mp.nstr(traceM, 12), mp.nstr(1 + rho_exp_g, 12),
               mp.nstr(trace_check, 6)), flush=True)

    # --- Tolerance sensitivity: does m11 converge as h -> 0? ---
    print("\n--- h-convergence of m11 and exp(gT) ---", flush=True)
    conv = []
    for hh in [mp.mpf('0.002'), mp.mpf('0.001'), mp.mpf('0.0005'), mp.mpf('0.0002')]:
        ts2, states2 = Q.integrate_aug_store(Y0_LC4, DPS, hh, T_MAX, aug_rhs)
        # find crossing similarly
        ci = None
        xp = states2[1][0]
        for i in range(2, len(ts2)):
            xn = states2[i][0]
            if xp > 0 and xn < 0:
                ci = i
                break
            xp = xn
        if ci is None:
            print("h=%s: no crossing" % mp.nstr(hh, 6), flush=True)
            continue
        tlo, thi = ts2[ci - 1], ts2[ci]
        lo, hi = tlo, thi
        slo = list(states2[ci - 1])
        for _ in range(60):
            tm = (lo + hi) / 2
            _, sm = Q.integrate_from(slo, lo, DPS, hh, tm, aug_rhs)
            if sm[0] > 0:
                lo = tm
                slo = list(sm)
            else:
                hi = tm
        tc = (lo + hi) / 2
        _, sr = Q.integrate_to(Y0_LC4, DPS, hh, tc, aug_rhs, s0=s0)
        m11_v = sr[5]
        gT_v = sr[6]
        expg_v = mp.exp(gT_v)
        detM_v = sr[2] * sr[5] - sr[3] * sr[4]
        rec = {"h": mp.nstr(hh, 8),
               "m11": mp.nstr(m11_v, 20),
               "exp_gT": mp.nstr(expg_v, 20),
               "m11_minus_expg": mp.nstr(m11_v - expg_v, 10),
               "detM_minus_expg": mp.nstr(detM_v - expg_v, 10),
               "residual": mp.nstr(sr[1] - Y0_LC4, 10)}
        conv.append(rec)
        print("h=%s: m11=%s  exp(gT)=%s  m11-exp(gT)=%s  detM-exp(gT)=%s" %
              (mp.nstr(hh, 6), mp.nstr(m11_v, 12), mp.nstr(expg_v, 12),
               mp.nstr(m11_v - expg_v, 6), mp.nstr(detM_v - expg_v, 6)),
              flush=True)
    results["diagnostics"]["h_convergence"] = conv

    out = os.path.join(RESULTS, "lc4_diagnostic.json")
    with open(out, "w") as f:
        json.dump(to_jsonable(results), f, indent=2)
    print("\nSaved to %s" % out, flush=True)


if __name__ == "__main__":
    main()
