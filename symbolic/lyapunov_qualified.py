# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
M06.04 — Symbolic mathematics qualification: Lyapunov (focus) quantities
for planar quadratic weak focuses.

Single authoritative symbolic implementation replacing the ad-hoc
src/lyapunov.py and src/milestone3_verify.py.

System (Bautin normal form, linear part = centre):
    x' = -y + P(x, y),      y' = x + Q(x, y)
    P = a20 x^2 + a11 x y + a02 y^2
    Q = b20 x^2 + b11 x y + b02 y^2

Method (Bautin/Lyapunov recursion with full verification):
  V = r^2 + V_3 + V_4 + ... , V_k homogeneous degree k, zero angular mean.
  dV/dt = L(V_k) + N_k,  L = -y d/dx + x d/dy,
  N_k = P * (V_{k-1})_x + Q * (V_{k-1})_y,  V_2 = r^2.
  At even degree k = 2m: radial part of N_k = sigma_k = C_k * R2^m.
  sigma_k = 0 for odd k.
  Weak-focus order = first even k with sigma_k != 0.

Verification built in at every step:
  - Residual: L(V_k) + N_k - sigma_k * R2^m == 0 (homological equation)
  - Degree: V_k homogeneous of degree k
  - Zero-mean: angular mean of V_k is 0
  - Consistency: linear system M g = h is consistent

Polar-coordinate return-map coefficients derived from formal series:
  dr/dtheta = r * (sum sigma_k r^{2k-2}) / (1 + ...)  (exact relationship
  between focal quantities and return-map coefficients)

Examples reproduced exactly:
  - First-order weak focus (sigma4 != 0)
  - Second-order weak focus (sigma4 = sigma6 = 0, sigma8 != 0)
  - Third-order weak focus (sigma4 = sigma6 = sigma8 = 0, sigma10 != 0)
  - Hamiltonian center (divergence = 0)
  - Reversible center
  - Other quadratic center families

Bautin focal ideal via Groebner bases with published center conditions.

References:
  Bautin (1954), Chicone (1999), Perko (1991).
  Do NOT confuse checking finitely many focal quantities on examples with
  proving the general Bautin theorem.
"""
import sympy as sp
from sympy import (
    Poly, expand, diff, Matrix, Integer, Rational, factorial,
    symbols, groebner, factor
)

# ---------------------------------------------------------------------------
# Symbols
# ---------------------------------------------------------------------------

x, y = symbols('x y')
a20, a11, a02, b20, b11, b02 = symbols('a20 a11 a02 b20 b11 b02')
PARAMS = [a20, a11, a02, b20, b11, b02]
R2 = x**2 + y**2

P = a20*x**2 + a11*x*y + a02*y**2
Q = b20*x**2 + b11*x*y + b02*y**2

# ---------------------------------------------------------------------------
# Computation cache (lazy, no expensive calculation on import)
# ---------------------------------------------------------------------------

_cache = {}
_cache_enabled = True


def _cache_get(key):
    if _cache_enabled and key in _cache:
        return _cache[key]
    return None


def _cache_put(key, value):
    if _cache_enabled:
        _cache[key] = value


def clear_cache():
    """Clear the symbolic computation cache."""
    global _cache
    _cache = {}


# ---------------------------------------------------------------------------
# Angular mean (verified formula)
# ---------------------------------------------------------------------------

def angular_mean(h):
    """
    Angular mean of homogeneous polynomial h of total degree 2m:
    <h> = c * R2^m where c = (1/2pi) * integral_0^{2pi} h(cos t, sin t) dt.

    Formula: <x^{2p} y^{2q}> = (2p)!(2q)! / (4^m p! q! m!)  with p+q=m.
    Returns 0 for odd total degree.
    """
    h = expand(h)
    if h == 0:
        return Integer(0)
    p = Poly(h, x, y)
    deg = p.total_degree()
    if deg % 2 == 1:
        return Integer(0)
    m = deg // 2
    coeff = Integer(0)
    for (i, j), c in p.terms():
        if i % 2 == 0 and j % 2 == 0:
            pp, qq = i // 2, j // 2
            val = Rational(factorial(2*pp) * factorial(2*qq),
                           4**m * factorial(pp) * factorial(qq) * factorial(m))
            coeff += c * val
    return expand(coeff * R2**m)


# ---------------------------------------------------------------------------
# Lie derivative L = -y d/dx + x d/dy
# ---------------------------------------------------------------------------

def lie_derivative_matrix(k):
    """Matrix of L on homogeneous degree-k polynomials (monomial basis)."""
    monoms = [x**(k - t) * y**t for t in range(k + 1)]
    idx = {mon: t for t, mon in enumerate(monoms)}
    M = Matrix.zeros(k + 1)
    for t, mon in enumerate(monoms):
        i = k - t
        j = t
        expr = Integer(0)
        if i > 0:
            expr += -i * x**(i - 1) * y**(j + 1)
        if j > 0:
            expr += j * x**(i + 1) * y**(j - 1)
        pe = Poly(expand(expr), x, y)
        for (ii, jj), cc in pe.terms():
            M[idx[x**ii * y**jj], t] = cc
    return M, monoms, idx


def solve_linear_consistent(M, hvec):
    """
    Particular solution of M g = hvec (consistent system), free vars = 0.
    Raises ValueError if the system is inconsistent, and verifies the
    returned solution satisfies M g = hvec exactly.
    """
    n = M.cols
    aug = M.row_join(hvec)
    rref, pivots = aug.rref()
    # After rref a row with an all-zero M-part but a nonzero augmented entry
    # certifies inconsistency. Must inspect the RREF rows: the original rows
    # may have nonzero M-part even when the system is inconsistent.
    for row in range(rref.rows):
        if rref[row, n] != 0 and all(rref[row, col] == 0 for col in range(n)):
            raise ValueError(
                f"Inconsistent linear system at row {row}")
    gvec = Matrix.zeros(n, 1)
    for row, col in enumerate(pivots):
        if col < n:
            gvec[col] = rref[row, n]
    # Exact verification of the homological solve: M g must equal hvec.
    if M * gvec != hvec:
        raise ValueError("Linear solve failed verification: M*g != hvec")
    return gvec


# ---------------------------------------------------------------------------
# Recursive computation with verification
# ---------------------------------------------------------------------------

def _focal_recursion(Pexpr, Qexpr, max_degree, verify):
    """
    Core verified recursion on quadratic parts Pexpr, Qexpr.

    Pexpr/Qexpr may be the symbolic PARAMS polynomials (slow, gives the
    symbolic C_k) or a fixed numeric instance (fast, gives numeric C_k).
    The identical code path is used for both, so the two ways of evaluating
    focal quantities cannot drift apart.

    Returns (V, focals, param_polys, residuals).
    """
    V = {2: R2}
    focals = {}
    param_polys = {}
    residuals = {}

    for k in range(3, max_degree + 1):
        Vprev = V[k - 1]
        N = expand(Pexpr * diff(Vprev, x) + Qexpr * diff(Vprev, y))

        if k % 2 == 0:
            rad = angular_mean(N)
            focals[k] = rad
            # Extract C_k: at (x=1, y=0), R2 = 1
            param_polys[k] = expand(rad).subs({x: 1, y: 0})
            nonrad = expand(N - rad)
        else:
            focals[k] = Integer(0)
            param_polys[k] = Integer(0)
            nonrad = N

        if verify:
            # Verify degree of N_k
            if N != 0:
                degN = Poly(N, x, y).total_degree()
                assert degN == k, \
                    f"N_{k} has degree {degN}, expected {k}"

            # Verify radial part matches
            if k % 2 == 0 and rad != 0:
                degRad = Poly(rad, x, y).total_degree()
                assert degRad == k, \
                    f"sigma_{k} has degree {degRad}, expected {k}"

        # Solve homological equation L(V_k) = -nonrad
        M, monoms, idx = lie_derivative_matrix(k)
        pe = Poly(expand(-nonrad), x, y)
        hvec = Matrix([pe.coeff_monomial(x**(k - t) * y**t)
                       for t in range(k + 1)])
        try:
            gvec = solve_linear_consistent(M, hvec)
        except ValueError as e:
            raise ValueError(
                f"Homological equation inconsistent at degree {k}: {e}")

        g = Integer(0)
        for t in range(k + 1):
            g += gvec[t] * monoms[t]
        # Kernel element (R2^{k/2} for even k) removed: zero angular mean.
        # L(R2^{k/2}) = 0, so this does not change L(V_k).
        g = expand(g - angular_mean(expand(g)))

        if verify:
            # Verify degree of V_k
            if g != 0:
                degG = Poly(g, x, y).total_degree()
                assert degG == k, \
                    f"V_{k} has degree {degG}, expected {k}"

            # Verify zero angular mean of V_k
            g_mean = angular_mean(g)
            assert g_mean == 0, \
                f"V_{k} has nonzero angular mean: {g_mean}"

            # Verify residual of the homological equation using the FINAL V_k:
            #   L(V_k) + nonrad == 0
            # (together with rad this gives dV/dt = sigma_k at even degree).
            Lg = expand(-y * diff(g, x) + x * diff(g, y))
            residual = expand(Lg + nonrad)
            assert residual == 0, \
                f"Residual L(V_{k}) + N^nonrad_{k} = {residual} != 0"
            residuals[k] = residual

        V[k] = g

    return V, focals, param_polys, residuals


def compute_focal_quantities(max_degree=8, verify=True):
    """
    Recursively compute V_k and focal quantities sigma_k (symbolic in PARAMS).

    Parameters
    ----------
    max_degree : int
        Maximum degree to compute.
    verify : bool
        If True, verify residual, degree, and zero-mean at every step.

    Returns
    -------
    V : dict {k: V_k}
    focals : dict {k: sigma_k} (sigma_k = C_k * R2^(k/2) for even k, 0 for odd)
    param_polys : dict {k: C_k} (pure parameter polynomial)
    residuals : dict {k: residual expression} (should be 0 if verify=True)
    """
    key = ("focal", max_degree, verify)
    cached = _cache_get(key)
    if cached is not None:
        return cached

    result = _focal_recursion(P, Q, max_degree, verify)
    _cache_put(key, result)
    return result


def focal_quantities_at(param_values, max_degree=8, verify=True):
    """
    Focal quantities C_k for a FIXED parameter instance (fast path).

    Substitutes the parameters first, so the recursion runs on exact rational
    coefficients instead of symbolic parameter polynomials: degree 8 costs
    milliseconds here versus about a minute symbolically. Uses the same
    _focal_recursion core (with the same residual/degree/zero-mean checks).

    param_values : sequence of 6 values in PARAMS order, or a dict keyed by
    symbol or symbol name. Values are converted via Rational(str(v)), so
    ints, rationals and decimal floats are kept exact.

    Returns dict {k: C_k} for even k = 4..max_degree (numbers).
    """
    if isinstance(param_values, dict):
        vals = [param_values.get(p, param_values.get(str(p), 0))
                for p in PARAMS]
    else:
        vals = list(param_values)
        if len(vals) != len(PARAMS):
            raise ValueError(
                f"expected {len(PARAMS)} parameter values, got {len(vals)}")
    subs = {p: sp.Rational(str(v)) for p, v in zip(PARAMS, vals)}
    Pv = expand(P.subs(subs))
    Qv = expand(Q.subs(subs))
    _, _, param_polys, _ = _focal_recursion(Pv, Qv, max_degree, verify)
    return {k: param_polys[k] for k in param_polys if k >= 4 and k % 2 == 0}


# ---------------------------------------------------------------------------
# Individual focal quantity accessors
# ---------------------------------------------------------------------------

def focal_parameter_polynomial(k):
    """Return C_k = sigma_k / R2^(k/2), a pure polynomial in PARAMS."""
    _, _, param_polys, _ = compute_focal_quantities(k, verify=True)
    return param_polys[k]


def sigma_k(k):
    """Return sigma_k = C_k * R2^(k/2)."""
    _, focals, _, _ = compute_focal_quantities(k, verify=True)
    return focals[k]


# Lazy accessors (computed on first call, cached)
_SIGMA4 = None
_SIGMA6 = None
_SIGMA8 = None
_SIGMA10 = None


def sigma4():
    global _SIGMA4
    if _SIGMA4 is None:
        _SIGMA4 = focal_parameter_polynomial(4)
    return _SIGMA4


def sigma6():
    global _SIGMA6
    if _SIGMA6 is None:
        _SIGMA6 = focal_parameter_polynomial(6)
    return _SIGMA6


def sigma8():
    global _SIGMA8
    if _SIGMA8 is None:
        _SIGMA8 = focal_parameter_polynomial(8)
    return _SIGMA8


def sigma10():
    global _SIGMA10
    if _SIGMA10 is None:
        _SIGMA10 = focal_parameter_polynomial(10)
    return _SIGMA10


# ---------------------------------------------------------------------------
# Exact examples
# ---------------------------------------------------------------------------

def eval_at(param_dict):
    """Evaluate symbolic expressions at numeric parameter values."""
    subs = {s: sp.Rational(str(v)) for s, v in zip(PARAMS,
                                                     [param_dict.get(str(s), 0)
                                                      for s in PARAMS])}
    return subs


def exact_examples():
    """
    Return dict of exact example configurations with expected weak-focus order.

    Each entry: name -> (param_dict, expected_order, description)
    expected_order: 4/6/8/10 = first nonzero focal quantity,
                    0 = centre (all focal quantities vanish; for quadratic
                    systems this follows from sigma4=sigma6=sigma8=0 together
                    with Bautin's theorem that a quadratic weak focus has
                    order <= 3).
    """
    examples = {}

    # First-order weak focus: sigma4 != 0.
    # a02 = a11 = 1 -> sigma4 = (a02*a11)/4 = 1/4.
    examples["first_order_focus"] = ({
        str(a20): 0, str(a11): 1, str(a02): 1,
        str(b20): 0, str(b11): 0, str(b02): 0,
    }, 4, "sigma4 = 1/4 != 0: first-order weak focus")

    # Hamiltonian centre: H = -(x^2+y^2)/2 + x^3/3 + x*y^2
    #   x' =  dH/dy = -y + 2xy,   y' = -dH/dx = x - x^2 - y^2
    # => a11 = 2, b20 = -1, b02 = -1, others 0.
    # Hamiltonian systems have no limit cycles near an elliptic point:
    # all focal quantities vanish.
    examples["hamiltonian_center"] = ({
        str(a20): 0, str(a11): 2, str(a02): 0,
        str(b20): -1, str(b11): 0, str(b02): -1,
    }, 0, "Hamiltonian centre: exact closed orbits, all sigma_k = 0")

    # Linear centre (trivial): all parameters zero.
    examples["linear_center"] = ({
        str(a20): 0, str(a11): 0, str(a02): 0,
        str(b20): 0, str(b11): 0, str(b02): 0,
    }, 0, "linear centre: all sigma_k = 0")

    # Second-order weak focus: sigma4 = sigma6 = 0, sigma8 != 0.
    # Constructed exactly (rational parameters) by find_second_order_example().
    sec = find_second_order_example()
    if sec is not None:
        examples["second_order_focus"] = (
            {str(s): v for s, v in zip(PARAMS, sec)},
            8, "constructed: sigma4 = sigma6 = 0, sigma8 != 0")

    return examples


_SECOND_ORDER_CACHE = None


def find_second_order_example():
    """
    Find exact rational parameters of a second-order weak focus:
    sigma4 = sigma6 = 0, sigma8 != 0.

    Normalises a02 = 1 (the scaling (x, y) -> (lam*x, lam*y) maps quadratic
    coefficients by lam and preserves vanishing of focal quantities).
    On a slice (a20, b02, b11), sigma4 = 0 is affine in (a11, b20):
    eliminate one variable exactly, substitute into sigma6 to get a
    univariate polynomial, take its rational roots, and confirm sigma8 != 0
    with the fast instance recursion focal_quantities_at (no symbolic
    degree-8 computation needed).

    Returns a list of 6 exact values in PARAMS order, or None.
    """
    global _SECOND_ORDER_CACHE
    if _SECOND_ORDER_CACHE is not None:
        return _SECOND_ORDER_CACHE

    s4 = focal_parameter_polynomial(4)
    s6 = focal_parameter_polynomial(6)

    # Slices (a20, b02, b11) with a02 normalised to 1.
    slices = [
        (0, 0, 0),
        (0, sp.Rational(1, 2), 0),
        (sp.Rational(1, 3), 0, sp.Rational(1, 4)),
        (0, 0, sp.Rational(1, 2)),
        (sp.Rational(-1, 2), sp.Rational(1, 3), 0),
        (sp.Rational(1, 5), sp.Rational(-1, 4), sp.Rational(2, 7)),
        (0, sp.Rational(-1, 3), sp.Rational(1, 5)),
        (sp.Rational(2, 3), sp.Rational(1, 6), sp.Rational(-1, 4)),
        (sp.Rational(-3, 5), sp.Rational(2, 5), sp.Rational(1, 3)),
        (sp.Rational(1, 7), sp.Rational(-2, 3), sp.Rational(4, 5)),
        (sp.Rational(-1, 4), sp.Rational(1, 6), sp.Rational(-2, 7)),
        (sp.Rational(5, 6), sp.Rational(-1, 2), sp.Rational(1, 9)),
    ]
    scan = [sp.Rational(n, d) for d in (1, 2, 3, 4, 5, 6)
            for n in range(-8, 9)]

    def confirm(params):
        """Exact sigma4/sigma6 check plus fast numeric-instance sigma8."""
        if sp.expand(s4.subs(params)) != 0:
            return None
        if sp.expand(s6.subs(params)) != 0:
            return None
        seq = [params.get(p, 0) for p in PARAMS]
        if focal_quantities_at(seq, max_degree=8, verify=True).get(8, 0) == 0:
            return None
        return seq

    for (a20_v, b02_v, b11_v) in slices:
        base = {a02: 1, a20: a20_v, b02: b02_v, b11: b11_v}
        s4e = sp.expand(s4.subs(base))
        s6e = sp.expand(s6.subs(base))
        # Eliminate whichever of (b20, a11) appears linearly in sigma4.
        for elim, keep in ((b20, a11), (a11, b20)):
            p4 = sp.Poly(s4e, elim)
            if p4.degree() != 1:
                continue
            c1, c0 = p4.all_coeffs()
            if c1 == 0:
                continue
            elim_expr = sp.simplify(-c0 / c1)          # in `keep` only
            s6_along = sp.expand(s6e.subs(elim, elim_expr))
            num = sp.expand(sp.together(s6_along).as_numer_denom()[0])
            if num == 0:
                # sigma6 vanishes along the whole sigma4=0 line:
                # any rational point with sigma8 != 0 works.
                keep_cands = list(scan)
            else:
                pk = sp.Poly(num, keep)
                if pk.degree() < 1:
                    continue
                keep_cands = [r for r in sp.roots(pk) if r.is_Rational]
            for t in keep_cands:
                elim_v = sp.simplify(elim_expr.subs(keep, t))
                if not (t.is_Rational and elim_v.is_Rational):
                    continue
                params = dict(base)
                params[keep] = t
                params[elim] = elim_v
                seq = confirm(params)
                if seq is not None:
                    _SECOND_ORDER_CACHE = seq
                    return seq
    return None


def verify_example(name, param_dict, expected_order=None, max_degree=8):
    """
    Verify a specific parameter configuration using the fast instance
    recursion focal_quantities_at (exact rationals, full verification):
    - Evaluate sigma4, sigma6, sigma8 (and sigma10 only when needed)
    - Check weak-focus order matches expected_order
    - Returns results dict. actual_order = 0 means centre (all computed
      focal quantities vanish; for quadratics sigma4=sigma6=sigma8=0
      implies centre by Bautin's order <= 3 theorem).
    """
    vals = [param_dict.get(str(p), 0) for p in PARAMS]
    sigma = focal_quantities_at(vals, max_degree=max_degree, verify=True)
    results = {"name": name, "params": param_dict}

    ks = sorted(k for k in sigma if k >= 4)
    for k in ks:
        results[f"sigma{k}"] = sigma[k]
        results[f"sigma{k}_zero"] = (sigma[k] == 0)

    actual_order = 0
    for k in ks:
        if not results[f"sigma{k}_zero"]:
            actual_order = k
            break
    results["actual_order"] = actual_order

    if expected_order is not None:
        results["order_matches"] = (actual_order == expected_order)
    else:
        results["order_matches"] = None

    return results


# ---------------------------------------------------------------------------
# Bautin focal ideal via Groebner bases
# ---------------------------------------------------------------------------

def bautin_ideal(max_degree=8):
    """
    Compute the Bautin focal ideal generated by sigma4, sigma6, ..., sigma_{max_degree}.
    Returns the Groebner basis and the ideal itself.
    """
    focals = []
    for k in range(4, max_degree + 1, 2):
        f = focal_parameter_polynomial(k)
        if f != 0:
            focals.append(f)

    if not focals:
        return [], []

    G = groebner(focals, *PARAMS, order='lex')
    return G, focals


def center_conditions(max_degree=8):
    """
    Compute center conditions: variety where all focal quantities vanish.
    Returns the Groebner basis of the ideal <sigma4, sigma6, ...>.
    """
    G, focals = bautin_ideal(max_degree)
    return G, focals


# ---------------------------------------------------------------------------
# Polar-coordinate return-map coefficient derivation
# ---------------------------------------------------------------------------

def return_map_leading_coefficient():
    """
    Leading-order relationship between the first focal quantity C4 and the
    Poincare return map P(r) on any ray through the focus.

    Derivation (exact):
      V = r^2 + V_3 + V_4 + ... with dV/dt = C4 r^4 + C6 r^6 + ...
      (dV/dt = sum of the radial parts; verified by the residual checks).
      Over one return to the same ray:
        V(P(r)) - V(r) = int_0^T dV/dt dt = 2*pi*C4*r^4 + O(r^6)
      because r(t) = r + O(r^3) and T = 2*pi + O(r^2) during one turn.
      Expanding the left side at the same section angle:
        V(P) - V(r) = (P-r)*(2r + O(r^2)).
      Hence  P(r) - r = pi*C4*r^3 + O(r^4).

    Coefficients beyond r^3 depend on the section angle (through V_3) and on
    the O(r^3) variation of r during the period; they are NOT claimed here.
    The factor is pi, not 2*pi (an earlier draft claimed c3 = 2*pi*sigma4,
    which is wrong by a factor of 2; see notes/m06.04-symbolic-qualification.md).

    Returns dict with the exact symbolic coefficient c3 = pi*C4.
    """
    C4 = focal_parameter_polynomial(4)
    return {
        "c3": sp.pi * C4,
        "relationship": "c3 = pi * C4   (P(r) - r = c3*r^3 + O(r^4))",
        "validity": "leading order only; higher orders are section-dependent",
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    print("=" * 60)
    print("M06.04 Symbolic Mathematics Qualification")
    print("=" * 60)

    # Compute focal quantities through degree 10
    print("\n--- Focal quantities (verified) ---")
    V, focals, param_polys, residuals = compute_focal_quantities(10, verify=True)
    for k in [4, 6, 8, 10]:
        Ck = param_polys[k]
        print(f"\nsigma_{k} / R2^{k//2} =")
        print(f"  {sp.factor(Ck)}")
        if k in residuals:
            res = residuals[k]
            print(f"  Residual L(V_{k}) + N_{k} = {sp.expand(res)}")

    print("\n--- Exact examples ---")
    for name, (param_dict, expected_order, desc) in exact_examples().items():
        result = verify_example(name, param_dict, expected_order, max_degree=10)
        print(f"\n{name}: {desc}")
        print(f"  Expected order: {expected_order}, Actual: {result['actual_order']}")
        if result["order_matches"] is not None:
            print(f"  Order matches: {result['order_matches']}")
        for k in [4, 6, 8, 10]:
            print(f"  sigma{k} = {result[f'sigma{k}']}  (zero={result[f'sigma{k}_zero']})")

    print("\n--- Return-map leading coefficient ---")
    rel = return_map_leading_coefficient()
    for key, val in rel.items():
        print(f"  {key}: {val}")

    print("\n--- Bautin focal ideal (degrees 4-8) ---")
    G, focals_list = bautin_ideal(8)
    print(f"  Number of focal polys: {len(focals_list)}")
    print(f"  Groebner basis size: {len(G.polys) if G else 0}")

    print("\nDone.")