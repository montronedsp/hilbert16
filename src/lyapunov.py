# Copyright (C) 2026 Andrea Montrone
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Milestone 3: Lyapunov (focus) quantities for a planar quadratic weak focus.

System (linear part normalised to a centre, Bautin form):
    x' = -y + P(x, y),      y' = x + Q(x, y)
    P = a20 x^2 + a11 x y + a02 y^2
    Q = b20 x^2 + b11 x y + b02 y^2

Method (Bautin/Lyapunov recursion):
  Seek a Lyapunov function V = r^2 + V_3 + V_4 + ... with V_k homogeneous
  of degree k and zero angular mean, such that
      dV/dt = L(V_k) + N_k,   L = -y d/dx + x d/dy,
      N_k = P * (V_{k-1})_x + Q * (V_{k-1})_y,   V_2 = r^2.
  At even degree k = 2m the radial (angular-mean) part of N_k is the focal
  quantity  sigma_k = C_k (x^2+y^2)^m ; sigma_k = 0 for odd k.
  The weak-focus order is the first even k with sigma_k != 0.
  By Bautin's theorem a quadratic weak focus has order <= 3, hence at most 3
  small-amplitude limit cycles can bifurcate from one focus; a 5th small cycle
  from a single quadratic focus is therefore ruled out.

Notes:
  - L is singular on r^k for even k (kernel); the kernel element is removed by
    subtracting the angular mean after each solve.
  - All arithmetic is exact rational (sympy), so the focal quantities are
    symbolic polynomials in the six parameters.

References:
  Bautin, N. N. (1954). On the number of limit cycles which appear with the
  variation of coefficients from an equilibrium position of focus or center type.
  Amer. Math. Soc. Transl. (the Bautin ideal / focus quantities).
  Chicone, C. (1999). Ordinary Differential Equations with Applications,
  Springer. (Lyapunov quantities / center-focus problem.)
  Perko, L. (1991). Differential Equations and Dynamical Systems, Springer.
"""
import sympy as sp
from sympy import Poly, expand, diff, Matrix, Symbol, Integer, Rational, factorial

x, y = sp.symbols('x y')
a20, a11, a02, b20, b11, b02 = sp.symbols('a20 a11 a02 b20 b11 b02')
PARAMS = [a20, a11, a02, b20, b11, b02]

P = a20*x**2 + a11*x*y + a02*y**2
Q = b20*x**2 + b11*x*y + b02*y**2
R2 = x**2 + y**2


def angular_mean(h, x, y):
    """Angular mean of a homogeneous polynomial h of total degree 2m:
    returns c*(x^2+y^2)^m where c = average over the circle; 0 for odd degree.
    Formula: <x^(2p) y^(2q)> = (2p)!(2q)! / (4^m p! q! m!)  with p+q=m.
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


def _lie_derivative_matrix(k, x, y):
    """Matrix of L = -y d/dx + x d/dy on homogeneous degree-k polys."""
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


def _solve_linear(M, hvec):
    """Particular solution of M g = hvec (consistent), free variables = 0."""
    n = M.cols
    aug = M.row_join(hvec)
    rref, pivots = aug.rref()
    gvec = Matrix.zeros(n, 1)
    for row, col in enumerate(pivots):
        if col < n:
            gvec[col] = rref[row, n]
    return gvec


def solve_L(h, x, y, k):
    """Solve L(V_k) = h (h homogeneous degree k, zero angular mean),
    returning the zero-mean homogeneous V_k."""
    h = expand(h)
    M, monoms, idx = _lie_derivative_matrix(k, x, y)
    pe = Poly(h, x, y)
    hvec = Matrix([pe.coeff_monomial(x**(k - t) * y**t) for t in range(k + 1)])
    gvec = _solve_linear(M, hvec)
    g = Integer(0)
    for t in range(k + 1):
        g += gvec[t] * monoms[t]
    g = expand(g - angular_mean(g, x, y))  # kill kernel element r^k (even k)
    return g


def compute_focal_quantities(max_degree=8):
    """Recursively compute V_k and the focal quantities sigma_k (even k).

    Returns (V, focals, param_polys):
      V          : dict {k: V_k}
      focals     : dict {k: sigma_k = C_k * R2^(k/2)} for even k, 0 for odd k
      param_polys: dict {k: C_k} pure parameter polynomial for even k
    """
    V = {2: R2}
    focals = {}
    param_polys = {}
    for k in range(3, max_degree + 1):
        Vprev = V[k - 1]
        N = expand(P * diff(Vprev, x) + Q * diff(Vprev, y))
        if k % 2 == 0:
            rad = angular_mean(N, x, y)        # = C_k * R2^(k/2)
            focals[k] = rad
            # Extract the pure parameter coefficient C_k: at (x=1,y=0), R2=1.
            param_polys[k] = expand(rad).subs({x: 1, y: 0})
            nonrad = expand(N - rad)
        else:
            focals[k] = Integer(0)
            param_polys[k] = Integer(0)
            nonrad = N
        V[k] = solve_L(expand(-nonrad), x, y, k)
    return V, focals, param_polys


def focal_parameter_polynomial(k):
    """Return C_k = sigma_k / R2^(k/2), a pure polynomial in PARAMS."""
    _, _, param_polys = compute_focal_quantities(k)
    return param_polys[k]


# Precomputed first focal quantities (degree 4, 6, 8).
SIGMA4_PARAM = None
SIGMA6_PARAM = None
SIGMA8_PARAM = None


def _init():
    global SIGMA4_PARAM, SIGMA6_PARAM, SIGMA8_PARAM
    SIGMA4_PARAM = focal_parameter_polynomial(4)
    SIGMA6_PARAM = focal_parameter_polynomial(6)
    SIGMA8_PARAM = focal_parameter_polynomial(8)


_init()


def sigma4():
    return SIGMA4_PARAM


def sigma6():
    return SIGMA6_PARAM


def sigma8():
    return SIGMA8_PARAM


def subs_num(poly, vals):
    """Evaluate a sympy polynomial at numeric PARAMS (vals maps symbol->float)."""
    return float(poly.subs(vals))


if __name__ == "__main__":
    print("sigma4 / R2^2 =")
    print(sp.factor(SIGMA4_PARAM))
    print()
    print("sigma6 / R2^3 =")
    print(sp.factor(SIGMA6_PARAM))
    print()
    print("sigma8 / R2^4 =")
    print(sp.factor(SIGMA8_PARAM))
