import sympy as sp
from sympy import Poly, expand, diff, Matrix, Symbol, factorial, sqrt
import math

x, y = sp.symbols('x y')
# Quadratic part after linear normalization: x' = -y + P, y' = x + Q
a20, a11, a02, b20, b11, b02 = sp.symbols('a20 a11 a02 b20 b11 b02')
params = [a20, a11, a02, b20, b11, b02]

P = a20*x**2 + a11*x*y + a02*y**2
Q = b20*x**2 + b11*x*y + b02*y**2

r2 = x**2 + y**2

def angular_mean(h, x, y):
    """Angular mean of homogeneous polynomial h.
    Returns c*(x^2+y^2)^m for total degree 2m, else 0."""
    h = expand(h)
    if h == 0:
        return sp.Integer(0)
    p = Poly(h, x, y)
    deg = p.total_degree()
    if deg % 2 == 1:
        return sp.Integer(0)
    m = deg // 2
    coeff = sp.Integer(0)
    for (i, j), c in p.terms():
        if i % 2 == 0 and j % 2 == 0:
            pp = i // 2; qq = j // 2
            val = sp.Rational(factorial(2*pp)*factorial(2*qq),
                              4**m * factorial(pp)*factorial(qq)*factorial(m))
            coeff += c*val
    return expand(coeff * r2**m)

def build_L_matrix(k, x, y):
    """Matrix of L = -y d/dx + x d/dy on homogeneous degree-k polys."""
    monoms = [x**(k-t)*y**t for t in range(k+1)]
    M = Matrix.zeros(k+1)
    for t, mon in enumerate(monoms):
        i = k - t; j = t
        expr = sp.Integer(0)
        if i > 0:
            expr += -i * x**(i-1) * y**(j+1)
        if j > 0:
            expr += j * x**(i+1) * y**(j-1)
        pe = Poly(expand(expr), x, y)
        for (ii, jj), cc in pe.terms():
            M[x**ii*y**jj, t] = cc  # sympy Matrix allows monomial key? use index
    return M, monoms

# Rebuild with integer indices (Mon key may not work reliably)
def build_L_matrix(k, x, y):
    monoms = [x**(k-t)*y**t for t in range(k+1)]
    idx = {mon: t for t, mon in enumerate(monoms)}
    M = Matrix.zeros(k+1)
    for t, mon in enumerate(monoms):
        i = k - t; j = t
        expr = sp.Integer(0)
        if i > 0:
            expr += -i * x**(i-1) * y**(j+1)
        if j > 0:
            expr += j * x**(i+1) * y**(j-1)
        pe = Poly(expand(expr), x, y)
        for (ii, jj), cc in pe.terms():
            M[idx[x**ii*y**jj], t] = cc
    return M, monoms, idx

def solve_M(M, hvec):
    """Particular solution of M g = hvec (consistent system); free vars = 0."""
    n = M.cols
    aug = M.row_join(hvec)
    rref, pivots = aug.rref()
    gvec = Matrix.zeros(n, 1)
    for row, col in enumerate(pivots):
        if col < n:
            gvec[col] = rref[row, n]
    return gvec

def solve_L(h, x, y, k):
    """Solve L(V_k) = h (h homogeneous degree k, zero angular mean).
    Returns zero-mean homogeneous V_k."""
    h = expand(h)
    M, monoms, idx = build_L_matrix(k, x, y)
    pe = Poly(h, x, y)
    hvec = Matrix([pe.coeff_monomial(x**(k-t)*y**t) for t in range(k+1)])
    gvec = solve_M(M, hvec)
    g = sp.Integer(0)
    for t in range(k+1):
        g += gvec[t]*monoms[t]
    g = expand(g)
    # force zero angular mean (kernel element r^k for even k)
    g = expand(g - angular_mean(g, x, y))
    return g

# Recursion: V[2]=x^2+y^2 ; D_k = L(V_k)+N_k, N_k = P (V_{k-1})_x + Q (V_{k-1})_y
V = {2: r2}
focals = {}
maxdeg = 8
for k in range(3, maxdeg+1):
    Vprev = V[k-1]
    N = expand(P*diff(Vprev, x) + Q*diff(Vprev, y))
    if k % 2 == 0:
        rad = angular_mean(N, x, y)
        focals[k] = rad
        nonrad = expand(N - rad)
    else:
        focals[k] = sp.Integer(0)
        nonrad = N
    Vk = solve_L(expand(-nonrad), x, y, k)
    V[k] = expand(Vk)
    print(f"degree {k}: computed V_{k}, focal[{k}] = {focals[k]}")

print("\n=== Lyapunov (focal) quantities ===")
for k in [4, 6, 8]:
    f = sp.expand(focals[k])
    print(f"\nsigma at degree {k}:")
    print(sp.factor(f))
