"""engine.py -- exact power-series engine for the coefficient functions of Paper A (T08).

Purpose
    Represent functions of the de Sitter length y as finite sums of powers
        y^{j + m D/2},   m in {-2,-1,0},  j integer,
    with coefficients that are rational functions of D (exact, sympy field QQ(D)).
    Supports d/dy, the canonical indefinite integral I[y^p] = y^{p+1}/(p+1)
    (no integration constant -- the dimensional-regularization choice, unique for
    generic D), multiplication by y^k, and the products F^{(a)} X^{(b)} of the
    conformal propagator F with X = A, B, C.

Normalisation (stated once, used everywhere)
    N = H^{D-2}/(4 pi)^{D/2},  g = Gamma(D/2-1) 4^{D/2},  G1 = Gamma(D+1)/Gamma(D/2+1).
    'half' family (m=-1) of a propagator is stored in units N g,
    'int'  family (m= 0) is stored in units N G1.
    A product of two half-family terms (m=-2) is then in units
        U = N^2 g^2 = H^{2D-4} pi^{-D} Gamma(D/2-1)^2 ,
    and a half x int product (m=-1) is in units N^2 g G1 = U*G1/g.
    At D=4: U = H^4/pi^4, G1/g = 12/16 = 3/4.

Inputs used (printed Paper A, arXiv:1409.7753v2)
    (48) A(y), (49) B(y), (50) C(y), (63) F(y) = H^{D-2}/(4pi)^{D/2} Gamma(D/2-1)(4/y)^{D/2-1}.
    The constant -pi cot(pi D/2)Gamma(D-1)/Gamma(D/2) of A and the n=0 constants of the
    B, C int series are dropped: A, B, C only ever appear differentiated in Tables V-VIII.

Runtime: imported by the other scripts; negligible on its own.
"""
import math
import sympy as sp
from sympy.polys.fields import field
from sympy.polys.domains import QQ

K, Dq = field("D", QQ)          # rational-function field QQ(D); Dq is the generator
D = sp.Symbol("D")

NMAX = 12                        # truncation of the propagator series (enough for all j kept)


def to_expr(c):
    """Field element -> sympy expression in the Symbol D."""
    return sp.sympify(c.as_expr()).subs(sp.Symbol("D"), D)


class Fn:
    """Finite sum of c_{m,j} y^{j + m D/2}."""

    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for k, v in terms.items():
                if v != 0:
                    self.t[k] = K(v)

    # ---- algebra -------------------------------------------------------
    def copy(self):
        return Fn(dict(self.t))

    def __add__(self, other):
        r = dict(self.t)
        for k, v in other.t.items():
            r[k] = r.get(k, K(0)) + v
        return Fn({k: v for k, v in r.items() if v != 0})

    def __neg__(self):
        return Fn({k: -v for k, v in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, c):
        """Multiply by a scalar (field element / int / Rational), or by y-polynomial (YPoly)."""
        if isinstance(c, YPoly):
            out = Fn()
            for k, cc in c.c.items():
                out = out + self.ymul(k) * cc
            return out
        c = K(c) if not isinstance(c, type(K(0))) else c
        if c == 0:
            return Fn()
        return Fn({k: v * c for k, v in self.t.items()})

    __rmul__ = __mul__

    # ---- calculus -------------------------------------------------------
    @staticmethod
    def expo(k):
        m, j = k
        return K(j) + K(m) * Dq / 2

    def d(self, n=1):
        f = self
        for _ in range(n):
            f = Fn({(m, j - 1): v * Fn.expo((m, j)) for (m, j), v in f.t.items()})
        return f

    def I(self, n=1):
        f = self
        for _ in range(n):
            out = {}
            for (m, j), v in f.t.items():
                p1 = Fn.expo((m, j)) + 1
                if p1 == 0:
                    raise ZeroDivisionError("I[y^-1] for generic D -- should not happen")
                out[(m, j + 1)] = v / p1
            f = Fn(out)
        return f

    def ymul(self, k):
        return Fn({(m, j + k): v for (m, j), v in self.t.items()})

    def times(self, other):
        r = Fn()
        for (m1, j1), v1 in self.t.items():
            for (m2, j2), v2 in other.t.items():
                r = r + Fn({(m1 + m2, j1 + j2): v1 * v2})
        return r

    def coeff(self, m, j):
        return self.t.get((m, j), K(0))

    def truncate(self, jmax):
        """Keep only keys with j <= jmax[m]."""
        return Fn({k: v for k, v in self.t.items() if k[1] <= jmax.get(k[0], 10**9)})


class YPoly:
    """Polynomial in y with field coefficients (for explicit y factors in the tables)."""

    def __init__(self, c):
        self.c = {k: K(v) for k, v in c.items() if v != 0}


Y = lambda *coeffs: YPoly({i: c for i, c in enumerate(coeffs)})   # Y(c0, c1, c2,...)


# ---------------------------------------------------------------------------
# propagators
# ---------------------------------------------------------------------------
def rising(x, n):
    """x (x+1) ... (x+n-1) for integer n >= 0, as a field element; n<0 gives 1/((x-1)...(x+n))."""
    r = K(1)
    if n >= 0:
        for k in range(n):
            r *= (x + k)
    else:
        for k in range(1, -n + 1):
            r /= (x - k)
    return r


def F_fn():
    """F = N g (1/4) y^{1-D/2}."""
    return Fn({(-1, 1): K(1) / 4})


def A_fn(nmax=NMAX):
    """A(y) of (48) without its constant.  Half family in units N g, int family in units N G1."""
    h = Dq / 2
    t = {(-1, 1): K(1) / 4}
    # Gamma(D/2+1)/(D/2-2) (4/y)^{D/2-2} = g * [ (D/2-1)(D/2) / (D/2-2) ] * 4^{-2} y^{2-D/2}
    t[(-1, 2)] = (h - 1) * h / (h - 2) / 16
    for n in range(1, nmax + 1):
        # int: (1/n) Gamma(n+D-1)/Gamma(n+D/2) (y/4)^n ;  Gamma(n+D-1)/Gamma(n+D/2) = G1 * Gamma(n+D-1)Gamma(D/2+1)/(Gamma(D+1)Gamma(n+D/2))
        ratio = rising(Dq + 1, n - 2) / rising(h + 1, n - 1)       # Gamma(n+D-1)/Gamma(D+1) / [Gamma(n+D/2)/Gamma(D/2+1)]
        t[(0, n)] = ratio / n / K(4) ** n
        # half: - Gamma(n+D/2+1)/((n-D/2+2) Gamma(n+2)) (y/4)^{n-D/2+2}
        #     = - g * rising(D/2-1, n+2) / ((n-D/2+2) (n+1)!) * 4^{-(n+2)}
        t[(-1, n + 2)] = -rising(h - 1, n + 2) / ((n - h + 2) * K(math.factorial(n + 1))) / K(4) ** (n + 2)
    return Fn(t)


def B_fn(nmax=NMAX):
    """B(y) of (49) with i Delta_cf = F (dS form (34)); n=0 int constant dropped."""
    h = Dq / 2
    t = {(-1, 1): K(1) / 4}
    for n in range(0, nmax + 1):
        if n >= 1:
            ratio = rising(Dq + 1, n - 3) / rising(h + 1, n - 1)   # Gamma(n+D-2)/Gamma(D+1) / [Gamma(n+D/2)/Gamma(D/2+1)]
            t[(0, n)] = -ratio / K(4) ** n
        # + Gamma(n+D/2)/Gamma(n+2) (y/4)^{n-D/2+2} = g * rising(D/2-1, n+1)/(n+1)! * 4^{-(n+2)}
        t[(-1, n + 2)] = t.get((-1, n + 2), K(0)) + rising(h - 1, n + 1) / K(math.factorial(n + 1)) / K(4) ** (n + 2)
    return Fn(t)


def C_fn(nmax=NMAX):
    """C(y) of (50) with i Delta_cf = F; n=0 int constant dropped."""
    h = Dq / 2
    t = {(-1, 1): K(1) / 4}
    for n in range(0, nmax + 1):
        if n >= 1:
            ratio = rising(Dq + 1, n - 4) / rising(h + 1, n - 1)   # Gamma(n+D-3)/Gamma(D+1) / [...]
            t[(0, n)] = (n + 1) * ratio / K(4) ** n
        # - (n-D/2+3) Gamma(n+D/2-1)/Gamma(n+2) (y/4)^{n-D/2+2} = - g (n-D/2+3) rising(D/2-1, n)/(n+1)! 4^{-(n+2)}
        t[(-1, n + 2)] = t.get((-1, n + 2), K(0)) - (n - h + 3) * rising(h - 1, n) / K(math.factorial(n + 1)) / K(4) ** (n + 2)
    return Fn(t)


PROPS = {"A": A_fn, "B": B_fn, "C": C_fn}

# exact D->4 conversion factors to units H^4/pi^4
#   m=-2 coefficient * U ;  m=-1 coefficient * U * G1/g
def G1_over_g_expr():
    return sp.gamma(D + 1) / sp.gamma(D / 2 + 1) / (sp.gamma(D / 2 - 1) * 4 ** (D / 2))


class Ctx:
    """DSL for writing table rows: P(a,b) = F^{(a)} X^{(b)}, I(n,f), y-multiplication via Y()."""

    def __init__(self, X, nmax=NMAX):
        self.X = X
        self.F = F_fn()
        self.Xf = PROPS[X](nmax)
        self._cache = {}

    def P(self, a, b):
        key = (a, b)
        if key not in self._cache:
            self._cache[key] = self.F.d(a).times(self.Xf.d(b))
        return self._cache[key]

    @staticmethod
    def I(n, f):
        return f.I(n)
