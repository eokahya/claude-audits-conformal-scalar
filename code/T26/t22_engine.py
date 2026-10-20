# VERBATIM COPY of code/T22/engine.py (T22 sequential pass, 2026-10-19), used by T26 for the corrected rows; only the
# import lines were renamed (engine -> t22_engine, printed_inputs -> t22_printed_inputs, upstream_T20 -> t22_upstream_T20). One provenance path in the docstring was made repository-relative.
"""engine.py -- exact power-series engine for the cross coefficient functions of Paper B (T22).

Provenance
    Copied from code/T17/engine.py (same author pipeline, already exercised on
    Tables XI-XX) and extended for T22 by one extra function symbol Af(y): an A-type propagator that
    appears inside a C row (Table XXVIII f(4C), literal reading).  Nothing else was changed.

Purpose
    Represent functions of y as finite sums  sum_{m,j} c_{m,j} y^{j + m D/2},  m in {-2,-1,0},
    with coefficients in the rational-function field QQ(D, P), where P is a formal symbol standing
    for  pi*cot(pi*D/2)  (it enters only through the constant term of A(y), Paper B (46)).
    Supports d/dy, the canonical integral I[y^p] = y^{p+1}/(p+1) (no integration constant; this
    is the dimensional-regularization prescription, unique for generic D), and products.
    It also evaluates a printed table row, given as a sympy expression built from X(y), F(y),
    Derivative(...), Iop(expr, n) and explicit powers of y (see printed_inputs.py).

Units (stated once)
    N  = H^{D-2}/(4 pi)^{D/2},  g = Gamma(D/2-1) 4^{D/2},  G1 = Gamma(D+1)/Gamma(D/2+1).
    m=-1 ('half') part of a propagator is stored in units N g, m=0 ('int') part in units N G1.
    Hence a product half*half (m=-2) is in units U = N^2 g^2 = H^{2D-4} pi^{-D} Gamma(D/2-1)^2
    (the unit printed in the Totals), and half*int (m=-1) is in units U*G1/g (G1/g -> 3/4 at D=4).

Inputs (printed Paper B, arXiv:1704.05880v3)
    (32)=(58): F(y) = N Gamma(D/2-1) (4/y)^{D/2-1}            -> (1/4) y^{1-D/2} in units N g
    (46): A(y), *including* its constant -pi cot(pi D/2) Gamma(D-1)/Gamma(D/2)
    (47), (48): B(y), C(y), with 'i Delta_cf' read as F(y) (the dS function), and including the
          n=0 constant of the y^n series.
    The propagator coefficients are generated here directly from the printed Gamma-function forms
    with sympy.gammasimp (an independent transcription from the T08 engine).

Runtime: imported by the other scripts.
"""
import sympy as sp
from sympy.polys.fields import field
from sympy.polys.domains import QQ

K, Dg, Pg = field("D,P", QQ)
D = sp.Symbol("D")
P = sp.Symbol("P")          # stands for pi*cot(pi*D/2)
y = sp.Symbol("y", positive=True)
NMAX = 9


def toK(e):
    e = sp.sympify(e)
    if e.free_symbols - {D, P}:
        raise ValueError("non-scalar in toK: %s" % e)
    return K.from_expr(e) if e != 0 else K(0)


def to_expr(c):
    return sp.sympify(c.as_expr())


class Fn:
    """Finite sum c_{m,j} y^{j+mD/2} with c in QQ(D,P)."""

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    def __add__(self, o):
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, K(0)) + v
        return Fn(r)

    def __neg__(self):
        return Fn({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def scale(self, c):
        return Fn({k: v * c for k, v in self.t.items()})

    @staticmethod
    def expo(k):
        m, j = k
        return K(j) + K(m) * Dg / 2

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
                    raise ZeroDivisionError("I[1/y] at generic D: (m,j)=(%d,%d)" % (m, j))
                out[(m, j + 1)] = v / p1
            f = Fn(out)
        return f

    def times(self, o):
        r = {}
        for (m1, j1), v1 in self.t.items():
            for (m2, j2), v2 in o.t.items():
                k = (m1 + m2, j1 + j2)
                r[k] = r.get(k, K(0)) + v1 * v2
        return Fn(r)

    def coeff(self, m, j):
        return self.t.get((m, j), K(0))

    def truncate(self, jmax):
        return Fn({k: v for k, v in self.t.items() if k[1] <= jmax.get(k[0], 10 ** 9)})


# ---------------------------------------------------------------------------
# propagators from the printed Gamma-function forms (46)-(48), (32)
# ---------------------------------------------------------------------------
n_ = sp.Symbol("n", integer=True, nonnegative=True)
g_expr = sp.gamma(D / 2 - 1) * 4 ** (D / 2)
G1_expr = sp.gamma(D + 1) / sp.gamma(D / 2 + 1)


def _half(coef_times_4pow, power_shift):
    """coefficient of (y/4)^{power} or (4/y)^{...}: return field element in units N g.
    coef_times_4pow: the full sympy coefficient multiplying y^{exponent} (4's included)."""
    return toK(sp.simplify(sp.gammasimp(coef_times_4pow / g_expr)))


def _int(c):
    return toK(sp.simplify(sp.gammasimp(c / G1_expr)))


def F_fn():
    # (32): Gamma(D/2-1) (4/y)^{D/2-1}  = Gamma(D/2-1) 4^{D/2-1} y^{1-D/2}
    return Fn({(-1, 1): _half(sp.gamma(D / 2 - 1) * 4 ** (D / 2 - 1), 0)})


def A_fn(nmax=NMAX, with_const=True):
    t = {}
    # Gamma(D/2-1)(4/y)^{D/2-1}
    t[(-1, 1)] = _half(sp.gamma(D / 2 - 1) * 4 ** (D / 2 - 1), 0)
    # Gamma(D/2+1)/(D/2-2) (4/y)^{D/2-2}
    t[(-1, 2)] = _half(sp.gamma(D / 2 + 1) / (D / 2 - 2) * 4 ** (D / 2 - 2), 0)
    # - pi cot(pi D/2) Gamma(D-1)/Gamma(D/2)
    if with_const:
        t[(0, 0)] = _int(-sp.gamma(D - 1) / sp.gamma(D / 2)) * toK(P)
    for n in range(1, nmax + 1):
        # (1/n) Gamma(n+D-1)/Gamma(n+D/2) (y/4)^n
        t[(0, n)] = t.get((0, n), K(0)) + _int(sp.Rational(1, n) * sp.gamma(n + D - 1) / sp.gamma(n + D / 2) / 4 ** n)
        # - 1/(n-D/2+2) Gamma(n+D/2+1)/Gamma(n+2) (y/4)^{n-D/2+2}
        t[(-1, n + 2)] = t.get((-1, n + 2), K(0)) + _half(
            -1 / (n - D / 2 + 2) * sp.gamma(n + D / 2 + 1) / sp.gamma(n + 2) * 4 ** (D / 2 - 2 - n), 0)
    return Fn(t)


def B_fn(nmax=NMAX):
    t = {(-1, 1): _half(sp.gamma(D / 2 - 1) * 4 ** (D / 2 - 1), 0)}
    for n in range(0, nmax + 1):
        # - Gamma(n+D-2)/Gamma(n+D/2) (y/4)^n
        t[(0, n)] = t.get((0, n), K(0)) + _int(-sp.gamma(n + D - 2) / sp.gamma(n + D / 2) / 4 ** n)
        # + Gamma(n+D/2)/Gamma(n+2) (y/4)^{n-D/2+2}
        t[(-1, n + 2)] = t.get((-1, n + 2), K(0)) + _half(
            sp.gamma(n + D / 2) / sp.gamma(n + 2) * 4 ** (D / 2 - 2 - n), 0)
    return Fn(t)


def C_fn(nmax=NMAX):
    t = {(-1, 1): _half(sp.gamma(D / 2 - 1) * 4 ** (D / 2 - 1), 0)}
    for n in range(0, nmax + 1):
        # + (n+1) Gamma(n+D-3)/Gamma(n+D/2) (y/4)^n
        t[(0, n)] = t.get((0, n), K(0)) + _int((n + 1) * sp.gamma(n + D - 3) / sp.gamma(n + D / 2) / 4 ** n)
        # - (n-D/2+3) Gamma(n+D/2-1)/Gamma(n+2) (y/4)^{n-D/2+2}
        t[(-1, n + 2)] = t.get((-1, n + 2), K(0)) + _half(
            -(n - D / 2 + 3) * sp.gamma(n + D / 2 - 1) / sp.gamma(n + 2) * 4 ** (D / 2 - 2 - n), 0)
    return Fn(t)


_PROP_CACHE = {}


def prop(X, nmax=NMAX):
    key = (X, nmax)
    if key not in _PROP_CACHE:
        _PROP_CACHE[key] = {"A": A_fn, "B": B_fn, "C": C_fn}[X](nmax)
    return _PROP_CACHE[key]


# ---------------------------------------------------------------------------
# evaluation of a printed row (sympy expression) on the series
# ---------------------------------------------------------------------------
Xf = sp.Function("X")
Ff = sp.Function("F")
Af = sp.Function("Af")   # always the A propagator (used for a literal A inside a C row)


class Iop(sp.Function):
    """Unevaluated iterated integral I^n[expr] (canonical, no constants)."""
    nargs = 2


def evaluate(expr, Xs, Fs, scal_subs):
    """Evaluate the row expression with X -> Xs (Fn), F -> Fs (Fn).  scal_subs: dict for C_A etc."""
    expr = sp.sympify(expr)
    if expr.is_Add:
        r = Fn()
        for a in expr.args:
            r = r + evaluate(a, Xs, Fs, scal_subs)
        return r
    if expr.is_Mul:
        r = Fn({(0, 0): K(1)})
        for a in expr.args:
            r = r.times(evaluate(a, Xs, Fs, scal_subs))
        return r
    if isinstance(expr, Iop):
        inner, n = expr.args
        return evaluate(inner, Xs, Fs, scal_subs).I(int(n))
    if isinstance(expr, sp.Derivative):
        inner = expr.expr
        n = sum(c for v, c in expr.variable_count)
        return evaluate(inner, Xs, Fs, scal_subs).d(int(n))
    if expr.func == Xf:
        return Xs
    if expr.func == Af:
        return prop("A")
    if expr.func == Ff:
        return Fs
    if expr == y:
        return Fn({(0, 1): K(1)})
    if expr.is_Pow and expr.base == y:
        return Fn({(0, int(expr.exp)): K(1)})
    if expr.is_Pow and expr.exp.is_Integer and int(expr.exp) > 0 and expr.base.has(y, Xf, Ff, Af, Iop):
        # positive integer power of a y-dependent factor, e.g. (y-2)**2 (added for the T22 seq. pass)
        b = evaluate(expr.base, Xs, Fs, scal_subs)
        r = Fn({(0, 0): K(1)})
        for _ in range(int(expr.exp)):
            r = r.times(b)
        return r
    if expr.is_Pow and not expr.has(y, Xf, Ff, Iop):
        return Fn({(0, 0): toK(expr.subs(scal_subs))})
    if not expr.has(y, Xf, Ff, Iop):
        return Fn({(0, 0): toK(sp.sympify(expr).subs(scal_subs))})
    raise ValueError("cannot evaluate %s" % expr)


def contains_derivative_of_integral(expr):
    """True if some Derivative acts on an expression containing Iop (would invalidate the
    'integration constants are harmless' argument)."""
    for d in sp.preorder_traversal(expr):
        if isinstance(d, sp.Derivative) and d.expr.has(Iop):
            return True
    return False
