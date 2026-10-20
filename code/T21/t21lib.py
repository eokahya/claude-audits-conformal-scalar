"""t21lib.py -- shared helpers for the T21 checks (Paper B, cross normal parts, rows 3A/3C/4A/4C).

Purpose
    A faithful algebraic representation of functions of (x, x') on the conformal (Poincare)
    patch that depend on x, x' only through a = a(eta), b = a(eta') and the length function
    y = a b H^2 (|x-x'|^2 - (eta-eta')^2)  (B (31)).  We set H = 1 throughout (every operator
    of (B 90)-(B 100) is homogeneous in H, so H is restored by dimensions).

    With a = -1/(H eta):   d_0 a = H a^2,  d'_0 b = H b^2,
        d_0 y  = H [a (y-2) + 2 b],       d'_0 y = H [b (y-2) + 2 a],
        |grad y|^2 = 4 H^2 [a b (y-2) + a^2 + b^2],   Lap y = 2 (D-1) H^2 a b.
    Hence d_0, d'_0 and Lap (= Lap') map functions of (a, b, y) into functions of (a, b, y), and
    the chain rule below is exact (no approximation).  These elementary facts are re-derived
    numerically against explicit coordinates in check_identities.py.

    Integration operator I[f] = Int^y f (B 84) acting on finite sums of powers c y^k with the
    zero-constant convention I[y^k] = y^(k+1)/(k+1); with this convention I[g'] = g for every
    power g = y^k (k != 0), which is the only property the extraction identities use.

Contents
    d0, d0p, lap, box        operators on expressions in (a, b, y)
    OPS                      the eleven external operators (B 90)-(B 100) acting on f(y)
    PS, Y                    power sums Sum c_k y^k (symbolic k) with d() and I(); Y = y
    Iop(e, n), dy(e, n)      n-fold integral / derivative (PS objects)
    gen_FX(p, q)             generic powers F = y^p, X = y^q
    evaluate(row, F, X)      evaluate a printed-row DSL string and their derivatives
"""
import sympy as sp

a, b, y = sp.symbols('a b y', positive=True)
D = sp.Symbol('D', positive=True)


def d0(g):
    """d/d eta acting on g(a, b, y) (H = 1)."""
    return sp.diff(g, a) * a**2 + sp.diff(g, y) * (a * (y - 2) + 2 * b)


def d0p(g):
    """d/d eta' acting on g(a, b, y) (H = 1)."""
    return sp.diff(g, b) * b**2 + sp.diff(g, y) * (b * (y - 2) + 2 * a)


def lap(g, DD=D):
    """Spatial Laplacian (on x, equal to Lap' on functions of x - x') acting on g(a, b, y)."""
    Q = a * b * (y - 2) + a**2 + b**2
    return 4 * Q * sp.diff(g, y, 2) + 2 * (DD - 1) * a * b * sp.diff(g, y)


def box(g, DD=D):
    """de Sitter Box of (B 55) on x:  -a^-2 d0^2 - (D-2) a^-1 d0 + a^-2 Lap  (H = 1)."""
    return (-d0(d0(g)) - (DD - 2) * a * d0(g) + lap(g, DD)) / a**2


def boxhat(g, DD=D):
    """Box on a function of y only: (4y - y^2) g'' + D (2 - y) g'  (checked against box())."""
    return (4 * y - y**2) * sp.diff(g, y, 2) + DD * (2 - y) * sp.diff(g, y)


def OPS(DD=D):
    """The eleven external operators (B 90)-(B 100) as maps f(y) -> function of (a, b, y)."""
    m = DD / 2 - 1
    ab = a * b
    return {
        'alpha':  lambda f: ab**(m + 2) * boxhat(boxhat(f, DD), DD),
        'beta1':  lambda f: ab**(m + 2) * boxhat(f, DD),
        'beta2':  lambda f: ab**(m + 1) * (a**2 + b**2) * boxhat(f, DD),
        'gamma1': lambda f: ab**(m + 2) * f,
        'gamma2': lambda f: ab**(m + 1) * (a**2 + b**2) * f,
        'gamma3': lambda f: ab**(m + 1) * (a + b)**2 * f,
        'delta':  lambda f: ab**m * (a**2 + b**2) * lap(boxhat(f, DD), DD),
        'eps1':   lambda f: ab**(m + 1) * lap(f, DD),
        'eps2':   lambda f: ab**m * (a**2 + b**2) * lap(f, DD),
        'eps3':   lambda f: ab**m * (a + b)**2 * lap(f, DD),
        'zeta':   lambda f: ab**m * lap(lap(f, DD), DD),
    }


OPNAMES = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3',
           'delta', 'eps1', 'eps2', 'eps3', 'zeta']


class PS:
    """Finite power sum  Sum_k c_k y^k  with symbolic exponents k and coefficients c_k.

    Supports +, -, * (by PS or by y-free sympy scalars), integer powers, derivative .d() and the
    zero-constant indefinite integral .I()  (I[y^k] = y^(k+1)/(k+1)).
    """

    def __init__(self, terms=None):
        self.t = {}
        for k, c in (terms or {}).items():
            k = sp.expand(k)
            self.t[k] = self.t.get(k, 0) + c

    @staticmethod
    def lift(o):
        if isinstance(o, PS):
            return o
        o = sp.sympify(o)
        if o.has(y):
            raise ValueError('use PS objects for y-dependent factors: %s' % o)
        return PS({sp.Integer(0): o})

    def __add__(self, o):
        o = PS.lift(o)
        r = PS(self.t)
        for k, c in o.t.items():
            r.t[k] = r.t.get(k, 0) + c
        return r
    __radd__ = __add__

    def __neg__(self):
        return PS({k: -c for k, c in self.t.items()})

    def __pos__(self):
        return self

    def __sub__(self, o):
        return self + (-PS.lift(o))

    def __rsub__(self, o):
        return PS.lift(o) - self

    def __mul__(self, o):
        o = PS.lift(o)
        r = PS()
        for k1, c1 in self.t.items():
            for k2, c2 in o.t.items():
                k = sp.expand(k1 + k2)
                r.t[k] = r.t.get(k, 0) + c1 * c2
        return r
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = sp.sympify(o)
        return PS({k: c / o for k, c in self.t.items()})

    def __pow__(self, n):
        r = PS.lift(1)
        for _ in range(int(n)):
            r = r * self
        return r

    def d(self, n=1):
        r = self
        for _ in range(n):
            r = PS({k - 1: c * k for k, c in r.t.items() if k != 0})
        return r

    def I(self, n=1):
        r = self
        for _ in range(n):
            if any(sp.simplify(k + 1) == 0 for k in r.t):
                raise ZeroDivisionError('I[1/y] (logarithm) is outside the power-sum algebra')
            r = PS({k + 1: c / (k + 1) for k, c in r.t.items()})
        return r

    def simplify(self):
        out = {}
        for k, c in self.t.items():
            c = sp.cancel(sp.together(c))
            if c != 0:
                out[k] = c
        r = PS()
        r.t = out
        return r

    def is_zero(self):
        return len(self.simplify().t) == 0

    def expr(self):
        return sp.Add(*[c * y**k for k, c in self.t.items()])

    def subs(self, rule):
        return PS({sp.sympify(k).subs(rule): sp.sympify(c).subs(rule) for k, c in self.t.items()})


Y = PS({sp.Integer(1): sp.Integer(1)})


def Iop(e, n=1):
    """n-fold indefinite integral (power sums; zero integration constants)."""
    return PS.lift(e).I(n) if not isinstance(e, PS) else e.I(n)


def dy(e, n=1):
    return e.d(n) if isinstance(e, PS) else sp.diff(e, y, n)


def boxhat_ps(g, DD=D):
    """Box on a power sum g(y): (4y - y^2) g'' + D (2 - y) g'."""
    return (4 * Y - Y**2) * g.d(2) + DD * (2 - Y) * g.d(1)


def gen_FX(p, q):
    """Generic powers F = y^p, X = y^q (as PS objects)."""
    return PS({p: 1}), PS({q: 1})


def evaluate(row, F, X, D_value=D, XA=None):
    """Evaluate a DSL row string (see printed_targets.py) for F = F(y), X = A or C (PS objects).

    XA: the function substituted for the literal 'AA2' token (an A'' printed inside a C row);
        defaults to X itself.
    """
    if XA is None:
        XA = X
    env = {
        'F': F, 'F1': F.d(1), 'F2': F.d(2),
        'A': X, 'A1': X.d(1), 'A2': X.d(2), 'A3': X.d(3),
        'AA2': XA.d(2),
        'I': lambda e, n=1: Iop(e, n), 'd': lambda e, n=1: dy(e, n),
        'R': sp.Rational, 'D': D_value, 'y': Y,
    }
    return PS.lift(eval(row, {'__builtins__': {}}, env))


# ---------------------------------------------------------------------------------------------
# Structure functions.  For every operator of (B 90)-(B 100) acting on f(y),
#     op[f] = (aa')^(D/2-1) H^4 { (aa')^2 P(y) + aa'(a^2+a'^2) Q(y) + (a^2+a'^2)^2 R(y) },
# because Box f(y) is a function of y and Lap g(y) = aa' [4(y-2) g'' + 2(D-1) g'] + (a^2+a'^2) 4 g''.
# struct(op, f) returns (P, Q, R) as PS objects; it is exact (no sampling).
# ---------------------------------------------------------------------------------------------
def _lap_uv(g, DD):
    return 4 * (Y - 2) * g.d(2) + 2 * (DD - 1) * g.d(1), 4 * g.d(2)


def struct(op, f, DD=D):
    Z0 = PS()
    if op == 'alpha':
        return boxhat_ps(boxhat_ps(f, DD), DD), Z0, Z0
    if op == 'beta1':
        return boxhat_ps(f, DD), Z0, Z0
    if op == 'beta2':
        return Z0, boxhat_ps(f, DD), Z0
    if op == 'gamma1':
        return f, Z0, Z0
    if op == 'gamma2':
        return Z0, f, Z0
    if op == 'gamma3':
        return 2 * f, f, Z0
    if op == 'delta':
        u, v = _lap_uv(boxhat_ps(f, DD), DD)
        return Z0, u, v
    if op == 'eps1':
        u, v = _lap_uv(f, DD)
        return u, v, Z0
    if op == 'eps2':
        u, v = _lap_uv(f, DD)
        return Z0, u, v
    if op == 'eps3':
        u, v = _lap_uv(f, DD)
        return 2 * u, u + 2 * v, v
    if op == 'zeta':
        u, v = _lap_uv(f, DD)
        u1, v1 = _lap_uv(u, DD)
        u2, v2 = _lap_uv(v, DD)
        return u1, v1 + u2, v2
    raise KeyError(op)


def struct_sum(rows, weights=None, DD=D):
    """Sum of weights[op] * struct(op, rows[op])."""
    P, Q, R = PS(), PS(), PS()
    for op, f in rows.items():
        w = 1 if weights is None else weights.get(op, 0)
        if w == 0:
            continue
        p_, q_, r_ = struct(op, f, DD)
        P, Q, R = P + w * p_, Q + w * q_, R + w * r_
    return P, Q, R


# ---------------------------------------------------------------------------------------------
# AB: exact brute-force engine on (aa')^e * Sum_{i,j} a^i a'^j phi_ij(y)  with phi_ij power sums.
# Independent of the sympy coordinate representation above (it re-implements the chain rule
# d0 a = a^2, d0 y = a(y-2) + 2a', etc. on monomials); both are tested against explicit
# coordinates in check_identities.py.
# ---------------------------------------------------------------------------------------------
class AB:
    def __init__(self, e=0, terms=None):
        self.e = e
        self.t = {}
        for k, v in (terms or {}).items():
            self.t[k] = self.t.get(k, PS()) + v

    def __add__(self, o):
        assert sp.simplify(self.e - o.e) == 0
        r = AB(self.e, self.t)
        for k, v in o.t.items():
            r.t[k] = r.t.get(k, PS()) + v
        return r

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, c):
        return AB(self.e, {k: v * c for k, v in self.t.items()})

    def __mul__(self, o):
        r = AB(self.e + o.e)
        for (i1, j1), v1 in self.t.items():
            for (i2, j2), v2 in o.t.items():
                k = (i1 + i2, j1 + j2)
                r.t[k] = r.t.get(k, PS()) + v1 * v2
        return r

    def mono(self, i, j, c=1):
        return AB(self.e, {(k[0] + i, k[1] + j): v * c for k, v in self.t.items()})

    def d0(self):
        r = AB(self.e)
        for (i, j), v in self.t.items():
            for k, w in (((i + 1, j), (self.e + i) * v + (Y - 2) * v.d()), ((i, j + 1), 2 * v.d())):
                r.t[k] = r.t.get(k, PS()) + w
        return r

    def d0p(self):
        r = AB(self.e)
        for (i, j), v in self.t.items():
            for k, w in (((i, j + 1), (self.e + j) * v + (Y - 2) * v.d()), ((i + 1, j), 2 * v.d())):
                r.t[k] = r.t.get(k, PS()) + w
        return r

    def lap(self, DD=D):
        r = AB(self.e)
        for (i, j), v in self.t.items():
            for k, w in (((i + 1, j + 1), 4 * (Y - 2) * v.d(2) + 2 * (DD - 1) * v.d()),
                         ((i + 2, j), 4 * v.d(2)), ((i, j + 2), 4 * v.d(2))):
                r.t[k] = r.t.get(k, PS()) + w
        return r

    def structure(self):
        """(P, Q, R) of a symmetric degree-4 result:  a^4 R + a^3 a' Q + a^2 a'^2 (P + 2R) + ..."""
        g = lambda i, j: self.t.get((i, j), PS()).simplify()
        for (i, j) in self.t:
            if i + j != 4 and not self.t[(i, j)].is_zero():
                raise ValueError('not homogeneous of degree 4: %s' % ((i, j),))
        R, Q = g(4, 0), g(3, 1)
        assert (R - g(0, 4)).is_zero() and (Q - g(1, 3)).is_zero(), 'not symmetric'
        return (g(2, 2) - 2 * R).simplify(), Q, R


def brute_T34_T56(F, X, DD=D):
    """Exact structure functions of T34[X], T56[X] (H = 1, G = (aa')^(D/2-1) F)."""
    m = DD / 2 - 1
    G = AB(m, {(0, 0): F})
    Xa = AB(0, {(0, 0): X})
    LX = Xa.lap(DD)
    T34 = (G.d0() * LX).d0() + (G.d0p() * LX).d0p()
    T56 = (G.d0() * Xa.d0p().d0p()).d0() + (G.d0p() * Xa.d0().d0()).d0p()
    return T34.structure(), T56.structure()
