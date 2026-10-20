"""
common.py -- shared helpers for the T07 checks (Paper A, Tables VII and VIII).

Purpose
    1. Generic-power algebra: functions of y are finite sums  sum_k c_k y^{s_k}
       with symbolic (non-integer) exponents.  I[.] is the indefinite integral
       with the zero-constant ("pure power") convention I[y^s] = y^{s+1}/(s+1),
       for which all integration-by-parts relations used in (A.74), (A.79) hold
       exactly.
    2. A Ctx object bundling F, A (or B) and I, D, y: the table rows are written
       as Python callables row(ctx) -> sympy expression, so the same row can be
       evaluated with symbolic or numeric exponents.
    3. The (a, a', y) calculus (H = 1): every operator appearing in Tables VII,
       VIII maps functions h(a, a', y) to functions of (a, a', y):
           d0  h = h_a a^2      + h_y [a (y-2) + 2 a']        (from (A.33), d0 a = H a^2)
           d0' h = h_a' a'^2    + h_y [a'(y-2) + 2 a ]
           lap h = h_yy 4[a a'(y-2) + a^2 + a'^2] + h_y 2(D-1) a a'   (from (A.76))
           box h = -a^-2 d0 d0 h - (D-2) a^-1 d0 h + a^-2 lap h      ((A.62))
       This is used by check_symbolic.py for an exact (symbolic in D, p, q)
       brute-force evaluation of the left-hand sides WITHOUT (A.74) or (A.79).
No output; imported by the other scripts.
"""
import sympy as sp

y = sp.Symbol('y', positive=True)
a, b = sp.symbols('a b', positive=True)      # b stands for a' = a(eta')
D = sp.Symbol('D')
p, q = sp.symbols('p q')                     # generic exponents: F = y^p, A = y^q


class GP:
    """Generic-power function  y^s * sum_k c_k y^k  (k integer, c_k free of y).
    Fast exact representation for F = y^p, A = y^q with symbolic p, q."""
    def __init__(self, s, terms):
        self.s = s
        self.terms = {k: v for k, v in terms.items() if v != 0}

    @staticmethod
    def power(s):
        return GP(s, {0: sp.Integer(1)})

    def _align(self, other):
        k = sp.simplify(other.s - self.s)
        if not k.is_Integer:
            raise ValueError('cannot add powers with non-integer offset %s' % k)
        return {kk + int(k): v for kk, v in other.terms.items()}

    def __add__(self, other):
        if isinstance(other, GP):
            t = dict(self.terms)
            for k, v in self._align(other).items():
                t[k] = t.get(k, 0) + v
            return GP(self.s, t)
        if other == 0:
            return self
        raise TypeError('GP + non-GP')
    __radd__ = __add__

    def __neg__(self):
        return GP(self.s, {k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, GP):
            t = {}
            for k1, v1 in self.terms.items():
                for k2, v2 in other.terms.items():
                    t[k1 + k2] = t.get(k1 + k2, 0) + v1 * v2
            return GP(self.s + other.s, t)
        other = sp.sympify(other)
        if not other.has(y):
            return GP(self.s, {k: v * other for k, v in self.terms.items()})
        P = sp.Poly(sp.expand(other), y)
        t = {}
        for (j,), cj in P.terms():
            for k, v in self.terms.items():
                t[k + j] = t.get(k + j, 0) + v * cj
        return GP(self.s, t)
    __rmul__ = __mul__

    def dy(self):
        return GP(self.s, {k - 1: v * (self.s + k) for k, v in self.terms.items()})

    def da(self):
        return GP(self.s, {k: sp.diff(v, a) for k, v in self.terms.items()})

    def db(self):
        return GP(self.s, {k: sp.diff(v, b) for k, v in self.terms.items()})

    def integ(self):
        return GP(self.s, {k + 1: v / (self.s + k + 1) for k, v in self.terms.items()})

    def simplified(self):
        out = {}
        for k, v in self.terms.items():
            v2 = sp.factor(sp.cancel(sp.together(v)))
            if v2 != 0:
                out[k] = v2
        return GP(self.s, out)

    def is_zero(self):
        return len(self.simplified().terms) == 0


def _split(t):
    """t = c * y**e  ->  (c, e), c independent of y."""
    c, r = t.as_independent(y, as_Add=False)
    r = sp.powsimp(r, force=True)
    if r == 1:
        return c, sp.Integer(0)
    base, e = r.as_base_exp()
    if base != y:
        # fallback: logarithmic derivative gives the exponent
        e = sp.simplify(y * sp.diff(t, y) / t)
        if e.has(y):
            raise ValueError('term not of the form c*y**s: %s' % t)
        c = sp.simplify(sp.powsimp(t / y**e, force=True))
        if c.has(y):
            raise ValueError('term not of the form c*y**s: %s' % t)
    return c, e


def I(expr, n=1):
    """n-fold indefinite integral in y, pure-power convention (no constants)."""
    if isinstance(expr, GP):
        for _ in range(n):
            expr = expr.integ()
        return expr
    for _ in range(n):
        expr = sp.expand(expr, power_exp=False)
        out = 0
        for t in sp.Add.make_args(expr):
            if t == 0:
                continue
            c, e = _split(t)
            if c.has(y):
                raise ValueError('term not of the form c*y**s: %s' % t)
            if sp.simplify(e + 1) == 0:
                raise ValueError('log term generated; use generic exponents')
            out += c * y**(e + 1) / (e + 1)
        expr = out
    return expr


def d(expr, n=1):
    if isinstance(expr, GP):
        for _ in range(n):
            expr = expr.dy()
        return expr
    return sp.diff(expr, y, n)


def _da(h):
    return h.da() if isinstance(h, GP) else sp.diff(h, a)


def _db(h):
    return h.db() if isinstance(h, GP) else sp.diff(h, b)


def _dy(h, n=1):
    return d(h, n)


class Ctx:
    """Context for evaluating a table row: F, A as explicit functions of y."""
    def __init__(self, F, A, Dval=D):
        self.F, self.A, self.D, self.y = F, A, Dval, y
        self.I = I
        self.d = d

    # convenient shorthands  Fp = F', An = A^{(n)}
    def Fp(self):
        return d(self.F)

    def An(self, n):
        return d(self.A, n)


# ---------------- (a, a', y) calculus, H = 1 ----------------------------------
def d0(h):
    return _da(h) * a**2 + _dy(h) * (a * (y - 2) + 2 * b)


def d0p(h):
    return _db(h) * b**2 + _dy(h) * (b * (y - 2) + 2 * a)


def lap(h, Dv=D):
    return _dy(h, 2) * (4 * (a * b * (y - 2) + a**2 + b**2)) + _dy(h) * (2 * (Dv - 1) * a * b)


def box(h, Dv=D):
    return d0(d0(h)) * (-1 / a**2) + d0(h) * (-(Dv - 2) / a) + lap(h, Dv) * (1 / a**2)


# external operators (A.80)-(A.90) with H = 1, acting on f(a,a',y)
def op_apply(name, f, Dv=D):
    s = a**2 + b**2
    if name == 'alpha':
        return (a * b)**2 * box(box(f, Dv), Dv)
    if name == 'beta1':
        return (a * b)**2 * box(f, Dv)
    if name == 'beta2':
        return a * b * s * box(f, Dv)
    if name == 'gamma1':
        return (a * b)**2 * f
    if name == 'gamma2':
        return a * b * s * f
    if name == 'gamma3':
        return a * b * (a + b)**2 * f
    if name == 'delta':
        return s * lap(box(f, Dv), Dv)
    if name == 'eps1':
        return a * b * lap(f, Dv)
    if name == 'eps2':
        return s * lap(f, Dv)
    if name == 'eps3':
        return (a + b)**2 * lap(f, Dv)
    if name == 'zeta':
        return lap(lap(f, Dv), Dv)
    raise KeyError(name)


def power_coeffs(expr, s):
    """Write expr = y^s * sum_k c_k y^k (k integer) and return {k: c_k} with
    every c_k simplified (rational function of p, q, D, a, a').  Used for exact
    zero tests with generic exponents (s = p+q)."""
    e = sp.expand(expr, power_exp=False)
    out = {}
    for t in sp.Add.make_args(e):
        if t == 0:
            continue
        c, ex = _split(t)
        k = sp.simplify(ex - s)
        if not k.is_Integer:
            raise ValueError('non-integer relative power %s' % k)
        out[int(k)] = out.get(int(k), 0) + c
    res = {}
    for k, v in out.items():
        v2 = sp.factor(sp.cancel(sp.together(v)))
        if v2 != 0:
            res[k] = v2
    return res


def is_zero_generic(expr, s):
    if isinstance(expr, GP):
        g = expr.simplified()
        k0 = sp.simplify(g.s - s)
        return len(g.terms) == 0, {int(k0) + k: v for k, v in g.terms.items()}
    c = power_coeffs(expr, s)
    return len(c) == 0, c
