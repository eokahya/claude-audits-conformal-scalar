"""powcalc.py -- tiny calculus on sums of powers  sum_s c_s Y**s  with symbolic exponents (T16 helper).

Purpose   Evaluate coefficient functions such as I^2[A F''] exactly when A = Y**q and F = Y**p
          (q, p, D symbolic or numeric): derivative d(f, n), iterated indefinite integral I(f, n)
          with NO integration constants (the convention of B (84) for pure powers), products,
          multiplication by polynomials in Y, and an exact zero test.
Method    a power sum is stored as a dict {exponent: coefficient}; all operations act termwise.
Expected  imported by the other scripts; running it performs a self-test and prints 'powcalc ok'.
Runtime   < 1 s.
"""
import sympy as sp

Y = sp.Symbol('Y', positive=True)


def _key(s):
    return sp.expand(s)


class PS:
    """Power sum sum_s c_s Y**s."""

    def __init__(self, dct=None):
        self.d = {}
        for s, c in (dct or {}).items():
            k = _key(s)
            self.d[k] = self.d.get(k, 0) + c

    @staticmethod
    def mono(s, c=1):
        return PS({s: sp.sympify(c)})

    @staticmethod
    def const(c):
        return PS({0: sp.sympify(c)})

    def __add__(self, o):
        o = _ps(o)
        r = PS(self.d)
        for s, c in o.d.items():
            r.d[s] = r.d.get(s, 0) + c
        return r

    __radd__ = __add__

    def __neg__(self):
        return PS({s: -c for s, c in self.d.items()})

    def __sub__(self, o):
        return self + (-_ps(o))

    def __rsub__(self, o):
        return _ps(o) - self

    def __mul__(self, o):
        if isinstance(o, PS):
            r = PS()
            for s1, c1 in self.d.items():
                for s2, c2 in o.d.items():
                    k = _key(s1 + s2)
                    r.d[k] = r.d.get(k, 0) + c1 * c2
            return r
        o = sp.sympify(o)
        if o.has(Y):                       # polynomial in Y
            return self * from_poly(o)
        return PS({s: c * o for s, c in self.d.items()})

    __rmul__ = __mul__

    def expr(self):
        return sp.Add(*[c * Y**s for s, c in self.d.items()])

    def simplified(self):
        out = {}
        for s, c in self.d.items():
            cs = sp.factor(sp.simplify(sp.together(c)))
            if cs != 0:
                out[s] = cs
        return out

    def is_zero(self):
        return len(self.simplified()) == 0

    def subs(self, rep):
        return PS({sp.sympify(s).subs(rep): sp.sympify(c).subs(rep) for s, c in self.d.items()})


def _ps(o):
    return o if isinstance(o, PS) else PS.const(o) if not sp.sympify(o).has(Y) else from_poly(o)


def from_poly(e):
    """Sum of terms c * Y**s (s may be symbolic; Y may also sit in denominators) -> PS."""
    e = sp.expand(sp.sympify(e))
    r = PS()
    for t in sp.Add.make_args(e):
        if t == 0:
            continue
        t = sp.factor_terms(sp.powsimp(sp.powdenest(t, force=True), force=True))
        c, ypart = t.as_independent(Y, as_Add=False)
        if ypart == 1:
            s = sp.Integer(0)
        else:
            s = sp.simplify(sp.expand_log(sp.log(ypart), force=True) / sp.log(Y))
            if s.has(Y) or s.has(sp.log):
                raise ValueError('cannot parse term %s' % t)
        r = r + PS({s: c})
    return r


def d(f, n=1):
    for _ in range(n):
        f = PS({s - 1: c * s for s, c in f.d.items()})
    return f


def I(f, n=1):
    """n-fold indefinite integral in Y without constants (pure powers; exponent -1 refused)."""
    for _ in range(n):
        dd = {}
        for s, c in f.d.items():
            if sp.simplify(c) == 0:
                continue
            if sp.simplify(s + 1) == 0:
                raise ValueError('integral of 1/Y: logarithm, not allowed in this helper')
            dd[s + 1] = c / (s + 1)
        f = PS(dd)
    return f


def numeric(f, Yval, rep, prec=30):
    """Evaluate at Y = Yval after substituting rep (dict of symbols -> numbers)."""
    import mpmath as mp
    mp.mp.dps = prec
    tot = mp.mpf(0)
    for s, c in f.d.items():
        cv = sp.N(sp.sympify(c).subs(rep), prec)
        sv = sp.N(sp.sympify(s).subs(rep), prec)
        tot += mp.mpmathify(cv) * mp.mpmathify(Yval) ** mp.mpmathify(sv)
    return tot


if __name__ == '__main__':
    q, D = sp.symbols('q D')
    A = PS.mono(q)
    F = PS.mono(1 - D / 2)
    assert (I(A * d(F, 2)) - (A * d(F) - I(d(A) * d(F)))).is_zero()    # I[A F''] = A F' - I[A' F']
    assert (d(I(A * F, 2), 2) - A * F).is_zero()
    assert ((A * Y) * (2 - Y) - A * (2 * Y - Y**2)).is_zero()
    print('powcalc ok')
