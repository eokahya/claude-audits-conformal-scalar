"""pslib.py -- power-sum calculus in y and the eleven external operators of Paper B (T20 helper).

Purpose
    Exact bookkeeping of "functions of y" that are finite sums  sum_e c_e y^e  (generic
    rational exponents), with the indefinite integral of (B.84) taken with zero integration
    constant, I[y^e] = y^(e+1)/(e+1).  For such sums I[g'] = g holds exactly, which is the
    only property of I used by the derivative-extraction identities (B.85)-(B.89), (B.121),
    (B.127).  F, A, B are replaced by single generic powers y^p, y^q, y^s ("generic-power
    test", as in the prior KW07 audit).

    A table row is a list of terms  (coef, l, n, j, k, m, X)  meaning
        coef * y^l * I^n[ y^j F^(k) X^(m) ] ,   X in {'A','B','C'},
    exactly the shapes that occur in Tables XXI-XXXI of Paper B.

    The eleven operators (B.90)-(B.100) are applied to a power sum f(y) at a numerical
    space-time point (a, a', y) using
        Box f(y)  = H^2 [ (4y - y^2) f'' + D (2 - y) f' ]                     (de Sitter Box on x)
        Lap g(y)  = H^2 aa' [ 4 (y + c) g'' + 2 (D-1) g' ],  c = (a-a')^2/(aa') = aa'H^2 (Delta eta)^2
    (Lap at fixed eta, eta'; note aa'H^2|Dx|^2 = y + c).  Both formulas are re-derived by
    explicit-coordinate differentiation in check_operators.py (independent check).

Runtime: library only.
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 40


class PS(dict):
    """power sum {exponent (sympy Rational or expr): coefficient}"""

    def __add__(self, o):
        r = PS(self)
        for e, c in o.items():
            r[e] = r.get(e, 0) + c
        return r

    def __neg__(self):
        return PS({e: -c for e, c in self.items()})

    def __sub__(self, o):
        return self + (-o)

    def scale(self, s):
        return PS({e: s * c for e, c in self.items()})


def power(e, c=1):
    return PS({sp.nsimplify(e): sp.sympify(c)})


def deriv(f, k=1):
    r = PS(f)
    for _ in range(k):
        r = PS({e - 1: c * e for e, c in r.items() if c != 0 and e != 0})
    return r


def integ(f, n=1):
    r = PS(f)
    for _ in range(n):
        out = PS()
        for e, c in r.items():
            if c == 0:
                continue
            if e + 1 == 0:
                raise ValueError('I[1/y] would produce a logarithm; choose other exponents')
            out[e + 1] = out.get(e + 1, 0) + c / (e + 1)
        r = out
    return r


def mul(f, g):
    r = PS()
    for e1, c1 in f.items():
        for e2, c2 in g.items():
            r[e1 + e2] = r.get(e1 + e2, 0) + c1 * c2
    return r


def ymul(f, l=1):
    return PS({e + l: c for e, c in f.items()})


def evalps(f, y0, subs=None):
    subs = subs or {}
    tot = mp.mpf(0)
    for e, c in f.items():
        cc = sp.sympify(c).subs(subs)
        ee = sp.sympify(e).subs(subs)
        tot += mp.mpf(sp.N(cc, 50)) * mp.power(mp.mpf(y0), mp.mpf(sp.N(ee, 50)))
    return tot


# ---------------------------------------------------------------- rows
def row_ps(row, expF, expX, Dval):
    """row: list of (coef, l, n, j, k, m, X); expX: dict {'A': q, 'B': s, 'C': ...}."""
    D = sp.Symbol('D')
    out = PS()
    for (coef, l, n, j, k, m, X) in row:
        Fk = deriv(power(expF), k)
        Xm = deriv(power(expX[X]), m)
        g = ymul(mul(Fk, Xm), j)
        g = integ(g, n)
        g = ymul(g, l)
        c = sp.sympify(coef).subs(D, Dval)
        out = out + g.scale(c)
    return out


# ---------------------------------------------------------------- operators
def box_hat(f, Dval):
    """Box/H^2 on a power sum: (4y - y^2) f'' + D (2-y) f'"""
    f1, f2 = deriv(f, 1), deriv(f, 2)
    return ymul(f2, 1).scale(4) - ymul(f2, 2) + f1.scale(2 * Dval) - ymul(f1, 1).scale(Dval)


def lap(f, aa, c, H, Dval):
    """Lap on a power sum at fixed times: H^2 aa' [4 (y+c) g'' + 2(D-1) g']  (numerical coefs)"""
    f1, f2 = deriv(f, 1), deriv(f, 2)
    r = ymul(f2, 1).scale(4) + f2.scale(4 * c) + f1.scale(2 * (Dval - 1))
    return r.scale(H**2 * aa)


OPS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3',
       'delta', 'eps1', 'eps2', 'eps3', 'zeta']


def apply_op(name, f, pt, Dval, delta_extra_H2=False):
    """value of op[f] at the point pt = dict(a, ap, H, y) (sympy Rationals)."""
    a, ap, H, y0 = pt['a'], pt['ap'], pt['H'], pt['y']
    aa = a * ap
    c = (a - ap)**2 / aa
    s2 = a**2 + ap**2
    s1 = (a + ap)**2
    hD = sp.Rational(Dval, 2)
    if name == 'alpha':
        g, pre = box_hat(box_hat(f, Dval), Dval), aa**(hD + 1) * H**4
    elif name == 'beta1':
        g, pre = box_hat(f, Dval), aa**(hD + 1) * H**4
    elif name == 'beta2':
        g, pre = box_hat(f, Dval), aa**hD * s2 * H**4
    elif name == 'gamma1':
        g, pre = f, aa**(hD + 1) * H**4
    elif name == 'gamma2':
        g, pre = f, aa**hD * s2 * H**4
    elif name == 'gamma3':
        g, pre = f, aa**hD * s1 * H**4
    elif name == 'delta':
        g, pre = lap(box_hat(f, Dval), aa, c, H, Dval), aa**(hD - 1) * s2 * H**2
        if delta_extra_H2:
            pre = pre * H**2
    elif name == 'eps1':
        g, pre = lap(f, aa, c, H, Dval), aa**hD * H**2
    elif name == 'eps2':
        g, pre = lap(f, aa, c, H, Dval), aa**(hD - 1) * s2 * H**2
    elif name == 'eps3':
        g, pre = lap(f, aa, c, H, Dval), aa**(hD - 1) * s1 * H**2
    elif name == 'zeta':
        g, pre = lap(lap(f, aa, c, H, Dval), aa, c, H, Dval), aa**(hD - 1)
    else:
        raise KeyError(name)
    return mp.mpf(sp.N(pre, 50)) * evalps(g, y0)


def op_sum(table_rows, expF, expX, pt, Dval, header):
    """sum over operators of header-coefficient * op[row]; table_rows: {op: row}, header: {op: coef}"""
    tot = mp.mpf(0)
    D = sp.Symbol('D')
    for op, row in table_rows.items():
        if not row:
            continue
        h = sp.sympify(header[op]).subs(D, Dval)
        if h == 0:
            continue
        f = row_ps(row, expF, expX, Dval)
        tot += mp.mpf(sp.N(h, 50)) * apply_op(op, f, pt, Dval)
    return tot
